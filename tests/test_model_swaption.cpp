#include "ccr/math/normal.hpp"
#include "ccr/math/quadrature.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <stdexcept>

using namespace ccr;
using model::G2pp;
using model::SwaptionSpec;

namespace {
// Swap value at expiry to the payer of fixed, per unit notional: 1 - sum_i c_i P(T, t_i | x, y).
struct ExpirySwap {
    std::vector<model::ZcbCoeffs> zc;
    std::vector<double> c;
    ExpirySwap(const G2pp& m, const SwaptionSpec& s) {
        for (std::size_t i = 0; i < s.pay_times.size(); ++i) {
            zc.push_back(m.zcb_coeffs(s.expiry, s.pay_times[i]));
            c.push_back(s.strike * s.accruals[i] + (i + 1 == s.pay_times.size() ? 1.0 : 0.0));
        }
    }
    [[nodiscard]] double value(double x, double y) const {
        double sum = 0.0;
        for (std::size_t i = 0; i < c.size(); ++i) sum += c[i] * zc[i](x, y);
        return 1.0 - sum;
    }
};
double payoff_at_expiry(const G2pp& m, const SwaptionSpec& s, double x, double y) {
    return s.notional * std::max((s.payer ? 1.0 : -1.0) * ExpirySwap(m, s).value(x, y), 0.0);
}
} // namespace

TEST(Swaption, OnePaymentEqualsZcbOption) {
    // (1 - c P(T, t1))^+ = c (1/c - P(T,t1))^+ : payer = c ZBP(1/c), receiver = c ZBC(1/c).
    const auto curve = test::sample_curve();
    for (const auto& prm : {test::typical_params(), model::G2ppParams{0.3, 0.02, 0.016, 0.010, -0.5},
                            model::G2ppParams{1.2, 0.08, 0.02, 0.006, 0.4}}) {
        const G2pp m(curve, prm);
        for (double T : {0.5, 2.0, 10.0}) {
            for (double tau : {0.25, 1.0}) {
                SwaptionSpec s;
                s.expiry = T;
                s.pay_times = {T + tau};
                s.accruals = {tau};
                const double F = curve.fwd_rate(T, T + tau);
                for (double K : {0.5 * F, F, 1.5 * F}) {
                    s.strike = K;
                    const double c = 1.0 + K * tau;
                    s.payer = true;
                    const double pay = m.swaption(s);
                    s.payer = false;
                    const double rec = m.swaption(s);
                    // Spec accuracy target 1e-7 per unit notional; the quadrature (tol 1e-11 on
                    // a smooth integrand) is far tighter, so check at 1e-9.
                    EXPECT_NEAR(pay, c * m.zbo(T, T + tau, 1.0 / c, false), 1e-9) << T << " " << tau << " " << K;
                    EXPECT_NEAR(rec, c * m.zbo(T, T + tau, 1.0 / c, true), 1e-9) << T << " " << tau << " " << K;
                }
            }
        }
    }
}

TEST(Swaption, PayerMinusReceiverIsForwardSwap) {
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    for (double T : {1.0, 5.0}) {
        for (double ten : {2.0, 10.0}) {
            auto s = SwaptionSpec::regular(T, ten, 0.0, true, 2, 1e6);
            const double F = m.forward_swap_rate(s);
            for (double K : {F - 0.01, F, F + 0.015}) {
                s.strike = K;
                s.payer = true;
                const double pay = m.swaption(s);
                s.payer = false;
                const double rec = m.swaption(s);
                // Two quadratures each within ~1e-11 per unit notional: 1e-9 x notional.
                EXPECT_NEAR(pay - rec, m.forward_swap_value(s), 1e-9 * s.notional) << T << " " << ten << " " << K;
            }
        }
    }
}

TEST(Swaption, MultiPeriodMatchesMonteCarlo) {
    // Spec 6(b): ITM / ATM / OTM, payer and receiver, vs MC within 4 s.e.
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const double T = 2.0;
    const sim::G2ppSimulator simr(m, {0.0, T}); // exact transition: one step suffices
    sim::SimConfig cfg;
    cfg.n_paths = 200000;
    cfg.seed = 2024;
    const auto sc = simr.simulate(cfg);
    auto s = SwaptionSpec::regular(T, 5.0, 0.0, true, 2);
    const double F = m.forward_swap_rate(s);
    for (double K : {F - 0.01, F, F + 0.01}) {
        for (bool payer : {true, false}) {
            s.strike = K;
            s.payer = payer;
            const ExpirySwap sw(m, s);
            const double om = payer ? 1.0 : -1.0;
            test::Stats st;
            for (std::size_t p = 0; p < sc.n_paths; ++p)
                st.add(sc.disc_at(1, p) * std::max(om * sw.value(sc.x_at(1, p), sc.y_at(1, p)), 0.0));
            EXPECT_NEAR(m.swaption(s), st.mean(), 4.0 * st.se()) << "K-F " << K - F << " payer " << payer; // 4 s.e.
        }
    }
}

TEST(Swaption, MatchesIndependentTwoDimensionalQuadrature) {
    // Brute-force E^T[payoff(x_T, y_T)] by nested adaptive quadrature over the bivariate normal
    // law of (x_T, y_T) under the T-forward measure, with moments written from Brigo-Mercurio
    // (4.31)-(4.32) in explicit-exponential form (independent of g2_E / the 1-D integral).
    // Cases: typical parameters 3y x 3y, and a strongly anti-correlated set (rho = -0.95, so the
    // integrand in x is steep) on a 10y x 10y semi-annual swaption.
    struct Case { model::G2ppParams p; double T, tenor; int freq; double dK; };
    const Case cases[] = {{test::typical_params(), 3.0, 3.0, 1, 0.002},
                          {{0.8, 0.03, 0.02, 0.0125, -0.95}, 10.0, 10.0, 2, -0.004}};
    const auto curve = test::sample_curve();
    for (const auto& cs : cases) {
        const auto& p = cs.p;
        const G2pp m(curve, p);
        const double T = cs.T, a = p.a, b = p.b, sg = p.sigma, et = p.eta, r = p.rho;
        const double mux = -(sg * sg / (a * a) + r * sg * et / (a * b)) * (1 - std::exp(-a * T)) +
                           sg * sg / (2 * a * a) * (1 - std::exp(-2 * a * T)) +
                           r * sg * et / (b * (a + b)) * (1 - std::exp(-(a + b) * T));
        const double muy = -(et * et / (b * b) + r * sg * et / (a * b)) * (1 - std::exp(-b * T)) +
                           et * et / (2 * b * b) * (1 - std::exp(-2 * b * T)) +
                           r * sg * et / (a * (a + b)) * (1 - std::exp(-(a + b) * T));
        const double sx = sg * std::sqrt((1 - std::exp(-2 * a * T)) / (2 * a));
        const double sy = et * std::sqrt((1 - std::exp(-2 * b * T)) / (2 * b));
        const double rxy = r * sg * et / ((a + b) * sx * sy) * (1 - std::exp(-(a + b) * T));
        auto s = SwaptionSpec::regular(T, cs.tenor, 0.0, true, cs.freq);
        s.strike = m.forward_swap_rate(s) + cs.dK;
        const ExpirySwap sw(m, s);
        const double sq = std::sqrt(1 - rxy * rxy);
        for (bool payer : {true, false}) {
            s.payer = payer;
            const double om = payer ? 1.0 : -1.0;
            auto outer = [&](double z1) {
                const double x = mux + sx * z1;
                auto yv = [&](double z2) { return muy + sy * (rxy * z1 + sq * z2); };
                auto inner = [&](double z2) { return math::norm_pdf(z2) * std::max(om * sw.value(x, yv(z2)), 0.0); };
                // The swap value increases in y: locate the exercise boundary by bisection and integrate
                // only the smooth exercised part (a kink inside a Kronrod panel fools its error estimate).
                double lo = -9.0, hi = 9.0;
                if (sw.value(x, yv(lo)) >= 0.0) hi = lo;
                else if (sw.value(x, yv(hi)) <= 0.0) lo = hi;
                else
                    for (int it = 0; it < 200; ++it) {
                        const double mid = 0.5 * (lo + hi);
                        (sw.value(x, yv(mid)) > 0.0 ? hi : lo) = mid;
                    }
                const double k = 0.5 * (lo + hi);
                const double a0 = payer ? k : -9.0, b0 = payer ? 9.0 : k;
                return b0 > a0 ? math::norm_pdf(z1) * math::integrate_adaptive(inner, a0, b0, 1e-14, 2000) : 0.0;
            };
            const double brute = curve.df(T) * math::integrate_adaptive(outer, -9.0, 9.0, 1e-13, 2000);
            // Both sides are quadratures of smooth integrands at tolerances <= 1e-11 per unit
            // notional; 1e-10 leaves margin and is 1000x tighter than the spec's 1e-7 target.
            EXPECT_NEAR(m.swaption(s), brute, 1e-10) << "T " << T << " payer " << payer;
        }
    }
}

TEST(Swaption, ConditionalPriceIsMartingale) {
    // Phase 2 values swaptions on paths: E[D(0,t) Swpt(t | x_t, y_t)] = Swpt(0).
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    auto s = SwaptionSpec::regular(3.0, 2.0, 0.0, true, 1);
    s.strike = m.forward_swap_rate(s);
    const double t = 1.5;
    const sim::G2ppSimulator simr(m, {0.0, t});
    sim::SimConfig cfg;
    cfg.n_paths = 4000;
    cfg.seed = 5;
    const auto sc = simr.simulate(cfg);
    test::Stats st;
    for (std::size_t p = 0; p < sc.n_paths; ++p)
        st.add(sc.disc_at(1, p) * m.swaption(t, sc.x_at(1, p), sc.y_at(1, p), s, 1e-9));
    EXPECT_NEAR(m.swaption(s), st.mean(), 4.0 * st.se()); // 4 s.e.
    // At expiry the conditional price is the intrinsic value.
    EXPECT_NEAR(m.swaption(3.0, 0.01, -0.004, s), payoff_at_expiry(m, s, 0.01, -0.004), 1e-15);
}

TEST(Swaption, TinyMeanReversionMatchesMonteCarloAndIsContinuous) {
    // Reviewer repro: G2pp{0.3, 1e-16, ...} 10y x 10y payer was 0.060798 vs 0.064880 at b = 1e-7.
    const auto curve = test::sample_curve();
    auto price = [&](double b) {
        const G2pp m(curve, {0.3, b, 0.01, 0.008, -0.7});
        auto s = SwaptionSpec::regular(10.0, 10.0, 0.0, true, 1);
        s.strike = m.forward_swap_rate(s);
        return m.swaption(s);
    };
    // dPrice/db is O(price * T) ~ 1, so b = 1e-16 vs 1e-10 may differ by ~1e-10: tolerance 1e-9.
    EXPECT_NEAR(price(1e-16), price(1e-10), 1e-9);
    EXPECT_NEAR(price(3.2e-96), price(1e-16), 1e-12); // O(b) change far below rounding
    // b = 1e-7 vs 1e-16: O(1e-7) apart, not the 6% gap of the bug.
    EXPECT_NEAR(price(1e-16), price(1e-7), 1e-6);

    // Independent check against MC with b = 1e-16 (exact one-step simulation to expiry).
    const G2pp m(curve, {0.3, 1e-16, 0.01, 0.008, -0.7});
    auto s = SwaptionSpec::regular(10.0, 10.0, 0.0, true, 1);
    s.strike = m.forward_swap_rate(s);
    const sim::G2ppSimulator simr(m, {0.0, 10.0});
    sim::SimConfig cfg;
    cfg.n_paths = 200000;
    cfg.seed = 31;
    const auto sc = simr.simulate(cfg);
    const ExpirySwap sw(m, s);
    test::Stats st;
    for (std::size_t p = 0; p < sc.n_paths; ++p)
        st.add(sc.disc_at(1, p) * std::max(sw.value(sc.x_at(1, p), sc.y_at(1, p)), 0.0));
    EXPECT_NEAR(m.swaption(s), st.mean(), 4.0 * st.se()); // 4 s.e.
}

TEST(Swaption, EmptySpecThrowsEverywhere) {
    // Reviewer repro: forward_swap_rate on an empty spec dereferenced pay_times.back() (segfault).
    const G2pp m(test::sample_curve(), test::typical_params());
    SwaptionSpec s;
    s.expiry = 1.0;
    EXPECT_THROW((void)m.forward_swap_rate(s), std::invalid_argument);
    EXPECT_THROW((void)m.forward_swap_value(s), std::invalid_argument);
    EXPECT_THROW((void)m.annuity(s), std::invalid_argument);
    EXPECT_THROW((void)m.swaption(s), std::invalid_argument);
    EXPECT_THROW((void)m.swaption(0.5, 0.0, 0.0, s), std::invalid_argument);
}

TEST(Swaption, InvalidSpecsThrow) {
    const G2pp m(test::sample_curve(), test::typical_params());
    auto s = SwaptionSpec::regular(1.0, 2.0, 0.03, true);
    s.strike = -0.01;
    EXPECT_THROW((void)m.swaption(s), std::invalid_argument);
    s = SwaptionSpec::regular(1.0, 2.0, 0.03, true);
    s.pay_times[1] = 1.5; // not increasing
    EXPECT_THROW((void)m.swaption(s), std::invalid_argument);
    s = SwaptionSpec::regular(1.0, 2.0, 0.03, true);
    s.accruals.pop_back();
    EXPECT_THROW((void)m.swaption(s), std::invalid_argument);
    EXPECT_THROW((void)SwaptionSpec::regular(1.0, 1.3, 0.03, true, 1), std::invalid_argument);
}
