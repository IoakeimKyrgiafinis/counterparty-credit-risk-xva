#include "ccr/math/quadrature.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <stdexcept>

using namespace ccr;
using model::G2pp;
using model::G2ppParams;

TEST(G2ppParams, ValidationRejectsBadInputs) {
    EXPECT_NO_THROW(test::typical_params().validate());
    auto bad = [](auto mutate) {
        G2ppParams p = test::typical_params();
        mutate(p);
        EXPECT_THROW(p.validate(), std::invalid_argument);
    };
    bad([](G2ppParams& p) { p.sigma = -0.01; });
    bad([](G2ppParams& p) { p.eta = 0.0; });
    bad([](G2ppParams& p) { p.a = -0.1; });
    bad([](G2ppParams& p) { p.b = 0.0; });
    bad([](G2ppParams& p) { p.rho = 1.0; });
    bad([](G2ppParams& p) { p.rho = -1.2; });
    bad([](G2ppParams& p) { p.b = p.a + 1e-9; });
    bad([](G2ppParams& p) { p.sigma = std::nan(""); });
    EXPECT_THROW(G2pp(test::sample_curve(), G2ppParams{0.5, 0.5, 0.01, 0.01, 0.0}), std::invalid_argument);
}

TEST(G2pp, ReproducesInitialCurve) {
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    // Spec: zcb(0, T, 0, 0) == P(0, T) to 1e-14. At t = 0 the V terms cancel exactly
    // (V(0,T) - V(0,T) + V(0,0)), so only exp/log rounding remains.
    for (int i = 1; i <= 400; ++i) {
        const double T = 0.1 * i * 0.9137; // off-pillar, up to ~36.5y (beyond the last pillar)
        EXPECT_NEAR(m.zcb(0.0, T, 0.0, 0.0), curve.df(T), 1e-14) << T;
    }
    EXPECT_NEAR(m.zcb(0.0, 0.0, 0.0, 0.0), 1.0, 1e-16);
}

namespace {
// Independent quadratures of the defining integrals (B(p,u) = -expm1(-p u)/p, the definition, which
// is exact even for p near underflow). Two passes: a rough value sets a 1e-15 relative tolerance.
template <class F>
double quad_rel(F f, double tau) {
    const double rough = math::integrate_adaptive(f, 0.0, tau, 1e-300, 64);
    return math::integrate_adaptive(f, 0.0, tau, 1e-15 * std::abs(rough), 4000);
}
double C_quad(double p, double q, double tau) {
    return quad_rel([&](double u) { return std::expm1(-p * u) / p * std::expm1(-q * u) / q; }, tau);
}
double E_quad(double p, double q, double tau) {
    return quad_rel([&](double u) { return -std::exp(-p * u) * std::expm1(-q * u) / q; }, tau);
}
} // namespace

TEST(G2pp, BIntegralsMatchQuadrature) {
    // All three regimes of g2_C / g2_E and their switch points: (p+q) tau <= 1 (double series),
    // min rate x tau < 2 with the other rate anything (small-rate expansion), both >= 2 (closed
    // form). Rates from 3.2e-96 (the reviewer's calibrated b) to 20, tau up to 50, mixed regimes.
    // Tolerance 1e-12 relative: the implementation is ~1e-14 against a long-double reference and
    // the double quadrature of the smooth integrand is ~1e-15.
    const double rates[] = {3.2e-96, 1e-16, 1e-12, 1e-8, 1e-3, 0.03, 0.12, 0.6, 3.0, 20.0};
    int n = 0;
    for (double p : rates) {
        for (double q : rates) {
            for (double tau : {1.0 / 365, 0.25, 1.0 / (p + q), 1.0001 / (p + q), 2.0 / std::min(p, q),
                               1.999 / std::min(p, q), 2.0, 10.0, 30.0, 50.0}) {
                if (!(tau <= 50.0)) continue;
                const double c = model::g2_C(p, q, tau), e = model::g2_E(p, q, tau);
                EXPECT_NEAR(c, C_quad(p, q, tau), 1e-12 * std::abs(c)) << p << " " << q << " " << tau;
                EXPECT_NEAR(e, E_quad(p, q, tau), 1e-12 * std::abs(e)) << p << " " << q << " " << tau;
                ++n;
            }
        }
    }
    EXPECT_GT(n, 600);
    // Reviewer repro: g2_C(0.12, 3.2e-96, tau) returned 0 at tau = 10 and 9e81 at tau = 30.
    EXPECT_NEAR(model::g2_C(0.12, 3.2e-96, 10.0), C_quad(0.12, 3.2e-96, 10.0), 1e-12 * 221.43);
    EXPECT_NEAR(model::g2_C(0.12, 3.2e-96, 30.0), C_quad(0.12, 3.2e-96, 30.0), 1e-12 * 3244.0);
}

TEST(G2pp, TinyMeanReversionMatchesBrownianLimit) {
    // b -> 0 turns y into eta W2, so B(b,u) -> u and, independently of g2_C,
    //   V(0,T) -> sigma^2 C(a,a) + eta^2 T^3/3 + 2 rho sigma eta int_0^T u B(a,u) du,
    //   int_0^T u B(a,u) du = (T^2/2 - (1 - e^{-aT}(1 + aT)) / a^2) / a,
    //   C(a,a,T) = (T - 2 B(a,T) + B(2a,T)) / a^2  (a = 0.6: no cancellation issue).
    // With b <= 1e-8 the O(b T) model difference is <= 5e-7 relative at T = 50, hence the tolerance
    // 1e-6 (b = 1e-8) and 1e-12 (b = 1e-16, 1e-300 where O(bT) is below rounding).
    const auto curve = test::sample_curve();
    for (double b : {1e-8, 1e-16, 1e-300}) {
        const model::G2ppParams p{0.6, b, 0.012, 0.009, -0.75};
        const G2pp m(curve, p);
        const double tol = b > 1e-10 ? 1e-6 : 1e-12;
        for (double T : {0.5, 5.0, 20.0, 50.0}) {
            const double a = p.a, Ba = -std::expm1(-a * T) / a, B2a = -std::expm1(-2 * a * T) / (2 * a);
            const double caa = (T - 2 * Ba + B2a) / (a * a);
            const double cab = (0.5 * T * T - (1 - std::exp(-a * T) * (1 + a * T)) / (a * a)) / a;
            const double v = p.sigma * p.sigma * caa + p.eta * p.eta * T * T * T / 3 + 2 * p.rho * p.sigma * p.eta * cab;
            EXPECT_NEAR(m.V(0.0, T), v, tol * v) << b << " " << T;
            EXPECT_NEAR(m.V(3.0, 3.0 + T), v, tol * v) << b << " " << T;
        }
        EXPECT_NEAR(m.zcb(0.0, 30.0, 0.0, 0.0), curve.df(30.0), 1e-14);
        EXPECT_TRUE(std::isfinite(m.zcb(5.0, 30.0, 0.01, -0.02)));
    }
}

TEST(G2pp, VMatchesBrigoMercurioFormula) {
    // Brigo-Mercurio eq. (4.10), written out with explicit exponentials (independent of g2_C).
    const G2ppParams p = test::typical_params();
    const G2pp m(test::sample_curve(), p);
    const double a = p.a, b = p.b, s = p.sigma, e = p.eta, r = p.rho;
    for (double tau : {2.0, 7.0, 20.0}) { // tau >= 2 keeps the explicit form's cancellation < 1e-11
        const double v = s * s / (a * a) * (tau + 2.0 / a * std::exp(-a * tau) - 0.5 / a * std::exp(-2 * a * tau) - 1.5 / a) +
                         e * e / (b * b) * (tau + 2.0 / b * std::exp(-b * tau) - 0.5 / b * std::exp(-2 * b * tau) - 1.5 / b) +
                         2.0 * r * s * e / (a * b) *
                             (tau + std::expm1(-a * tau) / a + std::expm1(-b * tau) / b -
                              std::expm1(-(a + b) * tau) / (a + b));
        // The explicit form cancels terms of size 1/b^3 ~ 1.6e4 against a result ~ tau^3: 1e-10 rel.
        EXPECT_NEAR(m.V(1.0, 1.0 + tau), v, 1e-10 * v) << tau;
    }
}

TEST(G2pp, ZbiPutCallParity) {
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    for (double T : {0.5, 1.0, 5.0}) {
        for (double S : {T + 0.25, T + 2.0, T + 10.0}) {
            const double fwd = curve.df(S) / curve.df(T);
            for (double k : {0.8, 1.0, 1.2}) {
                const double K = k * fwd;
                const double c = m.zbo(T, S, K, true), pt = m.zbo(T, S, K, false);
                // Spec: 1e-12. Phi(x) + Phi(-x) = 1 up to rounding, prices are O(1).
                EXPECT_NEAR(c - pt, curve.df(S) - K * curve.df(T), 1e-12);
                EXPECT_GE(c, 0.0);
                EXPECT_GE(pt, 0.0);
            }
        }
    }
    // Invalid strike / ordering.
    EXPECT_THROW((void)m.zbo(2.0, 1.0, 0.9, true), std::invalid_argument);
    EXPECT_THROW((void)m.zbo(1.0, 2.0, -0.9, true), std::invalid_argument);
}

TEST(G2pp, ZbiAndCapletMatchMonteCarlo) {
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const double T = 3.0, S = 5.0;
    const sim::G2ppSimulator simr(m, {0.0, T});
    sim::SimConfig cfg;
    cfg.n_paths = 200000;
    cfg.seed = 7;
    const auto sc = simr.simulate(cfg);
    const auto zc = m.zcb_coeffs(T, S);
    const double fwd = curve.df(S) / curve.df(T);
    for (double k : {0.97, 1.0, 1.03}) { // bond vol ~2.5%: ITM / ATM / OTM
        const double K = k * fwd;
        test::Stats call, put;
        for (std::size_t p = 0; p < sc.n_paths; ++p) {
            const double d = sc.disc_at(1, p), bond = zc(sc.x_at(1, p), sc.y_at(1, p));
            call.add(d * std::max(bond - K, 0.0));
            put.add(d * std::max(K - bond, 0.0));
        }
        // 4 standard errors: a correct closed form fails with probability ~6e-5 per check.
        EXPECT_NEAR(m.zbo(T, S, K, true), call.mean(), 4.0 * call.se()) << k;
        EXPECT_NEAR(m.zbo(T, S, K, false), put.mean(), 4.0 * put.se()) << k;
    }
    // Caplet on the simple rate over [T, T + 0.5] paid at T + 0.5.
    const double T2 = T + 0.5, delta = 0.5;
    const auto zc2 = m.zcb_coeffs(T, T2);
    const double Fr = curve.fwd_rate(T, T2);
    for (double K : {Fr - 0.01, Fr, Fr + 0.01}) {
        test::Stats cap, flo;
        for (std::size_t p = 0; p < sc.n_paths; ++p) {
            const double bond = zc2(sc.x_at(1, p), sc.y_at(1, p));
            const double L = (1.0 / bond - 1.0) / delta;
            // Paid at T2: discount with D(0,T) P(T,T2).
            const double d = sc.disc_at(1, p) * bond;
            cap.add(d * delta * std::max(L - K, 0.0));
            flo.add(d * delta * std::max(K - L, 0.0));
        }
        EXPECT_NEAR(m.caplet(T, T2, delta, K, true), cap.mean(), 4.0 * cap.se()) << K;     // 4 s.e.
        EXPECT_NEAR(m.caplet(T, T2, delta, K, false), flo.mean(), 4.0 * flo.se()) << K;    // 4 s.e.
    }
}

TEST(G2pp, ConditionalZbiMatchesMonteCarloFromFutureState) {
    // zbo at t > 0 from state (x_t, y_t): E[D(0,t) ZBC(t, T, S | x_t, y_t)] = ZBC(0, T, S).
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const double t = 1.0, T = 3.0, S = 6.0, K = curve.df(S) / curve.df(T);
    const sim::G2ppSimulator simr(m, {0.0, t});
    sim::SimConfig cfg;
    cfg.n_paths = 100000;
    cfg.seed = 99;
    const auto sc = simr.simulate(cfg);
    test::Stats st;
    for (std::size_t p = 0; p < sc.n_paths; ++p)
        st.add(sc.disc_at(1, p) * m.zbo(t, T, S, K, true, sc.x_at(1, p), sc.y_at(1, p)));
    EXPECT_NEAR(m.zbo(T, S, K, true), st.mean(), 4.0 * st.se()); // 4 s.e.
}
