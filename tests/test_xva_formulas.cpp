// Phase 5 XVA formula tests on synthetic exposure profiles (no simulation): closed forms, the integration
// rules, acceptance tests 3, 4 and 6, the per-path standard errors and input validation.
#include "ccr/credit/hazard_curve.hpp"
#include "ccr/xva/xva.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <functional>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ccr;
using credit::HazardCurve;
using xva::DiscountedExposure;
using xva::Measure;
using xva::Rule;
using xva::XvaOptions;

namespace {

std::vector<double> monthly(double T) {
    std::vector<double> d;
    for (int k = 0; k <= static_cast<int>(std::lround(T * 12)); ++k) d.push_back(k / 12.0);
    return d;
}

// Two deterministic paths with D = 1: path 0 = 2 pos(t), path 1 = -2 neg(t), so dEE(t) = pos(t), dENE(t) = -neg(t).
DiscountedExposure synth(const std::vector<double>& dates, const std::function<double(double)>& pos,
                         const std::function<double(double)>& neg, const std::string& id = "S") {
    std::vector<std::vector<double>> v(dates.size()), d(dates.size());
    std::vector<std::span<const double>> vs, ds;
    for (std::size_t k = 0; k < dates.size(); ++k) {
        v[k] = {2.0 * pos(dates[k]), -2.0 * neg(dates[k])};
        d[k] = {1.0, 1.0};
        vs.emplace_back(v[k]);
        ds.emplace_back(d[k]);
    }
    return xva::make_discounted_exposure(id, dates, vs, ds, exposure::SamplingInfo{});
}

double rel(double a, double b) { return std::abs(a - b) / std::abs(b); }

// Random sample: n paths, nd dates, N(mu, sigma) values and a random discount factor near exp(-0.03 t).
struct Sample {
    std::vector<double> dates;
    std::size_t n{};
    std::vector<std::vector<double>> v, d;
    DiscountedExposure make(const exposure::SamplingInfo& s, const std::string& id = "S") const {
        std::vector<std::span<const double>> vs(v.begin(), v.end()), ds(d.begin(), d.end());
        return xva::make_discounted_exposure(id, dates, vs, ds, s);
    }
};
Sample random_sample(std::size_t n, std::uint64_t seed, double mu = 0.1) {
    Sample s;
    s.dates = monthly(5.0);
    s.n = n;
    std::mt19937_64 g(seed);
    std::normal_distribution<double> nd(0.0, 1.0);
    for (const double t : s.dates) {
        std::vector<double> v(n), d(n);
        for (std::size_t p = 0; p < n; ++p) {
            v[p] = mu + 0.5 * std::sqrt(t + 0.1) * nd(g);
            d[p] = std::exp(-0.03 * t) * (1.0 + 0.01 * nd(g));
        }
        s.v.push_back(std::move(v));
        s.d.push_back(std::move(d));
    }
    return s;
}

// Reference per-path XVA written directly from the spec formulas (midpoint rule) for a sample, with units of m
// consecutive paths. Returns {value, se} for CVA, DVA, BCVA, BDVA, FCA, FBA.
struct Ref {
    double val[6], se[6];
};
Ref reference(const Sample& s, std::size_t m, const HazardCurve& c, const HazardCurve& b, double sf, double sl) {
    const std::size_t nd = s.dates.size(), nu = s.n / m;
    std::vector<std::vector<double>> unit(6, std::vector<double>(nu, 0.0));
    for (std::size_t p = 0; p < s.n; ++p) {
        for (std::size_t i = 1; i < nd; ++i) {
            const double t0 = s.dates[i - 1], t1 = s.dates[i], tm = 0.5 * (t0 + t1);
            const auto pos = [&](std::size_t k) { return s.d[k][p] * std::max(s.v[k][p], 0.0); };
            const auto neg = [&](std::size_t k) { return -s.d[k][p] * std::min(s.v[k][p], 0.0); };
            const double ee = 0.5 * (pos(i - 1) + pos(i)), ne = 0.5 * (neg(i - 1) + neg(i));
            const double dc = c.survival(t0) - c.survival(t1), db = b.survival(t0) - b.survival(t1);
            const double sc = c.survival(tm), sb = b.survival(tm);
            const double w = 1.0 / static_cast<double>(m);
            auto& u = unit;
            const std::size_t g = p / m;
            u[0][g] += w * (1.0 - c.recovery()) * ee * dc;
            u[1][g] += w * (1.0 - b.recovery()) * ne * db;
            u[2][g] += w * (1.0 - c.recovery()) * ee * dc * sb;
            u[3][g] += w * (1.0 - b.recovery()) * ne * db * sc;
            u[4][g] += w * sf * ee * (t1 - t0) * sc * sb;
            u[5][g] += w * sl * ne * (t1 - t0) * sc * sb;
        }
    }
    Ref r{};
    for (int k = 0; k < 6; ++k) {
        double mean = 0.0;
        for (const double x : unit[k]) mean += x;
        mean /= static_cast<double>(nu);
        double q = 0.0;
        for (const double x : unit[k]) q += (x - mean) * (x - mean);
        r.val[k] = mean;
        r.se[k] = std::sqrt(q / (static_cast<double>(nu) * static_cast<double>(nu - 1)));
    }
    return r;
}

XvaOptions funding(double sf, double sl) {
    XvaOptions o;
    o.borrow = xva::FundingCurve::flat(sf);
    o.lend = xva::FundingCurve::flat(sl);
    return o;
}

} // namespace

// ---- closed forms with a constant exposure --------------------------------------------------------------

TEST(XvaFormulas, ConstantExposureClosedForms) {
    const double T = 10.0, e = 1.0, ne = 0.6, lc = 0.03, lb = 0.015, sf = 0.01, sl = 0.006;
    const HazardCurve c = HazardCurve::flat(lc, 0.4), b = HazardCurve::flat(lb, 0.5);
    const auto ex = synth(monthly(T), [&](double) { return e; }, [&](double) { return ne; });
    XvaOptions o = funding(sf, sl);
    const auto r = xva::compute_xva(ex, c, b, o);
    // Unilateral: the survival differences telescope, so CVA = (1 - R) E (1 - exp(-lambda T)) exactly.
    EXPECT_NEAR(r.cva().value, 0.6 * e * (1.0 - std::exp(-lc * T)), 1e-13);
    EXPECT_NEAR(r.dva().value, 0.5 * ne * (1.0 - std::exp(-lb * T)), 1e-13);
    // Bilateral / funding: continuous-time integrals int lambda_c exp(-(lc + lb) t) dt etc. The midpoint
    // evaluation of the other party's survival has relative error ~ (k dt)^2 / 24 with k = lc + lb = 0.045 and
    // dt = 1/12: 6e-7; 1e-5 allows for it.
    const double k = lc + lb, joint = (1.0 - std::exp(-k * T)) / k;
    EXPECT_NEAR(r.bcva().value, 0.6 * e * lc * joint, 1e-5 * r.bcva().value);
    EXPECT_NEAR(r.bdva().value, 0.5 * ne * lb * joint, 1e-5 * r.bdva().value);
    EXPECT_NEAR(r.fca().value, sf * e * joint, 1e-5 * r.fca().value);
    EXPECT_NEAR(r.fba().value, sl * ne * joint, 1e-5 * r.fba().value);
    // total = -BCVA + BDVA - FCA by default; FBA only with include_fba (E4)
    EXPECT_DOUBLE_EQ(r.total().value, -r.bcva().value + r.bdva().value - r.fca().value);
    o.include_fba = true;
    const auto r2 = xva::compute_xva(ex, c, b, o);
    EXPECT_DOUBLE_EQ(r2.total().value, -r2.bcva().value + r2.bdva().value - r2.fca().value + r2.fba().value);
    EXPECT_DOUBLE_EQ(r2.bcva().value, r.bcva().value);
    // bilateral adjustments are below unilateral ones
    EXPECT_LT(r.bcva().value, r.cva().value);
    EXPECT_LT(r.bdva().value, r.dva().value);
    // no funding spread by default, symmetric funding by default
    const auto r3 = xva::compute_xva(ex, c, b);
    EXPECT_EQ(r3.fca().value, 0.0);
    EXPECT_EQ(r3.fba().value, 0.0);
    XvaOptions sym;
    sym.borrow = xva::FundingCurve::flat(0.01);
    const auto r4 = xva::compute_xva(ex, c, b, sym);
    EXPECT_NEAR(r4.fba().value / r4.fca().value, ne / e, 1e-12); // same spread, exposures e and ne
    XvaOptions nolend = funding(0.01, 0.0); // asymmetric: no benefit for lending
    EXPECT_EQ(xva::compute_xva(ex, c, b, nolend).fba().value, 0.0);
}

TEST(XvaFormulas, PiecewiseFundingCurveAndTimeVaryingHazards) {
    // Funding spread 50 bp on (0, 2], 150 bp after; constant exposure 1; no credit (survival 1 for FCA's joint
    // factor needs hazards 0): FCA = int s_f(t) dt = 0.005 * 2 + 0.015 * 3 exactly (the spread changes on a grid date).
    const auto ex = synth(monthly(5.0), [](double) { return 1.0; }, [](double) { return 0.0; });
    XvaOptions o;
    o.borrow = {{2.0, 3.0}, {0.005, 0.015}};
    const HazardCurve none;
    EXPECT_NEAR(xva::compute_xva(ex, none, none, o).fca().value, 0.005 * 2 + 0.015 * 3, 1e-13);
    // piecewise hazard: CVA = LGD E (1 - S(T)) with S from the cumulative hazard
    const HazardCurve h({1.0, 3.0}, {0.01, 0.05}, 0.4);
    const auto cv = xva::compute_xva(ex, h, none).cva().value;
    EXPECT_NEAR(cv, 0.6 * (1.0 - std::exp(-(0.01 + 0.10 + 0.10))), 1e-13);
}

// ---- integration rules ------------------------------------------------------------------------------------

TEST(XvaFormulas, MidpointRuleBeatsRightEndpointOnARampingExposure) {
    // dEE(t) = t: CVA = (1 - R) int_0^T t lambda exp(-lambda t) dt = (1 - R) (1 - exp(-lT) (1 + lT)) / l.
    const double T = 5.0, l = 0.05;
    const HazardCurve c = HazardCurve::flat(l, 0.4), none;
    const auto ex = synth(monthly(T), [](double t) { return t; }, [](double) { return 0.0; });
    const double exact = 0.6 * (1.0 - std::exp(-l * T) * (1.0 + l * T)) / l;
    XvaOptions mid, right;
    right.rule = Rule::RightEndpoint;
    const double vm = xva::compute_xva(ex, c, none, mid).cva().value;
    const double vr = xva::compute_xva(ex, c, none, right).cva().value;
    // Midpoint: the exposure average is exact for a ramp and only the interval weighting is approximated:
    // midpoint-rule error of the integral of t lambda exp(-lambda t): ~ dt^2 / 24 * (lambda-sized factor), observed 1.2e-5;
    // 5e-5 allows for it.
    EXPECT_NEAR(vm, exact, 5e-5 * exact);
    // The right end point rule overstates a growing exposure by about dt / 2 relative to the ramp's centre.
    EXPECT_GT(vr, exact);
    EXPECT_GT(vr - exact, 100.0 * std::abs(vm - exact));
    // identical on a constant exposure
    const auto cst = synth(monthly(T), [](double) { return 1.0; }, [](double) { return 0.0; });
    EXPECT_NEAR(xva::compute_xva(cst, c, none, mid).cva().value, xva::compute_xva(cst, c, none, right).cva().value, 1e-13);
}

// ---- acceptance tests 3 and 4 ---------------------------------------------------------------------------------

TEST(XvaFormulas, ZeroSpreadOrFullRecoveryGivesZeroCvaAndCvaIsLinearInLgd) {
    const auto disc = test::sample_curve();
    const auto ex = synth(monthly(5.0), [](double t) { return 2.0 + t; }, [](double) { return 1.0; });
    const HazardCurve own = HazardCurve::flat(0.01);
    // zero spread -> bootstrapped hazard 0 -> CVA = 0 exactly
    const auto h0 = credit::bootstrap_hazard_curve(disc, std::vector<credit::CdsQuote>{{1.0, 0.0}, {5.0, 0.0}}, 0.4);
    const auto r0 = xva::compute_xva(ex, h0, own, funding(0.01, 0.01));
    EXPECT_EQ(r0.cva().value, 0.0);
    EXPECT_EQ(r0.bcva().value, 0.0);
    EXPECT_EQ(r0.fca().value, xva::compute_xva(ex, HazardCurve(), own, funding(0.01, 0.01)).fca().value); // no counterparty default
    // R = 1 -> CVA = 0 (also bilateral)
    const HazardCurve full({1.0}, {0.03}, 1.0);
    const auto rf = xva::compute_xva(ex, full, own);
    EXPECT_EQ(rf.cva().value, 0.0);
    EXPECT_EQ(rf.bcva().value, 0.0);
    EXPECT_GT(rf.dva().value, 0.0); // own default is unaffected
    // linear in (1 - R) on the same hazards, for CVA, BCVA and (own recovery) DVA, BDVA
    const HazardCurve a({1.0, 5.0}, {0.02, 0.04}, 0.4), b({1.0, 5.0}, {0.02, 0.04}, 0.7);
    const auto ra = xva::compute_xva(ex, a, a), rb = xva::compute_xva(ex, b, b);
    // Same hazards: the ratio is exactly the ratio of the loss given default up to rounding (1e-13 relative).
    EXPECT_LT(rel(rb.cva().value / ra.cva().value, 0.3 / 0.6), 1e-13);
    EXPECT_LT(rel(rb.bcva().value / ra.bcva().value, 0.3 / 0.6), 1e-13);
    EXPECT_LT(rel(rb.dva().value / ra.dva().value, 0.3 / 0.6), 1e-13);
    EXPECT_LT(rel(rb.bdva().value / ra.bdva().value, 0.3 / 0.6), 1e-13);
}

TEST(XvaFormulas, BilateralTendsToUnilateralWhenOwnSpreadVanishes) {
    const auto ex = synth(monthly(5.0), [](double t) { return 1.0 + t; }, [](double t) { return 0.5 + 0.2 * t; });
    const HazardCurve c = HazardCurve::flat(0.03);
    const auto zero = xva::compute_xva(ex, c, HazardCurve());
    EXPECT_EQ(zero.bcva().value, zero.cva().value); // S_b = 1: exactly equal
    EXPECT_EQ(zero.bdva().value, 0.0);
    EXPECT_EQ(zero.dva().value, 0.0);
    // continuity: the own spread -> 0 (hazard 1e-9) moves BCVA by relative 1e-9 * 5 (survival of the own name)
    const auto tiny = xva::compute_xva(ex, c, HazardCurve::flat(1e-9));
    EXPECT_NEAR(tiny.bcva().value, tiny.cva().value, 1e-7 * tiny.cva().value);
    // and with a real own spread bilateral CVA is strictly smaller
    EXPECT_LT(xva::compute_xva(ex, c, HazardCurve::flat(0.02)).bcva().value, zero.cva().value);
}

// ---- per-path standard errors (E7) ----------------------------------------------------------------------------

TEST(XvaFormulas, ValuesAndStandardErrorsMatchAPerPathReferenceForEverySamplingScheme) {
    const HazardCurve c({1.0, 5.0}, {0.02, 0.04}, 0.4), b({2.0}, {0.015}, 0.5);
    const double sf = 0.012, sl = 0.007;
    struct Case {
        exposure::SamplingInfo s;
        std::size_t m;
    };
    const auto s = random_sample(2000, 7);
    for (const Case cs : {Case{{sim::RngKind::Pseudo, false, 1}, 1}, Case{{sim::RngKind::Pseudo, true, 1}, 2},
                          Case{{sim::RngKind::Sobol, false, 4}, 500}}) {
        const auto ex = s.make(cs.s);
        const auto r = xva::compute_xva(ex, c, b, funding(sf, sl));
        const auto ref = reference(s, cs.m, c, b, sf, sl);
        EXPECT_EQ(r.n_units, s.n / cs.m);
        ASSERT_TRUE(r.se_available);
        for (int k = 0; k < 6; ++k) {
            // Same formulas, summed in a different order: rounding only.
            EXPECT_LT(rel(r.est[k].value, ref.val[k]), 1e-11) << "measure " << k << " m=" << cs.m;
            EXPECT_LT(rel(r.est[k].se, ref.se[k]), 1e-9) << "measure " << k << " m=" << cs.m;
        }
        // total = -BCVA + BDVA - FCA, per unit hence in s.e. too
        EXPECT_NEAR(r.total().value, -ref.val[2] + ref.val[3] - ref.val[4], 1e-11 * std::abs(ref.val[2]));
        // the mean-only path gives the same values and no s.e.
        XvaOptions mo = funding(sf, sl);
        mo.standard_errors = false;
        const auto rm = xva::compute_xva(ex, c, b, mo);
        for (int k = 0; k < 7; ++k) {
            EXPECT_LT(rel(rm.est[k].value, r.est[k].value), 1e-11) << k;
            EXPECT_TRUE(std::isnan(rm.est[k].se));
        }
        EXPECT_TRUE(rm.units[0].empty());
        // antithetic pairing really changes the s.e. (it is not the plain iid one)
    }
    // One Sobol sequence: values, no s.e.
    const auto single = xva::compute_xva(s.make({sim::RngKind::Sobol, false, 1}), c, b);
    EXPECT_FALSE(single.se_available);
    EXPECT_TRUE(std::isnan(single.cva().se));
    EXPECT_NEAR(single.cva().value, reference(s, 1, c, b, 0, 0).val[0], 1e-11);
}

TEST(XvaFormulas, TotalCarriesTheStandardErrorOfTheSumOfPaths) {
    const HazardCurve own = HazardCurve::flat(0.01, 0.4);
    const std::vector<HazardCurve> cps{HazardCurve::flat(0.02, 0.4), HazardCurve({3.0}, {0.05}, 0.3)};
    const auto s1 = random_sample(1000, 21, 0.2), s2 = random_sample(1000, 22, -0.1);
    const exposure::SamplingInfo si{sim::RngKind::Pseudo, true, 1};
    const std::vector<DiscountedExposure> ex{s1.make(si, "A"), s2.make(si, "B")};
    const auto pf = xva::compute_xva(ex, cps, own);
    ASSERT_EQ(pf.sets.size(), 2u);
    EXPECT_EQ(pf.total.netting_set_id, "TOTAL");
    EXPECT_NEAR(pf.total.cva().value, pf.sets[0].cva().value + pf.sets[1].cva().value, 1e-14);
    // reference: CVA per pair summed over the sets, then the s.e. of the pair sums
    const auto r1 = reference(s1, 2, cps[0], own, 0, 0), r2 = reference(s2, 2, cps[1], own, 0, 0);
    EXPECT_NEAR(pf.total.cva().value, r1.val[0] + r2.val[0], 1e-11 * pf.total.cva().value);
    // Both sets use independent random numbers here, so variances add (in expectation); with 500 pairs per set
    // the sample variances differ by ~6%, so the s.e. of the total agrees with sqrt(se1^2 + se2^2) within 15%.
    // The exact check is on the unit sums: recompute the s.e. from them.
    const auto& u1 = pf.sets[0].units[0];
    const auto& u2 = pf.sets[1].units[0];
    double mean = 0.0;
    for (std::size_t u = 0; u < u1.size(); ++u) mean += u1[u] + u2[u];
    mean /= static_cast<double>(u1.size());
    double q = 0.0;
    for (std::size_t u = 0; u < u1.size(); ++u) q += (u1[u] + u2[u] - mean) * (u1[u] + u2[u] - mean);
    const double n = static_cast<double>(u1.size());
    EXPECT_NEAR(pf.total.cva().se, std::sqrt(q / (n * (n - 1.0))), 1e-12 * pf.total.cva().se);
    EXPECT_NEAR(pf.total.cva().se, std::hypot(pf.sets[0].cva().se, pf.sets[1].cva().se), 0.15 * pf.total.cva().se);

    // Sets from different simulations are rejected.
    const std::vector<DiscountedExposure> bad{s1.make(si, "A"), s2.make({sim::RngKind::Pseudo, false, 1}, "B")};
    EXPECT_THROW((void)xva::compute_xva(bad, cps, own), std::invalid_argument);
    EXPECT_THROW((void)xva::compute_xva(ex, std::span<const HazardCurve>(cps).first(1), own), std::invalid_argument);
}

TEST(XvaFormulas, ChangeBetweenIdenticalRunsIsZeroAndScaled) {
    const auto s = random_sample(500, 3);
    const auto ex = s.make({sim::RngKind::Pseudo, true, 1});
    const HazardCurve c = HazardCurve::flat(0.02), b = HazardCurve::flat(0.01);
    const std::vector<DiscountedExposure> v{ex};
    const std::vector<HazardCurve> cv{c};
    const auto base = xva::compute_xva(v, cv, b);
    const auto same = xva::xva_change(base, base);
    for (const auto m : {Measure::Cva, Measure::Bcva, Measure::Total}) {
        EXPECT_EQ(same.sets[0].get(m).value, 0.0);
        EXPECT_EQ(same.sets[0].get(m).se, 0.0);
    }
    const std::vector<HazardCurve> cv2{HazardCurve::flat(0.03)};
    const auto bumped = xva::compute_xva(v, cv2, b);
    const auto d1 = xva::xva_change(base, bumped, 1.0), d2 = xva::xva_change(base, bumped, 1e4);
    EXPECT_NEAR(d1.sets[0].get(Measure::Cva).value, bumped.sets[0].cva().value - base.sets[0].cva().value, 1e-12);
    EXPECT_NEAR(d2.sets[0].get(Measure::Cva).value, 1e4 * d1.sets[0].get(Measure::Cva).value, 1e-8);
    EXPECT_NEAR(d2.total.get(Measure::Cva).se, 1e4 * d1.total.get(Measure::Cva).se, 1e-8 * d2.total.get(Measure::Cva).se);
    // mean-only runs cannot be differenced
    XvaOptions mo;
    mo.standard_errors = false;
    EXPECT_THROW((void)xva::xva_change(xva::compute_xva(v, cv, b, mo), base), std::invalid_argument);
}

// ---- acceptance test 6: CS01 ------------------------------------------------------------------------------------

TEST(XvaFormulas, Cs01AgainstSmallerBumpAnalyticDerivativeAndParallelSum) {
    const auto disc = test::sample_curve();
    const double T = 10.0;
    xva::CreditName cp, own;
    for (const double t : {0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0}) {
        cp.quotes.push_back({t, 100.0});
        own.quotes.push_back({t, 60.0});
    }
    const std::vector<xva::CreditName> cps{cp};
    xva::Cs01Options small;
    small.bump_bp = 0.1;

    // (a) Ladder on a humped exposure (positive and negative parts both time varying).
    const auto hump = synth(monthly(T), [](double t) { return 3.0 * t * std::exp(-t / 3.0); },
                            [](double t) { return 2.0 * t * std::exp(-t / 4.0); });
    const std::vector<DiscountedExposure> exs{hump};
    const auto r1 = xva::cs01(disc, exs, cps, own)[0];
    const auto r01 = xva::cs01(disc, exs, cps, own, {}, small)[0];
    ASSERT_EQ(r1.cva.size(), 7u);
    ASSERT_EQ(r1.bdva.size(), 7u);
    EXPECT_EQ(r1.cpty_tenors[3], 3.0);
    EXPECT_GT(r1.parallel_cva, 0.0);
    EXPECT_GT(r1.parallel_bcva, 0.0);
    EXPECT_GT(r1.parallel_bdva, 0.0);
    // A single tenor's CS01 need not be positive (re-bootstrapping a middle quote lowers the later forward
    // hazards that keep the longer quotes fixed), so the bump-size comparison is made against the parallel CS01.
    // The change per bp is the secant of a smooth function: the 1 bp and 0.1 bp bumps differ by the curvature
    // times 0.9 bp, relative ~ 0.9e-4 T / (1 - R) ~ 1.5e-3 of the parallel CS01; 5e-3 allows for it.
    for (std::size_t j = 0; j < 7; ++j) {
        EXPECT_NEAR(r1.cva[j], r01.cva[j], 5e-3 * r1.parallel_cva) << j;
        EXPECT_NEAR(r1.bcva[j], r01.bcva[j], 5e-3 * r1.parallel_bcva) << j;
        EXPECT_NEAR(r1.bdva[j], r01.bdva[j], 5e-3 * r1.parallel_bdva) << j;
    }
    EXPECT_NEAR(r1.parallel_cva, r01.parallel_cva, 5e-3 * r1.parallel_cva);
    EXPECT_NEAR(r1.parallel_bcva, r01.parallel_bcva, 5e-3 * r1.parallel_bcva);
    EXPECT_NEAR(r1.parallel_bdva, r01.parallel_bdva, 5e-3 * r1.parallel_bdva);
    // The sum of the tenor CS01s equals the parallel CS01 up to the cross terms of the non-linear map from spreads
    // to survival: relative ~ 1e-4 T / (1 - R); 1% allows for it.
    double s_cva = 0, s_bcva = 0, s_bdva = 0;
    for (std::size_t j = 0; j < 7; ++j) {
        s_cva += r1.cva[j];
        s_bcva += r1.bcva[j];
        s_bdva += r1.bdva[j];
    }
    EXPECT_NEAR(s_cva, r1.parallel_cva, 0.01 * r1.parallel_cva);
    EXPECT_NEAR(s_bcva, r1.parallel_bcva, 0.01 * r1.parallel_bcva);
    EXPECT_NEAR(s_bdva, r1.parallel_bdva, 0.01 * r1.parallel_bdva);

    // (b) Independent analytic reference, flat curves and a constant exposure (dEE = e, -dENE = n):
    //   CVA  = (1 - R) e (1 - exp(-lc T)),  lc = s_c / (1 - R)  (credit triangle)  ->  dCVA/ds_c = e T exp(-lc T);
    //   BCVA = (1 - R) e lc (1 - exp(-k T)) / k, k = lc + lb  ->  dBCVA/ds_c = e g(lc, lb), g the derivative of
    //          lc (1 - exp(-kT)) / k in lc:  (1 - exp(-kT)) lb / k^2 + lc T exp(-kT) / k;  BDVA symmetric.
    // Parallel CS01 per bp is that times 1e-4. The triangle holds to ~1% in lambda and the derivative inherits it;
    // the midpoint-rule discretisation adds ~1e-5; 3% allows for it.
    const double e = 1.0, n = 0.5;
    const auto cst = synth(monthly(T), [&](double) { return e; }, [&](double) { return n; });
    const std::vector<DiscountedExposure> ecs{cst};
    const auto rc = xva::cs01(disc, ecs, cps, own)[0];
    const double lc = 100e-4 / 0.6, lb = 60e-4 / 0.6, k = lc + lb, ek = std::exp(-k * T);
    const auto g = [&](double a, double b) { return (1.0 - ek) * b / (k * k) + a * T * ek / k; };
    EXPECT_NEAR(rc.parallel_cva, 1e-4 * e * T * std::exp(-lc * T), 0.03 * rc.parallel_cva);
    EXPECT_NEAR(rc.parallel_bcva, 1e-4 * e * g(lc, lb), 0.03 * rc.parallel_bcva);
    EXPECT_NEAR(rc.parallel_bdva, 1e-4 * n * g(lb, lc), 0.03 * rc.parallel_bdva);
    // with a constant exposure only the total hazard to the last date matters: the 10y quote carries the CS01
    EXPECT_GT(rc.cva[6], 0.9 * rc.parallel_cva);
}

TEST(XvaFormulas, Cs01Validation) {
    const auto disc = test::sample_curve();
    const auto ex = synth(monthly(2.0), [](double) { return 1.0; }, [](double) { return 1.0; });
    xva::CreditName n;
    n.quotes = {{1.0, 100.0}, {2.0, 120.0}};
    const std::vector<DiscountedExposure> exs{ex};
    EXPECT_THROW((void)xva::cs01(disc, exs, std::vector<xva::CreditName>{}, n), std::invalid_argument);
    xva::Cs01Options z;
    z.bump_bp = 0.0;
    EXPECT_THROW((void)xva::cs01(disc, exs, std::vector<xva::CreditName>{n}, n, {}, z), std::invalid_argument);
    xva::CreditName bad = n;
    bad.quotes = {{1.0, -5.0}};
    EXPECT_THROW((void)xva::cs01(disc, exs, std::vector<xva::CreditName>{bad}, n), std::invalid_argument);
}

// ---- validation -------------------------------------------------------------------------------------------------

TEST(XvaFormulas, ValidatesInputs) {
    const HazardCurve c = HazardCurve::flat(0.02), b = HazardCurve::flat(0.01);
    const auto good = synth(monthly(1.0), [](double) { return 1.0; }, [](double) { return 1.0; });
    // first date not 0
    auto late = good;
    for (auto& t : late.dates) t += 0.1;
    EXPECT_THROW((void)xva::compute_xva(late, c, b), std::invalid_argument);
    // fewer than two dates
    const auto one = synth({0.0}, [](double) { return 1.0; }, [](double) { return 1.0; });
    EXPECT_THROW((void)xva::compute_xva(one, c, b), std::invalid_argument);
    // inconsistent sizes
    auto broken = good;
    broken.dee.pop_back();
    EXPECT_THROW((void)xva::compute_xva(broken, c, b), std::invalid_argument);
    // funding curves
    XvaOptions o;
    o.borrow = {{1.0}, {-0.01}};
    EXPECT_THROW((void)xva::compute_xva(good, c, b, o), std::invalid_argument);
    o.borrow = {{2.0, 1.0}, {0.01, 0.01}};
    EXPECT_THROW((void)xva::compute_xva(good, c, b, o), std::invalid_argument);
    o.borrow = {{1.0}, {0.01, 0.02}};
    EXPECT_THROW((void)xva::compute_xva(good, c, b, o), std::invalid_argument);
    o.borrow = xva::FundingCurve::flat(0.01);
    o.lend = xva::FundingCurve{{1.0}, {std::nan("")}};
    EXPECT_THROW((void)xva::compute_xva(good, c, b, o), std::invalid_argument);
    // generic builder: sizes, dates, sampling layout, non-finite values
    std::vector<std::vector<double>> v{{1.0, 2.0, 3.0}, {1.0, 2.0, 3.0}}, d{{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}};
    const std::vector<std::span<const double>> vs(v.begin(), v.end()), ds(d.begin(), d.end());
    const std::vector<double> dates{0.0, 1.0};
    EXPECT_NO_THROW((void)xva::make_discounted_exposure("x", dates, vs, ds, {}));
    EXPECT_THROW((void)xva::make_discounted_exposure("x", std::vector<double>{0.0, 0.0}, vs, ds, {}), std::invalid_argument);
    EXPECT_THROW((void)xva::make_discounted_exposure("x", dates, vs, ds, {sim::RngKind::Pseudo, true, 1}), std::invalid_argument); // odd n
    EXPECT_THROW((void)xva::make_discounted_exposure("x", dates, vs, ds, {sim::RngKind::Sobol, false, 2}), std::invalid_argument); // 3 % 2
    EXPECT_THROW((void)xva::make_discounted_exposure("x", dates, vs, ds, {}, -1), std::invalid_argument);
    EXPECT_THROW((void)xva::make_discounted_exposure("x", dates, std::span<const std::span<const double>>(vs).first(1), ds, {}),
                 std::invalid_argument);
    v[1][1] = std::numeric_limits<double>::infinity();
    const std::vector<std::span<const double>> vs2(v.begin(), v.end());
    EXPECT_THROW((void)xva::make_discounted_exposure("x", dates, vs2, ds, {}), std::invalid_argument);
    // shifted curve
    EXPECT_THROW((void)xva::shifted_curve(curve::DiscountCurve{}, 1e-4), std::invalid_argument);
    EXPECT_THROW((void)xva::shifted_curve(test::sample_curve(), -10.0), std::invalid_argument); // DF > 1
    const auto c0 = test::sample_curve();
    const auto c1 = xva::shifted_curve(c0, 1e-4);
    for (const double t : {0.3, 1.0, 4.4, 12.0}) EXPECT_NEAR(c1.df(t), c0.df(t) * std::exp(-1e-4 * t), 1e-14);
}
