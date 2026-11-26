// Phase 5 XVA tests on simulated G2++ exposures: acceptance tests 2 (semi-analytic CVA of a swap), 5 (perfect
// collateral), 7 (CRN rates delta), consistency with the Phase 3 profiles and the bit-identical thread check.
#include "ccr/collateral/collateral.hpp"
#include "ccr/credit/hazard_curve.hpp"
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/exposure/profiles.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/trade/interest_rate_swap.hpp"
#include "ccr/xva/xva.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstring>
#include <memory>
#include <optional>
#include <string>
#include <vector>

using namespace ccr;
using exposure::Portfolio;
using model::G2pp;
using trade::InterestRateSwap;
using trade::SwapSpec;

namespace {

SwapSpec swap_spec(const std::string& id, const std::string& ns, double N, bool payer, double K, double start,
                   double mat, int ffreq = 1, int lfreq = 4) {
    SwapSpec s;
    s.trade_id = id;
    s.netting_set_id = ns;
    s.notional = N;
    s.payer_fixed = payer;
    s.fixed_rate = K;
    s.start = start;
    s.maturity = mat;
    s.fixed_freq = ffreq;
    s.float_freq = lfreq;
    return s;
}

double par_rate(const curve::DiscountCurve& c, double mat) {
    double ann = 0.0;
    for (int i = 1; i <= static_cast<int>(std::lround(mat)); ++i) ann += c.df(static_cast<double>(i));
    return (1.0 - c.df(mat)) / ann;
}

bool same_bits(const std::vector<double>& a, const std::vector<double>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

struct Credit {
    credit::HazardCurve cpty, own;
    xva::CreditName cpty_name, own_name;
};
Credit sample_credit(const curve::DiscountCurve& disc) {
    const auto all = credit::load_cds_spreads_csv(CCR_MARKET_DIR "/sample_cds_spreads.csv");
    Credit c;
    c.cpty_name = {all.at("counterparty"), 0.4};
    c.own_name = {all.at("own"), 0.4};
    c.cpty = credit::bootstrap_hazard_curve(disc, c.cpty_name.quotes, 0.4);
    c.own = credit::bootstrap_hazard_curve(disc, c.own_name.quotes, 0.4);
    return c;
}

} // namespace

// ---- acceptance test 2: semi-analytic CVA of a single swap -------------------------------------------------------

TEST(XvaExposure, SwapCvaMatchesTheSorensenBollierSemiAnalyticCva) {
    const auto disc = test::sample_curve();
    const G2pp m(disc, test::typical_params());
    const auto cr = sample_credit(disc);
    const double N = 1e6, T = 5.0, K = par_rate(disc, T) + 0.002;
    Portfolio pf;
    pf.add_netting_set({"PAY", "cp"});
    pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("p", "PAY", N, true, K, 0.0, T, 1, 4)));
    const std::vector<double> dates{0, 1, 2, 3, 4, 5};
    const auto grid = exposure::portfolio_grid(pf, dates);
    sim::SimConfig cfg;
    cfg.n_paths = 20000;
    cfg.seed = 11;
    cfg.antithetic = true;
    const auto ex = xva::simulate_exposures(pf, m, grid, cfg)[0];
    ASSERT_EQ(ex.dates, dates);

    // Closed-form discounted exposures at the annual dates (Sorensen-Bollier): with t on both schedules the
    // remaining payer swap is a fresh swap, so dEE(t) = payer swaption(t, T - t) and -dENE(t) = receiver swaption.
    // t = 0: V(0) = N [(1 - P(T)) - K sum P(i)] < 0 (K above par), so dEE(0) = 0; at maturity both vanish.
    std::vector<double> ee(6, 0.0), ne(6, 0.0);
    double ann = 0.0;
    for (int i = 1; i <= 5; ++i) ann += disc.df(i);
    ne[0] = -N * ((1.0 - disc.df(T)) - K * ann);
    ASSERT_GT(ne[0], 0.0);
    for (int t = 1; t <= 4; ++t) {
        ee[t] = m.swaption(model::SwaptionSpec::regular(t, T - t, K, true, 1, N));
        ne[t] = m.swaption(model::SwaptionSpec::regular(t, T - t, K, false, 1, N));
    }
    // CVA etc. from the spec formulas, midpoint rule, written out independently of the library weights.
    const double sf = 0.01;
    double cva = 0, dva = 0, bcva = 0, bdva = 0, fca = 0, fba = 0;
    for (int i = 1; i <= 5; ++i) {
        const double t0 = i - 1, t1 = i, tm = 0.5 * (t0 + t1);
        const double e = 0.5 * (ee[i - 1] + ee[i]), n = 0.5 * (ne[i - 1] + ne[i]);
        const double dc = cr.cpty.survival(t0) - cr.cpty.survival(t1), db = cr.own.survival(t0) - cr.own.survival(t1);
        cva += 0.6 * e * dc;
        dva += 0.6 * n * db;
        bcva += 0.6 * e * dc * cr.own.survival(tm);
        bdva += 0.6 * n * db * cr.cpty.survival(tm);
        fca += sf * e * (t1 - t0) * cr.cpty.survival(tm) * cr.own.survival(tm);
        fba += sf * n * (t1 - t0) * cr.cpty.survival(tm) * cr.own.survival(tm);
    }
    xva::XvaOptions o;
    o.borrow = xva::FundingCurve::flat(sf);
    const auto r = xva::compute_xva(ex, cr.cpty, cr.own, o);
    ASSERT_TRUE(r.se_available);
    const double ref[6] = {cva, dva, bcva, bdva, fca, fba};
    const char* name[6] = {"CVA", "DVA", "BCVA", "BDVA", "FCA", "FBA"};
    for (int k = 0; k < 6; ++k) {
        // 4 standard errors of the Monte Carlo estimate (the closed-form dEE is exact to 1e-11 per unit notional);
        // the test has power only if the s.e. is small against the value.
        EXPECT_NEAR(r.est[k].value, ref[k], 4.0 * r.est[k].se) << name[k];
        EXPECT_LT(r.est[k].se, 0.03 * ref[k]) << name[k];
    }
    std::printf("[ xva2] CVA sim %.6f +- %.6f  semi-analytic %.6f  (%.2f s.e.)\n", r.cva().value, r.cva().se, cva,
                (r.cva().value - cva) / r.cva().se);
    ::testing::Test::RecordProperty("cva_sim", std::to_string(r.cva().value));
    ::testing::Test::RecordProperty("cva_semi_analytic", std::to_string(cva));
    ::testing::Test::RecordProperty("cva_se", std::to_string(r.cva().se));
}

// ---- consistency with the Phase 3 profiles ------------------------------------------------------------------------

TEST(XvaExposure, DiscountedExposureMatchesComputeProfilesIncludingStandardErrors) {
    const auto disc = test::sample_curve();
    const G2pp m(disc, test::typical_params());
    collateral::Csa csa;
    Portfolio pf;
    pf.add_netting_set({"U", "cp"});
    pf.add_netting_set({"C", "cp", csa});
    for (const char* ns : {"U", "C"}) {
        pf.add_trade(std::make_shared<InterestRateSwap>(
            swap_spec(std::string(ns) + "1", ns, 100e6, true, par_rate(disc, 4.0) + 0.002, 0.0, 4.0)));
    }
    const auto reporting = collateral::collateral_report_dates(pf, sim::default_exposure_dates(pf.last_date()));
    const auto grid = exposure::portfolio_grid(pf, collateral::collateral_cube_dates(pf, reporting));
    sim::SimConfig cfg;
    cfg.n_paths = 2000;
    cfg.seed = 5;
    cfg.antithetic = true;
    const auto sc = sim::G2ppSimulator(m, grid.times).simulate(cfg);
    const auto cube = exposure::compute_mtm_cube(pf, m, sc, grid);

    const auto prof_u = exposure::compute_profiles(cube, sc, 0);
    const auto ex_u = xva::discounted_exposure("U", cube, sc, 0);
    ASSERT_EQ(ex_u.dates, prof_u.dates);
    const auto cs = collateral::apply_csa(pf, cube, 1, reporting);
    const auto prof_c = exposure::compute_profiles(cs, cube, sc);
    const auto ex_c = xva::discounted_exposure("C", cs, cube, sc);
    const auto all = xva::discounted_exposures(pf, cube, sc, reporting);
    ASSERT_EQ(all.size(), 2u);
    EXPECT_EQ(all[1].dee, ex_c.dee);
    EXPECT_EQ(all[0].netting_set_id, "U");

    const auto check = [&](const xva::DiscountedExposure& e, const exposure::ExposureProfiles& p) {
        ASSERT_EQ(e.dates, p.dates);
        EXPECT_EQ(e.n_units, 1000u);
        for (std::size_t d = 0; d < e.dates.size(); ++d) {
            // Same sums in a different association (mean of unit means): rounding only, 1e-11 relative to the
            // largest profile value.
            EXPECT_NEAR(e.dee[d], p.dee[d], 1e-11 * (1.0 + p.dee[d]));
            EXPECT_NEAR(e.dene[d], p.dene[d], 1e-11 * (1.0 - p.dene[d]));
            const double u = static_cast<double>(e.n_units);
            double q = 0.0;
            for (std::size_t k = 0; k < e.n_units; ++k) q += (e.dee_units[d * e.n_units + k] - e.dee[d]) * (e.dee_units[d * e.n_units + k] - e.dee[d]);
            const double se = std::sqrt(q / (u * (u - 1.0)));
            EXPECT_NEAR(se, p.dee_se[d], 1e-9 * (1e-3 + p.dee_se[d])) << "date " << d;
        }
    };
    check(ex_u, prof_u);
    check(ex_c, prof_c);
}

// ---- acceptance test 5: perfect collateral ------------------------------------------------------------------------

TEST(XvaExposure, PerfectlyCollateralisedSetHasZeroCvaAndMpoRLeavesAResidual) {
    const auto disc = test::sample_curve();
    const G2pp m(disc, test::typical_params());
    const auto cr = sample_credit(disc);
    collateral::Csa vm, vm1; // zero threshold, MTA 0, no rounding; MPoR 10 business days / 1 business day
    vm1.mpor_years = collateral::kBusinessDay;
    Portfolio pf;
    pf.add_netting_set({"UNCOL", "cp"});
    pf.add_netting_set({"VM", "cp", vm});
    pf.add_netting_set({"VM1", "cp", vm1});
    for (const char* ns : {"UNCOL", "VM", "VM1"}) {
        pf.add_trade(std::make_shared<InterestRateSwap>(
            swap_spec(std::string(ns) + "_1", ns, 100e6, true, par_rate(disc, 5.0) + 0.003, 0.0, 5.0)));
        pf.add_trade(std::make_shared<InterestRateSwap>(
            swap_spec(std::string(ns) + "_2", ns, 60e6, false, par_rate(disc, 3.0) - 0.002, 0.0, 3.0)));
    }
    const auto reporting = collateral::collateral_report_dates(pf, sim::default_exposure_dates(pf.last_date()));
    const auto grid = exposure::portfolio_grid(pf, collateral::collateral_cube_dates(pf, reporting));
    sim::SimConfig cfg;
    cfg.n_paths = 4000;
    cfg.seed = 17;
    cfg.antithetic = true;
    const auto sc = sim::G2ppSimulator(m, grid.times).simulate(cfg);
    const auto cube = exposure::compute_mtm_cube(pf, m, sc, grid);

    collateral::CollateralOptions inst;
    inst.model = collateral::CollateralModel::Instantaneous;
    const auto ex_inst = xva::discounted_exposures(pf, cube, sc, reporting, inst);
    const auto ex_cls = xva::discounted_exposures(pf, cube, sc, reporting);
    const std::vector<credit::HazardCurve> cp{cr.cpty, cr.cpty, cr.cpty};
    xva::XvaOptions o;
    o.borrow = xva::FundingCurve::flat(0.01);
    const auto r_inst = xva::compute_xva(ex_inst, cp, cr.own, o);
    const auto r_cls = xva::compute_xva(ex_cls, cp, cr.own, o);
    const double unc = r_cls.sets[0].cva().value;
    ASSERT_GT(unc, 0.0);
    // Phase 4 test 2 setup: zero threshold / MTA, no lag: X = V - C = 0 on every path, so every XVA is exactly 0.
    for (const auto m2 : {xva::Measure::Cva, xva::Measure::Dva, xva::Measure::Bcva, xva::Measure::Bdva, xva::Measure::Fca,
                          xva::Measure::Fba, xva::Measure::Total}) {
        EXPECT_EQ(r_inst.sets[1].get(m2).value, 0.0);
        EXPECT_EQ(r_inst.sets[1].get(m2).se, 0.0);
    }
    // the uncollateralised set in the same run is untouched by the instantaneous model
    EXPECT_EQ(r_inst.sets[0].cva().value, unc);
    // The 10 and 1 business day MPoR residuals are positive, ordered, and below the uncollateralised CVA. How far
    // below depends on the annual coupons (a net coupon sits unmargined for the MPoR after each payment, the
    // Phase 4 "spike"), so only the ordering is asserted: instantaneous (0) < 1 day < 10 days < uncollateralised.
    const double resid10 = r_cls.sets[1].cva().value, resid1 = r_cls.sets[2].cva().value;
    EXPECT_GT(resid1, 0.0);
    EXPECT_LT(resid1, resid10);
    EXPECT_LT(resid10, unc);
    EXPECT_EQ(r_inst.sets[2].cva().value, 0.0);
    std::printf("[ xva5] CVA uncollateralised %.0f, VM 10d %.0f (%.1f%%), VM 1d %.0f (%.1f%%), VM instantaneous %.3g\n", unc,
                resid10, 100.0 * resid10 / unc, resid1, 100.0 * resid1 / unc, r_inst.sets[1].cva().value);
}

// ---- acceptance test 7: CRN rates delta ------------------------------------------------------------------------------

TEST(XvaExposure, CommonRandomNumbersMakeTheRatesDeltaStable) {
    const auto disc = test::sample_curve();
    const auto params = test::typical_params();
    const G2pp base_model(disc, params), bumped_model(xva::shifted_curve(disc, 1e-4), params);
    const auto cr = sample_credit(disc);
    Portfolio pf;
    pf.add_netting_set({"S", "cp"});
    pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("s1", "S", 100e6, true, par_rate(disc, 5.0), 0.0, 5.0)));
    const auto dates = sim::default_exposure_dates(pf.last_date());
    const auto grid = exposure::portfolio_grid(pf, dates);
    sim::SimConfig cfg;
    cfg.n_paths = 4000;
    cfg.seed = 31;
    cfg.antithetic = true;
    const auto run = [&](const G2pp& model, std::uint64_t seed) {
        sim::SimConfig c = cfg;
        c.seed = seed;
        const auto ex = xva::simulate_exposures(pf, model, grid, c);
        return xva::compute_xva(ex, std::vector<credit::HazardCurve>{cr.cpty}, cr.own);
    };
    const auto base = run(base_model, 31);
    const auto crn = run(bumped_model, 31);   // same seed: common random numbers
    const auto other = run(bumped_model, 32); // different seed: independent noise
    const auto d_crn = xva::xva_change(base, crn, 1.0);
    const double delta = d_crn.sets[0].get(xva::Measure::Cva).value, se_crn = d_crn.sets[0].get(xva::Measure::Cva).se;
    // Without CRN the two estimates are independent: s.e. of the difference = sqrt(se_a^2 + se_b^2).
    const double se_ind = std::hypot(base.sets[0].cva().se, other.sets[0].cva().se);
    std::printf("[ xva7] CVA %.1f +- %.1f; delta per +1bp with CRN %.3f +- %.3f, without CRN +- %.3f (ratio %.4f)\n",
                base.sets[0].cva().value, base.sets[0].cva().se, delta, se_crn, se_ind, se_crn / se_ind);
    ::testing::Test::RecordProperty("delta_crn", std::to_string(delta));
    ::testing::Test::RecordProperty("se_crn", std::to_string(se_crn));
    ::testing::Test::RecordProperty("se_indep", std::to_string(se_ind));
    // The common-random-numbers s.e. is a small fraction of the independent one. The exposure changes smoothly with
    // the curve shift, so per-path differences are tiny against the per-path values: observed ratio ~0.01, 0.1 asserted.
    EXPECT_LT(se_crn, 0.1 * se_ind);
    // The delta is a statistically significant, positive number (an ATM payer swap gains exposure when rates rise),
    // while without CRN it is not resolved at all.
    EXPECT_GT(delta, 4.0 * se_crn);
    // The noisy independent difference brackets the CRN one: |diff - delta| <= 4 independent s.e.
    EXPECT_NEAR(other.sets[0].cva().value - base.sets[0].cva().value, delta, 4.0 * se_ind);
    // Linearity: a 2 bp shift with CRN gives twice the 1 bp change within 4 standard errors of the per-path
    // differences plus a small convexity allowance (1% of the delta).
    const G2pp bumped2(xva::shifted_curve(disc, 2e-4), params);
    const auto crn2 = run(bumped2, 31);
    const auto d2 = xva::xva_change(base, crn2, 0.5);
    EXPECT_NEAR(d2.sets[0].get(xva::Measure::Cva).value, delta, 4.0 * (se_crn + d2.sets[0].get(xva::Measure::Cva).se) + 0.01 * std::abs(delta));
}

// ---- bit-identical for any thread count -----------------------------------------------------------------------------------

TEST(XvaExposure, ResultsDoNotDependOnThreadCount) {
    const auto disc = test::sample_curve();
    const G2pp m(disc, test::typical_params());
    const auto cr = sample_credit(disc);
    collateral::Csa csa;
    csa.threshold_cpty = csa.threshold_own = 2e6;
    Portfolio pf;
    pf.add_netting_set({"A", "cp"});
    pf.add_netting_set({"B", "cp", csa});
    for (const char* ns : {"A", "B"})
        pf.add_trade(std::make_shared<InterestRateSwap>(
            swap_spec(std::string(ns) + "1", ns, 100e6, true, par_rate(disc, 3.0) + 0.002, 0.0, 3.0)));
    const auto reporting = collateral::collateral_report_dates(pf, sim::default_exposure_dates(pf.last_date()));
    const auto grid = exposure::portfolio_grid(pf, collateral::collateral_cube_dates(pf, reporting));
    xva::PortfolioXva res[2];
    std::vector<xva::DiscountedExposure> ex[2];
    int i = 0;
    for (const int threads : {1, 4}) {
        sim::SimConfig cfg;
        cfg.n_paths = 2000;
        cfg.seed = 9;
        cfg.antithetic = true;
        cfg.n_threads = threads;
        ex[i] = xva::simulate_exposures(pf, m, grid, cfg, reporting);
        xva::XvaOptions o;
        o.borrow = xva::FundingCurve::flat(0.01);
        res[i] = xva::compute_xva(ex[i], std::vector<credit::HazardCurve>{cr.cpty, cr.cpty}, cr.own, o);
        ++i;
    }
    for (std::size_t s = 0; s < 2; ++s) {
        EXPECT_TRUE(same_bits(ex[0][s].dee, ex[1][s].dee));
        EXPECT_TRUE(same_bits(ex[0][s].dene_units, ex[1][s].dene_units));
    }
    for (std::size_t k = 0; k < xva::kNumMeasures; ++k) {
        for (std::size_t s = 0; s < 2; ++s) {
            EXPECT_EQ(res[0].sets[s].est[k].value, res[1].sets[s].est[k].value) << k;
            EXPECT_EQ(res[0].sets[s].est[k].se, res[1].sets[s].est[k].se) << k;
            EXPECT_TRUE(same_bits(res[0].sets[s].units[k], res[1].sets[s].units[k]));
        }
        EXPECT_EQ(res[0].total.est[k].value, res[1].total.est[k].value) << k;
        EXPECT_EQ(res[0].total.est[k].se, res[1].total.est[k].se) << k;
    }
    EXPECT_GT(res[0].total.cva().value, 0.0);
}

TEST(XvaExposure, SimulateExposuresRejectsMismatchedReportingDates) {
    const auto disc = test::sample_curve();
    const G2pp m(disc, test::typical_params());
    Portfolio pf;
    pf.add_netting_set({"A", "cp"});
    pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("a1", "A", 1e6, true, 0.03, 0.0, 2.0)));
    const auto grid = exposure::portfolio_grid(pf);
    sim::SimConfig cfg;
    cfg.n_paths = 100;
    const std::vector<double> not_on_grid{0.0, 0.123456};
    EXPECT_THROW((void)xva::simulate_exposures(pf, m, grid, cfg, not_on_grid), std::invalid_argument);
    // empty reporting dates: the cube dates
    const auto ex = xva::simulate_exposures(pf, m, grid, cfg);
    EXPECT_EQ(ex[0].dates.size(), grid.n_exposure());
}
