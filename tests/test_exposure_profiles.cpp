#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/exposure/profiles.hpp"
#include "ccr/exposure/report.hpp"
#include "ccr/math/normal.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/trade/european_swaption.hpp"
#include "ccr/trade/interest_rate_swap.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ccr;
using exposure::ExposureProfiles;
using exposure::MtmCube;
using exposure::Portfolio;
using exposure::ProfileOptions;
using exposure::SamplingInfo;
using model::G2pp;
using trade::InterestRateSwap;
using trade::SwapSpec;

namespace {

constexpr double kPi = 3.14159265358979323846;

double phi(double x) { return std::exp(-0.5 * x * x) / std::sqrt(2.0 * kPi); }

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

struct Sim {
    sim::SimGrid grid;
    sim::ScenarioSet sc;
    MtmCube cube;
};

Sim simulate_pf(const Portfolio& pf, const G2pp& m, const std::vector<double>& expo, const sim::SimConfig& cfg,
                int cube_threads = 0) {
    Sim r;
    r.grid = exposure::portfolio_grid(pf, expo);
    r.sc = sim::G2ppSimulator(m, r.grid.times).simulate(cfg);
    exposure::CubeOptions o;
    o.n_threads = cube_threads;
    r.cube = exposure::compute_mtm_cube(pf, m, r.sc, r.grid, {}, o);
    return r;
}

// Annual-fixed par rate of a swap starting at 0 from the curve alone.
double par_rate(const curve::DiscountCurve& c, double mat) {
    double ann = 0.0;
    for (int i = 1; i <= static_cast<int>(std::lround(mat)); ++i) ann += c.df(static_cast<double>(i));
    return (1.0 - c.df(mat)) / ann;
}

bool same_bits(const std::vector<double>& a, const std::vector<double>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

bool same_profiles(const ExposureProfiles& a, const ExposureProfiles& b) {
    bool ok = same_bits(a.ee, b.ee) && same_bits(a.ene, b.ene) && same_bits(a.dee, b.dee) && same_bits(a.dene, b.dene) &&
              same_bits(a.mtm, b.mtm) && same_bits(a.ee_se, b.ee_se) && same_bits(a.ene_se, b.ene_se) &&
              same_bits(a.dee_se, b.dee_se) && same_bits(a.dene_se, b.dene_se) && same_bits(a.mtm_se, b.mtm_se) &&
              a.pfe.size() == b.pfe.size();
    for (std::size_t j = 0; ok && j < a.pfe.size(); ++j)
        ok = same_bits(a.pfe[j], b.pfe[j]) && same_bits(a.pfe_lo[j], b.pfe_lo[j]) && same_bits(a.pfe_hi[j], b.pfe_hi[j]);
    return ok;
}

std::uint64_t fnv_doubles(const std::vector<double>& v, std::uint64_t h) {
    for (const double d : v) {
        std::uint64_t u;
        std::memcpy(&u, &d, sizeof u);
        for (int i = 0; i < 8; ++i) {
            h ^= (u >> (8 * i)) & 0xffu;
            h *= 1099511628211ull;
        }
    }
    return h;
}

// Rows of a synthetic sample as spans.
struct Rows {
    std::vector<std::vector<double>> v, d;
    std::vector<std::span<const double>> vs, ds;
    void finish() {
        vs.assign(v.begin(), v.end());
        ds.assign(d.begin(), d.end());
    }
};

} // namespace

// ---- spec acceptance test 1: Sorensen-Bollier identity ------------------------------------------

namespace {

// The remaining payer / receiver swap at t, with t on both the fixed and the floating schedule, is a
// fresh swap starting at t with the floating leg at par, so  E[D(0,t) (V_payer(t))^+]  is the time-0 price
// of the payer swaption with expiry t into the remaining fixed schedule (and likewise for the receiver).
void check_sorensen_bollier(const G2pp& m, const exposure::ExposureProfiles& pay, const exposure::ExposureProfiles& rec,
                            double N, double K, double maturity, const std::vector<double>& check_times,
                            double max_rel_se) {
    for (const double t : check_times) {
        std::size_t d = pay.dates.size();
        for (std::size_t i = 0; i < pay.dates.size(); ++i)
            if (std::abs(pay.dates[i] - t) < 1e-9) d = i;
        ASSERT_LT(d, pay.dates.size());
        const auto payer_swn = m.swaption(model::SwaptionSpec::regular(t, maturity - t, K, true, 1, N));
        const auto recv_swn = m.swaption(model::SwaptionSpec::regular(t, maturity - t, K, false, 1, N));
        ASSERT_TRUE(pay.se_available);
        // 4 standard errors of the Monte Carlo estimate (the closed form is exact to 1e-11 per unit notional).
        EXPECT_NEAR(pay.dee[d], payer_swn, 4.0 * pay.dee_se[d]) << "payer swap dEE vs payer swaption, t = " << t;
        EXPECT_NEAR(-pay.dene[d], recv_swn, 4.0 * pay.dene_se[d]) << "payer swap -dENE vs receiver swaption, t = " << t;
        EXPECT_NEAR(rec.dee[d], recv_swn, 4.0 * rec.dee_se[d]) << "receiver swap dEE vs receiver swaption, t = " << t;
        EXPECT_NEAR(-rec.dene[d], payer_swn, 4.0 * rec.dene_se[d]) << "receiver swap -dENE vs payer swaption, t = " << t;
        // The test has power only if the swaption values are large against the s.e.
        EXPECT_GT(payer_swn, 0.0);
        EXPECT_LT(pay.dee_se[d], max_rel_se * payer_swn) << "t = " << t;
        EXPECT_LT(rec.dee_se[d], max_rel_se * recv_swn) << "t = " << t;
    }
}

} // namespace

TEST(Profiles, SorensenBollierSwapEEEqualsSwaption) {
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const double N = 1e6, T = 5.0, K = par_rate(curve, T) + 0.002;
    Portfolio pf;
    pf.add_netting_set({"PAY", "cp"});
    pf.add_netting_set({"REC", "cp"});
    // Quarterly floating leg on the payer, annual on the receiver: both align with the annual fixed dates.
    pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("p", "PAY", N, true, K, 0.0, T, 1, 4)));
    pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("r", "REC", N, false, K, 0.0, T, 1, 1)));
    sim::SimConfig cfg;
    cfg.n_paths = 20000;
    cfg.seed = 11;
    cfg.antithetic = true;
    const auto run = simulate_pf(pf, m, {0, 1, 2, 3, 4, 5}, cfg);
    const auto pay = exposure::compute_profiles(run.cube, run.sc, 0);
    const auto rec = exposure::compute_profiles(run.cube, run.sc, 1);
    EXPECT_TRUE(pay.sampling.antithetic);
    check_sorensen_bollier(m, pay, rec, N, K, T, {1.0, 2.0, 3.0, 4.0}, 0.05);
    // Worth 0 at maturity (ex-coupon).
    EXPECT_EQ(pay.ee.back(), 0.0);
    EXPECT_EQ(pay.ene.back(), 0.0);
}

TEST(Profiles, SorensenBollierWithRandomisedQmcStandardError) {
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const double N = 1e6, T = 4.0, K = par_rate(curve, T) - 0.003;
    Portfolio pf;
    pf.add_netting_set({"PAY", "cp"});
    pf.add_netting_set({"REC", "cp"});
    pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("p", "PAY", N, true, K, 0.0, T, 1, 2)));
    pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("r", "REC", N, false, K, 0.0, T, 1, 2)));
    sim::SimConfig cfg;
    cfg.rng = sim::RngKind::Sobol;
    cfg.rqmc_replicates = 10;
    cfg.n_paths = 10 * 2048;
    cfg.seed = 5;
    const auto run = simulate_pf(pf, m, {0, 1, 2, 3, 4}, cfg);
    EXPECT_EQ(run.sc.n_replicates, 10u);
    const auto pay = exposure::compute_profiles(run.cube, run.sc, 0);
    const auto rec = exposure::compute_profiles(run.cube, run.sc, 1);
    ASSERT_TRUE(pay.se_available);
    // Batch means over 10 replicates: the s.e. itself is noisy (about 24%), still inside 4 of them.
    check_sorensen_bollier(m, pay, rec, N, K, T, {1.0, 2.0, 3.0}, 0.05);
}

// ---- spec acceptance test 2: Gaussian sanity ---------------------------------------------------------

TEST(Profiles, GaussianSampleMatchesClosedFormsAndQuantiles) {
    struct Case {
        double mu, s;
    };
    const double kDisc = 0.97;
    const std::size_t n = 200000;
    std::mt19937_64 rng(2024);
    std::normal_distribution<double> nd(0.0, 1.0);
    for (const Case c : {Case{0.3, 1.0}, Case{-0.5, 2.0}, Case{2.0, 0.5}}) {
        Rows r;
        r.v.assign(1, std::vector<double>(n));
        r.d.assign(1, std::vector<double>(n, kDisc));
        for (auto& v : r.v[0]) v = c.mu + c.s * nd(rng);
        r.finish();
        const std::vector<double> dates{0.5};
        const auto prof = exposure::compute_profiles(dates, r.vs, r.ds, SamplingInfo{});
        const double a = c.mu / c.s;
        const double ee = c.mu * math::norm_cdf(a) + c.s * phi(a);
        const double ex2 = (c.mu * c.mu + c.s * c.s) * math::norm_cdf(a) + c.mu * c.s * phi(a);
        const double sd = std::sqrt(ex2 - ee * ee);
        const double se_exact = sd / std::sqrt(static_cast<double>(n));
        ASSERT_TRUE(prof.se_available);
        // EE within 4 s.e.; the reported s.e. matches the analytic standard deviation of max(V,0) / sqrt(n)
        // (the sample sd of 200k points is accurate to ~0.2%; 3% allows for the skew of max(V,0)).
        EXPECT_NEAR(prof.ee[0], ee, 4.0 * prof.ee_se[0]);
        EXPECT_NEAR(prof.ee_se[0], se_exact, 0.03 * se_exact);
        // E[min(V,0)] = E[V] - E[max(V,0)] = mu - EE.
        EXPECT_NEAR(prof.ene[0], c.mu - ee, 4.0 * prof.ene_se[0]);
        EXPECT_NEAR(prof.mtm[0], c.mu, 4.0 * prof.mtm_se[0]);
        EXPECT_NEAR(prof.mtm_se[0], c.s / std::sqrt(static_cast<double>(n)), 0.03 * c.s / std::sqrt(static_cast<double>(n)));
        // Constant discount factor: dEE = D EE exactly in structure (same sum scaled), to rounding.
        EXPECT_NEAR(prof.dee[0], kDisc * prof.ee[0], 1e-12);
        EXPECT_NEAR(prof.dene[0], kDisc * prof.ene[0], 1e-12);
        ASSERT_EQ(prof.quantiles.size(), 2u);
        for (std::size_t j = 0; j < 2; ++j) {
            const double q = prof.quantiles[j];
            const double xq = c.mu + c.s * math::inv_norm_cdf(q);
            ASSERT_GT(xq, 0.0); // all three cases have a positive quantile, so PFE_q = quantile of V itself
            // s.e. of a sample quantile: sqrt(q (1 - q) / n) / f(x_q), f the density of V.
            const double se_q = std::sqrt(q * (1.0 - q) / static_cast<double>(n)) / (phi((xq - c.mu) / c.s) / c.s);
            EXPECT_NEAR(prof.pfe[j][0], xq, 4.0 * se_q) << "q = " << q << " (s.e. " << se_q << ")";
            // The CI is the +-1.96 sqrt(nq(1-q)) rank interval: about +-1.96 s.e., and it contains the estimate.
            EXPECT_LE(prof.pfe_lo[j][0], prof.pfe[j][0]);
            EXPECT_GE(prof.pfe_hi[j][0], prof.pfe[j][0]);
            EXPECT_NEAR(0.5 * (prof.pfe_hi[j][0] - prof.pfe_lo[j][0]), 1.96 * se_q, 0.25 * 1.96 * se_q);
        }
    }
}

TEST(Profiles, StandardErrorEstimators) {
    const std::size_t n = 20000;
    std::mt19937_64 rng(77);
    std::normal_distribution<double> nd(0.0, 1.0);
    std::vector<double> z(n);
    for (auto& v : z) v = nd(rng);
    auto build = [&](std::vector<double> vals) {
        Rows r;
        r.v = {std::move(vals)};
        r.d = {std::vector<double>(r.v[0].size(), 1.0)};
        r.finish();
        return r;
    };
    const std::vector<double> dates{1.0};
    const auto plain = [&] {
        auto r = build(z);
        return exposure::compute_profiles(dates, r.vs, r.ds, SamplingInfo{});
    }();
    ASSERT_TRUE(plain.se_available);
    // Antithetic pairs (z, -z) around a nonlinear payoff: units are the pair means. A mean-zero V = z
    // pairs to exactly 0 so its s.e. is 0; for max(V,0) the pair mean is |z|/2 and the s.e. is that of |z|/2.
    {
        std::vector<double> anti(n);
        for (std::size_t j = 0; j < n / 2; ++j) {
            anti[2 * j] = z[j];
            anti[2 * j + 1] = -z[j];
        }
        auto r = build(anti);
        SamplingInfo si;
        si.antithetic = true;
        const auto p = exposure::compute_profiles(dates, r.vs, r.ds, si);
        ASSERT_TRUE(p.se_available);
        EXPECT_NEAR(p.mtm_se[0], 0.0, 1e-12); // every pair mean of V is 0 up to rounding
        // Independent computation of the s.e. of the pair means |z|/2.
        double sum = 0, sum2 = 0;
        for (std::size_t j = 0; j < n / 2; ++j) {
            const double u = 0.5 * std::abs(z[j]);
            sum += u;
            sum2 += u * u;
        }
        const double m = static_cast<double>(n / 2);
        const double var = (sum2 - sum * sum / m) / (m - 1.0);
        EXPECT_NEAR(p.ee_se[0], std::sqrt(var / m), 1e-12);
        // n odd with antithetic is rejected.
        auto r3 = build(std::vector<double>(7, 1.0));
        EXPECT_THROW((void)exposure::compute_profiles(dates, r3.vs, r3.ds, si), std::invalid_argument);
    }
    // Sobol: R = 1 has no s.e.; R = 10 batch means over 10 contiguous groups.
    {
        auto r = build(z);
        SamplingInfo si;
        si.rng = sim::RngKind::Sobol;
        const auto p1 = exposure::compute_profiles(dates, r.vs, r.ds, si);
        EXPECT_FALSE(p1.se_available);
        EXPECT_TRUE(std::isnan(p1.ee_se[0]));
        EXPECT_TRUE(std::isnan(p1.dene_se[0]));
        EXPECT_FALSE(std::isnan(p1.ee[0])); // the estimate itself is still there
        si.n_replicates = 10;
        const auto p10 = exposure::compute_profiles(dates, r.vs, r.ds, si);
        ASSERT_TRUE(p10.se_available);
        // Hand computation: sd of the 10 group means of max(z,0) / sqrt(10).
        std::vector<double> gm(10, 0.0);
        for (std::size_t g = 0; g < 10; ++g) {
            for (std::size_t p = g * 2000; p < (g + 1) * 2000; ++p) gm[g] += std::max(z[p], 0.0);
            gm[g] /= 2000.0;
        }
        const double mean = std::accumulate(gm.begin(), gm.end(), 0.0) / 10.0;
        double ss = 0;
        for (const double x : gm) ss += (x - mean) * (x - mean);
        EXPECT_NEAR(p10.ee_se[0], std::sqrt(ss / 9.0 / 10.0), 1e-12);
        // And it is close to the plain s.e. of an iid sample (10 batches: ~24% noise on the s.e.).
        EXPECT_GT(p10.ee_se[0], 0.4 * plain.ee_se[0]);
        EXPECT_LT(p10.ee_se[0], 2.5 * plain.ee_se[0]);
        si.n_replicates = 7; // 20000 % 7 != 0
        EXPECT_THROW((void)exposure::compute_profiles(dates, r.vs, r.ds, si), std::invalid_argument);
    }
}

TEST(Profiles, InputValidation) {
    Rows r;
    r.v = {{1.0, 2.0}, {1.0, 2.0}};
    r.d = {{1.0, 1.0}, {1.0, 1.0}};
    r.finish();
    const std::vector<double> dates{0.0, 1.0};
    EXPECT_NO_THROW((void)exposure::compute_profiles(dates, r.vs, r.ds, SamplingInfo{}));
    EXPECT_THROW((void)exposure::compute_profiles(std::vector<double>{1.0, 0.5}, r.vs, r.ds, SamplingInfo{}),
                 std::invalid_argument);
    EXPECT_THROW((void)exposure::compute_profiles(std::vector<double>{0.0}, r.vs, r.ds, SamplingInfo{}),
                 std::invalid_argument);
    ProfileOptions bad;
    bad.quantiles = {1.0};
    EXPECT_THROW((void)exposure::compute_profiles(dates, r.vs, r.ds, SamplingInfo{}, bad), std::invalid_argument);
    r.v[1][0] = std::numeric_limits<double>::quiet_NaN();
    r.finish();
    EXPECT_THROW((void)exposure::compute_profiles(dates, r.vs, r.ds, SamplingInfo{}), std::invalid_argument);
}

// ---- spec acceptance test 3: effective EE, EPE, EEPE -------------------------------------------------

namespace {
ExposureProfiles toy_profile(const std::vector<double>& dates, const std::vector<double>& ee) {
    ExposureProfiles p;
    p.dates = dates;
    p.ee = ee;
    return p;
}
} // namespace

TEST(Regulatory, HandComputedToyProfileWithPartialWeightDate) {
    // Dates 0, 0.5, 1.2, 2.0, maturity 2 -> horizon H = 1.
    // EffEE = running max of EE = {1, 3, 3, 5}.
    // Right-endpoint weights: k=1: min(0.5,1) - 0 = 0.5; k=2: t_1 = 0.5 < 1, min(1.2,1) - 0.5 = 0.5 (partial: the
    // full step would be 0.7); k=3: t_2 = 1.2 >= H, weight 0; EE(t_0) has no weight. Weights sum to H = 1.
    const auto p = toy_profile({0.0, 0.5, 1.2, 2.0}, {1.0, 3.0, 2.0, 5.0});
    const auto eff = exposure::effective_ee(p.ee);
    EXPECT_EQ(eff, (std::vector<double>{1.0, 3.0, 3.0, 5.0}));
    const auto reg = exposure::regulatory_metrics(p, 2.0);
    EXPECT_DOUBLE_EQ(reg.horizon, 1.0);
    EXPECT_NEAR(reg.epe, (3.0 * 0.5 + 2.0 * 0.5) / 1.0, 1e-15);   // 2.5
    EXPECT_NEAR(reg.eepe, (3.0 * 0.5 + 3.0 * 0.5) / 1.0, 1e-15);  // 3.0
    EXPECT_NEAR(reg.ead, 1.4 * 3.0, 1e-14);
    EXPECT_DOUBLE_EQ(reg.alpha, 1.4);
    exposure::RegulatoryOptions o;
    o.alpha = 1.0;
    EXPECT_NEAR(exposure::regulatory_metrics(p, 2.0, o).ead, 3.0, 1e-15);

    // Maturity inside the year: dates 0, 0.4, 0.8, H = 0.8, weights 0.4, 0.4, divided by 0.8.
    const auto q = toy_profile({0.0, 0.4, 0.8}, {9.0, 2.0, 4.0});
    const auto rq = exposure::regulatory_metrics(q, 0.8);
    EXPECT_DOUBLE_EQ(rq.horizon, 0.8);
    EXPECT_NEAR(rq.epe, (2.0 * 0.4 + 4.0 * 0.4) / 0.8, 1e-15);   // 3.0
    EXPECT_NEAR(rq.eepe, (9.0 * 0.4 + 9.0 * 0.4) / 0.8, 1e-14);  // EffEE = {9, 9, 9} -> 9 (EE(t_0) = 9 carries forward)
    // Dates ending before the horizon are rejected; so is a profile not starting at 0.
    EXPECT_THROW((void)exposure::regulatory_metrics(toy_profile({0.0, 0.5}, {1.0, 1.0}), 2.0), std::invalid_argument);
    EXPECT_THROW((void)exposure::regulatory_metrics(toy_profile({0.1, 1.0}, {1.0, 1.0}), 1.0), std::invalid_argument);
    // No live trade: everything zero.
    const auto z = exposure::regulatory_metrics(toy_profile({0.0, 1.0}, {0.0, 0.0}), 0.0);
    EXPECT_EQ(z.epe, 0.0);
    EXPECT_EQ(z.ead, 0.0);
}

TEST(Regulatory, EffectiveEeMonotoneEeepeGeEpeAndConstantProfile) {
    // Random non-negative profile on the default date set of a 3y portfolio.
    const auto dates = sim::default_exposure_dates(3.0);
    std::mt19937_64 rng(5);
    std::uniform_real_distribution<double> u(0.0, 10.0);
    std::vector<double> ee(dates.size());
    for (auto& v : ee) v = u(rng);
    const auto p = toy_profile(dates, ee);
    const auto eff = exposure::effective_ee(p.ee);
    ASSERT_EQ(eff.size(), ee.size());
    EXPECT_EQ(eff[0], ee[0]);
    for (std::size_t k = 1; k < eff.size(); ++k) {
        EXPECT_GE(eff[k], eff[k - 1]);
        EXPECT_GE(eff[k], ee[k]);
    }
    for (const double M : {0.3, 1.0, 3.0}) {
        const auto r = exposure::regulatory_metrics(p, M);
        EXPECT_GE(r.eepe, r.epe) << "M = " << M;
        EXPECT_DOUBLE_EQ(r.horizon, std::min(1.0, M));
    }
    // Constant EE = c: EPE = EEPE = c (the weights sum to H), including when a date straddles H.
    const double c = 123.456;
    const auto cst = toy_profile(dates, std::vector<double>(dates.size(), c));
    for (const double M : {0.5, 1.0, 3.0}) {
        const auto r = exposure::regulatory_metrics(cst, M);
        // EE(t_0) = c carries no weight but the other points do: sum w_k = H exactly up to rounding.
        EXPECT_NEAR(r.epe, c, 1e-12 * c) << "M = " << M;
        EXPECT_NEAR(r.eepe, c, 1e-12 * c) << "M = " << M;
    }
}

// ---- spec acceptance test 6: quantile definition ---------------------------------------------------------

TEST(Quantile, Type7AndOrderStatisticCiOnHandSamples) {
    // x = 1..100 in shuffled order: x_(i) = i.
    std::vector<double> x(100);
    std::iota(x.begin(), x.end(), 1.0);
    std::mt19937 g(3);
    std::shuffle(x.begin(), x.end(), g);
    const std::vector<double> qs{0.5, 0.95, 0.99, 0.01};
    const auto e = exposure::sample_quantiles(x, qs);
    ASSERT_EQ(e.size(), 4u);
    // q = 0.5: h = 99 * 0.5 + 1 = 50.5 -> 50 + 0.5 (51 - 50) = 50.5; nq = 50, half = 1.96 sqrt(25) = 9.8,
    // ranks floor(40.2) = 40 and ceil(59.8) = 60.
    EXPECT_DOUBLE_EQ(e[0].value, 50.5);
    EXPECT_EQ(e[0].rank_lo, 40u);
    EXPECT_EQ(e[0].rank_hi, 60u);
    EXPECT_DOUBLE_EQ(e[0].lo, 40.0);
    EXPECT_DOUBLE_EQ(e[0].hi, 60.0);
    // q = 0.95: h = 99 * 0.95 + 1 = 95.05 -> 95 + 0.05 = 95.05; nq = 95, half = 1.96 sqrt(4.75) = 4.2716,
    // ranks floor(90.73) = 90, ceil(99.27) = 100.
    EXPECT_NEAR(e[1].value, 95.05, 1e-12);
    EXPECT_EQ(e[1].rank_lo, 90u);
    EXPECT_EQ(e[1].rank_hi, 100u);
    // q = 0.99: h = 99.01 -> 99.01; nq = 99, half = 1.9501: ranks 97 and ceil(100.95) = 101 clipped to 100.
    EXPECT_NEAR(e[2].value, 99.01, 1e-12);
    EXPECT_EQ(e[2].rank_lo, 97u);
    EXPECT_EQ(e[2].rank_hi, 100u);
    // q = 0.01: h = 1.99 -> 1.99; nq = 1, half = 1.96 sqrt(0.99) = 1.95: floor(-0.95) = -1 clipped to 1, ceil(2.95) = 3.
    EXPECT_NEAR(e[3].value, 1.99, 1e-12);
    EXPECT_EQ(e[3].rank_lo, 1u);
    EXPECT_EQ(e[3].rank_hi, 3u);
    // Integer h: n = 5, q = 0.25 -> h = 2 -> x_(2); q = 0.9 -> 3.6 -> 4 + 0.6 (5 - 4) = 4.6.
    const std::vector<double> y{3.0, 1.0, 2.0, 5.0, 4.0};
    const auto f = exposure::sample_quantiles(y, std::vector<double>{0.25, 0.9, 0.5});
    EXPECT_DOUBLE_EQ(f[0].value, 2.0);
    EXPECT_NEAR(f[1].value, 4.6, 1e-12);
    EXPECT_DOUBLE_EQ(f[2].value, 3.0);
    // One point: every quantile is that point, both ranks 1.
    const auto s = exposure::sample_quantiles(std::vector<double>{7.0}, std::vector<double>{0.3, 0.99});
    EXPECT_DOUBLE_EQ(s[0].value, 7.0);
    EXPECT_EQ(s[1].rank_lo, 1u);
    EXPECT_EQ(s[1].rank_hi, 1u);
    // Invalid inputs.
    EXPECT_THROW((void)exposure::sample_quantiles(y, std::vector<double>{0.0}), std::invalid_argument);
    EXPECT_THROW((void)exposure::sample_quantiles(y, std::vector<double>{1.0}), std::invalid_argument);
    EXPECT_THROW((void)exposure::sample_quantiles(std::vector<double>{}, std::vector<double>{0.5}), std::invalid_argument);
}

TEST(Quantile, NthElementResultMatchesFullSortOnRandomData) {
    std::mt19937_64 rng(99);
    std::exponential_distribution<double> ex(1.0);
    for (const std::size_t n : {2u, 3u, 17u, 1000u, 4097u}) {
        std::vector<double> x(n);
        for (auto& v : x) v = ex(rng);
        const std::vector<double> qs{0.05, 0.5, 0.9, 0.95, 0.99, 0.999};
        const auto e = exposure::sample_quantiles(x, qs);
        std::vector<double> s = x;
        std::sort(s.begin(), s.end());
        for (std::size_t j = 0; j < qs.size(); ++j) {
            const double h = (static_cast<double>(n) - 1.0) * qs[j];
            const std::size_t lo = static_cast<std::size_t>(std::floor(h));
            const double expect = lo + 1 < n ? s[lo] + (h - static_cast<double>(lo)) * (s[lo + 1] - s[lo]) : s[lo];
            EXPECT_DOUBLE_EQ(e[j].value, expect) << "n = " << n << " q = " << qs[j];
            EXPECT_DOUBLE_EQ(e[j].lo, s[e[j].rank_lo - 1]);
            EXPECT_DOUBLE_EQ(e[j].hi, s[e[j].rank_hi - 1]);
            EXPECT_LE(e[j].rank_lo, e[j].rank_hi);
        }
    }
}

// ---- spec acceptance test 7: thread-count independence ---------------------------------------------------

TEST(Profiles, ThreadCountIndependence) {
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const double N = 1e6;
    for (const bool sobol : {false, true}) {
        // The swaption (Chebyshev table build per exposure date) is only in the Sobol / replicate run, to keep
        // the test short; the pseudo run prices a plain swap in set B.
        Portfolio pf;
        pf.add_netting_set({"A", "cpA"});
        pf.add_netting_set({"B", "cpB"});
        pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("a1", "A", N, true, par_rate(curve, 4.0) + 0.002, 0.0, 4.0)));
        pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("a2", "A", 0.6 * N, false, par_rate(curve, 3.0), 0.0, 3.0, 2, 2)));
        if (sobol) {
            auto und = swap_spec("sw", "B", N, true, par_rate(curve, 5.0) + 0.001, 1.0, 5.0);
            pf.add_trade(std::make_shared<trade::EuropeanSwaption>("sw", "B", InterestRateSwap(und), 1.0, true));
        } else {
            pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("b1", "B", N, false, par_rate(curve, 5.0) - 0.003, 0.0, 5.0)));
        }
        sim::SimConfig c1;
        c1.n_paths = 2400;
        c1.seed = 31;
        c1.antithetic = true;
        if (sobol) {
            c1.rng = sim::RngKind::Sobol;
            c1.rqmc_replicates = 4;
        }
        sim::SimConfig c4 = c1;
        c1.n_threads = 1;
        c4.n_threads = 4;
        const auto r1 = simulate_pf(pf, m, {}, c1, 1);
        const auto r4 = simulate_pf(pf, m, {}, c4, 4);
        ASSERT_TRUE(same_bits(r1.sc.log_disc, r4.sc.log_disc));
        ASSERT_TRUE(same_bits(r1.cube.data, r4.cube.data));
        for (std::size_t s = 0; s < 2; ++s) {
            ProfileOptions o1, o4;
            o1.n_threads = 1;
            o4.n_threads = 4;
            const auto p1 = exposure::compute_profiles(r1.cube, r1.sc, s, o1);
            const auto p4 = exposure::compute_profiles(r4.cube, r4.sc, s, o4);
            EXPECT_TRUE(same_profiles(p1, p4)) << "sobol = " << sobol << " set " << s;
            // The default (OpenMP max) thread count gives the same bits too.
            EXPECT_TRUE(same_profiles(p1, exposure::compute_profiles(r1.cube, r1.sc, s))) << "set " << s;
            EXPECT_EQ(p1.se_available, true);
            EXPECT_TRUE(std::isfinite(p1.ee_se[5]));
            EXPECT_GT(p1.ee[5], 0.0);
        }
    }
}

// ---- RQMC replicates in the simulator -----------------------------------------------------------------------

TEST(RqmcReplicates, SingleReplicateIsBitIdenticalToTheSingleSequencePath) {
    // FNV-1a checksums of (x, y, log_disc) of a Sobol run recorded with the code before rqmc_replicates
    // existed (same model, grid, seed 123, 1000 paths; independent of block_size for Sobol).
    const G2pp m(test::sample_curve(), test::typical_params());
    const sim::G2ppSimulator simr(m, {0.0, 0.25, 0.5, 1.0, 2.0, 3.5, 5.0});
    struct Expect {
        bool anti;
        std::uint64_t hash;
    };
    // The golden hashes are bit-exact and were recorded with MinGW-w64 GCC on Windows; other C libraries
    // round exp/log differently in the last bit, so elsewhere only the platform-independent property is
    // checked: for Sobol the paths do not depend on the block size.
#if defined(__MINGW32__)
    constexpr bool check_golden = true;
#else
    constexpr bool check_golden = false;
#endif
    for (const Expect e : {Expect{false, 5507199189902447449ull}, Expect{true, 12231551236408881732ull}}) {
        std::uint64_t first_block_hash = 0;
        for (const std::size_t block : {256u, 64u}) {
            sim::SimConfig c;
            c.n_paths = 1000;
            c.seed = 123;
            c.rng = sim::RngKind::Sobol;
            c.antithetic = e.anti;
            c.block_size = block;
            const auto sc = simr.simulate(c);
            EXPECT_EQ(sc.n_replicates, 1u);
            std::uint64_t h = 14695981039346656037ull;
            h = fnv_doubles(sc.x, h);
            h = fnv_doubles(sc.y, h);
            h = fnv_doubles(sc.log_disc, h);
            if (check_golden) EXPECT_EQ(h, e.hash) << "anti = " << e.anti << " block = " << block;
            if (block == 256u)
                first_block_hash = h;
            else
                EXPECT_EQ(h, first_block_hash) << "anti = " << e.anti << ": Sobol paths depend on block_size";
        }
    }
}

TEST(RqmcReplicates, GroupsAreIndependentShiftedSequencesAndValidated) {
    const G2pp m(test::sample_curve(), test::typical_params());
    const sim::G2ppSimulator simr(m, {0.0, 0.5, 1.0, 2.0});
    sim::SimConfig one;
    one.rng = sim::RngKind::Sobol;
    one.seed = 9;
    one.n_paths = 300;
    one.block_size = 64; // groups are cut into blocks of their own: 300 = 4 * 64 + 44
    const auto s1 = simr.simulate(one);
    sim::SimConfig two = one;
    two.n_paths = 600;
    two.rqmc_replicates = 2;
    const auto s2 = simr.simulate(two);
    EXPECT_EQ(s2.n_replicates, 2u);
    EXPECT_EQ(s2.rng, sim::RngKind::Sobol);
    // Replicate 0 restarts at point 0 with the base shift: it is exactly the single-sequence run of 300 paths.
    for (std::size_t k = 0; k < s1.n_dates(); ++k)
        for (std::size_t p = 0; p < 300; ++p) {
            ASSERT_EQ(s2.x_row(k)[p], s1.x_row(k)[p]);
            ASSERT_EQ(s2.log_disc_row(k)[p], s1.log_disc_row(k)[p]);
        }
    // Replicate 1 differs (another shift) and is itself a sensible sample: x(2) has sd ~ the model's.
    std::size_t differ = 0;
    for (std::size_t p = 0; p < 300; ++p) differ += s2.x_row(3)[300 + p] != s2.x_row(3)[p];
    EXPECT_GT(differ, 290u);
    auto mean_sd = [&](const double* r) {
        double s = 0, s2_ = 0;
        for (std::size_t p = 0; p < 300; ++p) {
            s += r[p];
            s2_ += r[p] * r[p];
        }
        return std::pair{s / 300.0, std::sqrt(s2_ / 300.0)};
    };
    const auto a = mean_sd(s2.x_row(3));
    const auto b = mean_sd(s2.x_row(3) + 300);
    EXPECT_NEAR(a.second, b.second, 0.25 * a.second);
    // Thread count and block size do not matter.
    sim::SimConfig three = two;
    three.n_threads = 3;
    three.block_size = 100;
    const auto s3 = simr.simulate(three);
    EXPECT_TRUE(same_bits(s2.x, s3.x));
    // Validation.
    sim::SimConfig bad = two;
    bad.n_paths = 601;
    EXPECT_THROW((void)simr.simulate(bad), std::invalid_argument);
    bad = two;
    bad.rqmc_replicates = 0;
    EXPECT_THROW((void)simr.simulate(bad), std::invalid_argument);
    bad = two;
    bad.rng = sim::RngKind::Pseudo;
    EXPECT_THROW((void)simr.simulate(bad), std::invalid_argument);
    bad = two;
    bad.antithetic = true;
    bad.n_paths = 602; // 301 per replicate: odd
    EXPECT_THROW((void)simr.simulate(bad), std::invalid_argument);
}

// ---- report ------------------------------------------------------------------------------------------------

TEST(Report, CsvHeaderMetricsAndRows) {
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    Portfolio pf;
    pf.add_netting_set({"NS/1", "cp"});
    pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("t", "NS/1", 1e6, true, par_rate(curve, 2.0) + 0.003, 0.0, 2.0)));
    sim::SimConfig cfg;
    cfg.n_paths = 2000;
    cfg.antithetic = true;
    const auto run = simulate_pf(pf, m, {}, cfg);
    const auto reports = exposure::make_exposure_reports(pf, run.cube, run.sc);
    ASSERT_EQ(reports.size(), 1u);
    EXPECT_DOUBLE_EQ(reports[0].maturity, 2.0);
    EXPECT_DOUBLE_EQ(reports[0].regulatory.horizon, 1.0);
    EXPECT_GT(reports[0].regulatory.eepe, 0.0);
    EXPECT_NEAR(reports[0].regulatory.ead, 1.4 * reports[0].regulatory.eepe, 1e-9);
    EXPECT_EQ(exposure::exposure_csv_name("NS/1"), "exposure_NS_1.csv");
    const auto dir = std::filesystem::temp_directory_path() / "ccr_report_test";
    const auto paths = exposure::write_exposure_csvs(reports, dir.string());
    ASSERT_EQ(paths.size(), 1u);
    std::ifstream f(paths[0]);
    ASSERT_TRUE(f.good());
    std::string line, header;
    std::size_t rows = 0, comments = 0;
    bool has_epe = false, has_eepe = false, has_ead = false, has_peak = false;
    while (std::getline(f, line)) {
        if (line.rfind('#', 0) == 0) {
            ++comments;
            has_epe |= line.rfind("# EPE:", 0) == 0;
            has_eepe |= line.rfind("# EEPE:", 0) == 0;
            has_ead |= line.rfind("# EAD:", 0) == 0;
            has_peak |= line.rfind("# peak_pfe_95:", 0) == 0;
        } else if (header.empty()) {
            header = line;
        } else {
            ++rows;
        }
    }
    EXPECT_TRUE(has_epe && has_eepe && has_ead && has_peak);
    EXPECT_GE(comments, 10u);
    EXPECT_EQ(header, "time,ee,ene,dee,dene,mtm,eff_ee,ee_se,ene_se,dee_se,dene_se,mtm_se,pfe_95,pfe_95_lo,pfe_95_hi,"
                      "pfe_99,pfe_99_lo,pfe_99_hi");
    EXPECT_EQ(rows, run.cube.n_dates);
    f.close(); // Windows cannot remove an open file
    std::filesystem::remove_all(dir);
}
