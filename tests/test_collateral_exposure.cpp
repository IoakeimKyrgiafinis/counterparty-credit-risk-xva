// Phase 4 tests on simulated G2++ cubes: acceptance tests 1, 2, 3 and 6 of the spec (and the real-cube
// versions of 4, 5, 7), the bit-identical thread check and the report flags.
#include "ccr/collateral/collateral.hpp"
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/exposure/profiles.hpp"
#include "ccr/exposure/report.hpp"
#include "ccr/math/normal.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/trade/interest_rate_swap.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ccr;
using collateral::CollateralModel;
using collateral::CollateralOptions;
using collateral::Csa;
using exposure::MtmCube;
using exposure::Portfolio;
using model::G2pp;
using trade::InterestRateSwap;
using trade::SwapSpec;

namespace {

constexpr double kDay = collateral::kBusinessDay;
constexpr double kPi = 3.14159265358979323846;

double par_rate(const curve::DiscountCurve& c, double mat) {
    double ann = 0.0;
    for (int i = 1; i <= static_cast<int>(std::lround(mat)); ++i) ann += c.df(static_cast<double>(i));
    return (1.0 - c.df(mat)) / ann;
}

SwapSpec swap_spec(const std::string& id, const std::string& ns, double N, bool payer, double K, double start,
                   double mat) {
    SwapSpec s;
    s.trade_id = id;
    s.netting_set_id = ns;
    s.notional = N;
    s.payer_fixed = payer;
    s.fixed_rate = K;
    s.start = start;
    s.maturity = mat;
    s.fixed_freq = 1;
    s.float_freq = 4;
    return s;
}

// The two-swap book of every netting set: payer 5y 100mm (3 bp... 30 bp above par) and receiver 3y 60mm
// (20 bp below par), so the net value moves in both directions and a swap pays a fixed coupon at t = 1, 2, ...
void add_book(Portfolio& pf, const curve::DiscountCurve& c, const std::string& ns) {
    pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec(ns + "_1", ns, 100e6, true, par_rate(c, 5.0) + 0.003, 0.0, 5.0)));
    pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec(ns + "_2", ns, 60e6, false, par_rate(c, 3.0) - 0.002, 0.0, 3.0)));
}

bool same_bits(const std::vector<double>& a, const std::vector<double>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

struct Run {
    sim::SimGrid grid;
    sim::ScenarioSet sc;
    MtmCube cube;
};

Run run(const Portfolio& pf, const G2pp& m, const std::vector<double>& reporting, std::size_t n_paths,
        std::uint64_t seed, bool antithetic, int threads = 0) {
    Run r;
    const auto dates = collateral::collateral_cube_dates(pf, reporting);
    r.grid = exposure::portfolio_grid(pf, dates);
    sim::SimConfig cfg;
    cfg.n_paths = n_paths;
    cfg.seed = seed;
    cfg.antithetic = antithetic;
    cfg.n_threads = threads;
    r.sc = sim::G2ppSimulator(m, r.grid.times).simulate(cfg);
    exposure::CubeOptions co;
    co.n_threads = threads;
    r.cube = exposure::compute_mtm_cube(pf, m, r.sc, r.grid, {}, co);
    return r;
}

std::size_t set_index(const Portfolio& pf, const std::string& id) {
    for (std::size_t i = 0; i < pf.netting_sets().size(); ++i)
        if (pf.netting_sets()[i].id == id) return i;
    throw std::logic_error("no netting set " + id);
}

// ---- the shared world: one cube with every CSA variant of the same book ---------------------------------

struct World {
    curve::DiscountCurve curve = test::sample_curve();
    G2pp model{curve, test::typical_params()};
    Portfolio pf;
    std::vector<double> reporting{0.0, 0.5, 0.99, 1.0, 1.01, 1.6, 2.5, 3.1};
    Run r;
    std::vector<collateral::CollateralisedSet> cs; // apply_csa of every set on `reporting`

    static Csa csa(double thr, double mpor_days) {
        Csa c;
        c.threshold_cpty = c.threshold_own = thr;
        c.mpor_years = mpor_days * kDay;
        return c;
    }

    World() {
        const auto add = [&](const std::string& id, std::optional<Csa> c) {
            pf.add_netting_set({id, "cpty", c});
            add_book(pf, curve, id);
        };
        add("NOCSA", std::nullopt);
        add("ZERO", csa(0.0, 0.0));                // acceptance 2: zero threshold / MTA, MPoR 0
        add("BIG", csa(1e15, 10.0));               // acceptance 4: threshold >> max |V|
        add("THR", csa(5e6, 0.0));                 // acceptance 5: threshold, MPoR 0
        Csa one = csa(0.0, 10.0);
        one.two_way = false;
        add("ONEWAY", one);                        // acceptance 7
        add("TWOWAY", csa(0.0, 10.0));             // also the 10-day point of acceptance 3
        Csa ia = csa(0.0, 10.0);
        ia.independent_amount = 1e6;
        add("IA", ia);                             // acceptance 7
        add("VM5", csa(0.0, 5.0));                 // acceptance 3
        add("VM20", csa(0.0, 20.0));
        r = run(pf, model, reporting, 10000, 11, true);
        for (std::size_t s = 0; s < pf.netting_sets().size(); ++s) cs.push_back(collateral::apply_csa(pf, r.cube, s, reporting));
    }
    const collateral::CollateralisedSet& get(const std::string& id) const { return cs[set_index(pf, id)]; }
    std::size_t idx(const std::string& id) const { return set_index(pf, id); }
    exposure::ExposureProfiles prof(const std::string& id) const {
        return exposure::compute_profiles(get(id), r.cube, r.sc);
    }
    // V of set `id` at reporting date k.
    std::span<const double> v(const std::string& id, std::size_t k) const {
        return r.cube.set_row(idx(id), collateral::cube_date_index(r.cube, reporting[k]));
    }
};

const World& world() {
    static const World w; // built once, shared by the tests below
    return w;
}

} // namespace

TEST(CollateralExposure, CubeHoldsReportingAndMarginDates) {
    const auto& w = world();
    for (const double t : w.reporting) EXPECT_NO_THROW((void)collateral::cube_date_index(w.r.cube, t));
    for (const double l : {5.0, 10.0, 20.0})
        for (const double t : {1.6, 3.1}) EXPECT_NO_THROW((void)collateral::cube_date_index(w.r.cube, t - l * kDay));
}

// Acceptance 1: no CSA -> collateralised exposure equals the uncollateralised one exactly.
TEST(CollateralExposure, NoCsaEqualsUncollateralisedExactly) {
    const auto& w = world();
    const std::size_t s = w.idx("NOCSA");
    const auto& cs = w.get("NOCSA");
    for (std::size_t k = 0; k < w.reporting.size(); ++k) {
        EXPECT_TRUE(std::all_of(cs.collateral_row(k).begin(), cs.collateral_row(k).end(), [](double c) { return c == 0.0; }));
        const auto vrow = w.v("NOCSA", k);
        ASSERT_EQ(0, std::memcmp(cs.net_row(k).data(), vrow.data(), vrow.size() * sizeof(double)));
    }
    // Profiles through the collateral path equal the Phase 3 profiles bit for bit on the same dates.
    const auto full = exposure::compute_profiles(w.r.cube, w.r.sc, s);
    const auto col = w.prof("NOCSA");
    for (std::size_t k = 0; k < w.reporting.size(); ++k) {
        const std::size_t d = collateral::cube_date_index(w.r.cube, w.reporting[k]);
        EXPECT_EQ(col.ee[k], full.ee[d]);
        EXPECT_EQ(col.ene[k], full.ene[d]);
        EXPECT_EQ(col.dee[k], full.dee[d]);
        EXPECT_EQ(col.pfe[1][k], full.pfe[1][d]);
        EXPECT_EQ(col.ee_se[k], full.ee_se[d]);
    }
    // The report of a set without CSA is not flagged; report_dates restricts the dates, empty keeps all.
    exposure::ReportOptions ro;
    ro.report_dates = w.reporting;
    const auto rep = exposure::make_exposure_report(w.pf, w.r.cube, w.r.sc, s, ro);
    EXPECT_FALSE(rep.collateralised);
    EXPECT_FALSE(rep.csa.has_value());
    EXPECT_EQ(rep.profiles.dates, w.reporting);
    EXPECT_EQ(rep.profiles.ee, col.ee);
    const auto rep_all = exposure::make_exposure_report(w.pf, w.r.cube, w.r.sc, s);
    EXPECT_EQ(rep_all.profiles.dates, w.r.cube.dates);
    EXPECT_EQ(rep_all.profiles.ee, full.ee);
    // A CSA set without report_dates is refused (the cube also holds margin dates).
    EXPECT_THROW((void)exposure::make_exposure_report(w.pf, w.r.cube, w.r.sc, w.idx("ZERO")), std::invalid_argument);
}

// Acceptance 2: zero threshold, zero MTA, MPoR = 0 -> exposure identically 0, also on a coupon date.
TEST(CollateralExposure, ZeroThresholdZeroMporGivesZeroExposureAcrossCoupons) {
    const auto& w = world();
    const auto& cs = w.get("ZERO");
    EXPECT_EQ(cs.lag, 0.0);
    double max_v = 0.0; // the books pay coupons at t = 1.0 (included in `reporting`): V(1.0) is ex-coupon
    for (std::size_t k = 0; k < w.reporting.size(); ++k) {
        for (std::size_t p = 0; p < w.r.cube.n_paths; ++p) {
            ASSERT_EQ(cs.net_row(k)[p], 0.0) << "date " << w.reporting[k] << " path " << p;
            max_v = std::max(max_v, std::abs(w.v("ZERO", k)[p]));
        }
    }
    EXPECT_GT(max_v, 1e6); // not vacuous: the uncollateralised values are large
    const auto prof = w.prof("ZERO");
    for (std::size_t k = 0; k < w.reporting.size(); ++k) {
        EXPECT_EQ(prof.ee[k], 0.0);
        EXPECT_EQ(prof.pfe[1][k], 0.0);
    }
    // The same set with a 10-day MPoR does not collapse at the coupon dates: exposure stays positive.
    const auto p10 = w.prof("TWOWAY");
    EXPECT_GT(p10.ee[3], 0.0);
}

// Acceptance 3: MPoR scaling against a separate simulation of the increment V(t) - V(t - MPoR).
TEST(CollateralExposure, ExposureScalesLikeSqrtMporAndMatchesIncrementDistribution) {
    const auto& w = world();
    // Second, independent simulation (other seed, iid paths, grid = just t and t - MPoR): the increment
    // dV = V(t) - V(t - L) of the uncollateralised book. With zero threshold / MTA and a two-way CSA the
    // collateralised exposure is E[(dV)^+].
    Portfolio pf2;
    pf2.add_netting_set({"INC", "cpty"});
    add_book(pf2, w.curve, "INC");
    std::vector<double> times;
    const std::vector<double> ts{1.6, 3.1};
    const std::vector<double> lags{5.0, 10.0, 20.0};
    for (const double t : ts)
        for (const double l : lags) {
            times.push_back(t - l * kDay);
            times.push_back(t);
        }
    std::sort(times.begin(), times.end());
    times.erase(std::unique(times.begin(), times.end()), times.end());
    const std::size_t n2 = 40000;
    const auto r2 = run(pf2, w.model, times, n2, 777, false);

    const std::vector<std::string> ids{"VM5", "TWOWAY", "VM20"};
    std::vector<std::vector<double>> ee(2, std::vector<double>(3));
    for (std::size_t ti = 0; ti < ts.size(); ++ti) {
        const std::size_t k = static_cast<std::size_t>(std::find(w.reporting.begin(), w.reporting.end(), ts[ti]) - w.reporting.begin());
        for (std::size_t li = 0; li < lags.size(); ++li) {
            const auto prof = w.prof(ids[li]);
            ee[ti][li] = prof.ee[k];
            // Direct simulation of the increment.
            const auto vt = r2.cube.set_row(0, collateral::cube_date_index(r2.cube, ts[ti]));
            const auto vl = r2.cube.set_row(0, collateral::cube_date_index(r2.cube, ts[ti] - lags[li] * kDay));
            double s1 = 0, s2 = 0, sp = 0, sp2 = 0;
            for (std::size_t p = 0; p < n2; ++p) {
                const double d = vt[p] - vl[p], dp = std::max(d, 0.0);
                s1 += d;
                s2 += d * d;
                sp += dp;
                sp2 += dp * dp;
            }
            const double n = static_cast<double>(n2);
            const double mu = s1 / n, sigma = std::sqrt((s2 - n * mu * mu) / (n - 1.0));
            const double ee_direct = sp / n, se_direct = std::sqrt((sp2 / n - ee_direct * ee_direct) / (n - 1.0));
            const double se_comb = std::hypot(prof.ee_se[k], se_direct);
            std::printf("[ mpor ] t=%.1f L=%2.0fd  EE_csa=%.0f (se %.0f)  E[dV+]=%.0f (se %.0f)  sigma/sqrt(2pi)=%.0f  "
                        "normal(mu,sigma)=%.0f\n",
                        ts[ti], lags[li], ee[ti][li], prof.ee_se[k], ee_direct, se_direct, sigma / std::sqrt(2.0 * kPi),
                        mu * math::norm_cdf(mu / sigma) + sigma * math::norm_pdf(mu / sigma));

            // (a) same quantity from two independent simulations: they differ only by Monte Carlo error.
            // Tolerance: 4 combined standard errors (false-failure probability ~6e-5 per check).
            EXPECT_NEAR(ee[ti][li], ee_direct, 4.0 * se_comb) << "t=" << ts[ti] << " L=" << lags[li];
            // (b) E[X+] for X ~ N(mu, sigma^2) is mu Phi(mu/sigma) + sigma phi(mu/sigma) -> sigma/sqrt(2 pi) for
            // mu = 0. Tolerance: 4 s.e. of the collateralised EE plus 3% of it for the departure of the swap-book
            // increment from normality (the book is a smooth, nearly linear function of the two Gaussian factors
            // over days, so skew and kurtosis are small).
            const double normal = mu * math::norm_cdf(mu / sigma) + sigma * math::norm_pdf(mu / sigma);
            EXPECT_NEAR(ee[ti][li], normal, 4.0 * prof.ee_se[k] + 0.03 * ee[ti][li]);
            // (c) the zero-drift form sigma / sqrt(2 pi): the drift (carry of the book over the MPoR) adds ~ mu / 2 to
            // E[dV+] (observed: a few percent of the EE at most), so 4 s.e. + 5% is a loose but meaningful band.
            EXPECT_NEAR(ee[ti][li], sigma / std::sqrt(2.0 * kPi), 4.0 * prof.ee_se[k] + 0.05 * ee[ti][li]);
        }
        // (d) sqrt(MPoR) scaling, 5 -> 10 -> 20 days: ratios sqrt(2) and 2. The three runs share paths, so the
        // ratio's Monte Carlo error is small (about 2% at most here); the stated tolerance of 4% covers what is not
        // sqrt-scaling: mean reversion of the fast factor (a = 0.6) shrinks the increment variance by ~ a L / 2
        // relative to L (~1.2% in sd at 20 days, ~0.3% at 5) and the carry drift of the book (the mu / 2 term).
        EXPECT_NEAR(ee[ti][1] / ee[ti][0], std::sqrt(2.0), 0.04 * std::sqrt(2.0));
        EXPECT_NEAR(ee[ti][2] / ee[ti][1], std::sqrt(2.0), 0.04 * std::sqrt(2.0));
        EXPECT_NEAR(ee[ti][2] / ee[ti][0], 2.0, 0.04 * 2.0);
    }
}

// Acceptance 4 on the real cube: a threshold far above any |V| leaves the exposure uncollateralised.
TEST(CollateralExposure, LargeThresholdEqualsUncollateralised) {
    const auto& w = world();
    const auto& cs = w.get("BIG");
    for (std::size_t k = 0; k < w.reporting.size(); ++k) {
        const auto vrow = w.v("BIG", k);
        ASSERT_EQ(0, std::memcmp(cs.net_row(k).data(), vrow.data(), vrow.size() * sizeof(double)));
    }
}

// Acceptance 5 on the real cube: threshold H, MPoR 0, MTA 0 -> E = min(V+, H) path-wise.
TEST(CollateralExposure, ThresholdWithoutMporCapsExposureAtThreshold) {
    const auto& w = world();
    const auto& cs = w.get("THR");
    ASSERT_EQ(cs.lag, 0.0);
    double worst = 0.0;
    bool capped = false;
    for (std::size_t k = 0; k < w.reporting.size(); ++k) {
        const auto v = w.v("THR", k);
        for (std::size_t p = 0; p < w.r.cube.n_paths; ++p) {
            const double want = std::min(std::max(v[p], 0.0), 5e6);
            worst = std::max(worst, std::abs(std::max(cs.net_row(k)[p], 0.0) - want));
            capped = capped || v[p] > 5e6;
        }
    }
    EXPECT_LT(worst, 1e-6); // round-off of V - (V - H) with |V| ~ 1e7-1e8 (ulp ~ 1e-8 to 1e-9)
    EXPECT_TRUE(capped);
}

// Acceptance 7 on the real cube: one-way vs two-way, and the independent amount.
TEST(CollateralExposure, OneWayAndIndependentAmount) {
    const auto& w = world();
    const auto one = w.prof("ONEWAY"), two = w.prof("TWOWAY"), ia = w.prof("IA");
    bool strictly_less = false;
    for (std::size_t k = 0; k < w.reporting.size(); ++k) {
        EXPECT_LE(one.ee[k], two.ee[k] + 1e-6);
        strictly_less = strictly_less || one.ee[k] < two.ee[k] - 1.0;
        // IA of 1mm received lowers EE by at most 1mm and never raises it.
        EXPECT_LE(ia.ee[k], two.ee[k]);
        EXPECT_GE(ia.ee[k], two.ee[k] - 1e6 - 1e-6);
        for (std::size_t p = 0; p < w.r.cube.n_paths; ++p)
            ASSERT_NEAR(w.get("TWOWAY").net_row(k)[p] - w.get("IA").net_row(k)[p], 1e6, 1e-6);
    }
    EXPECT_TRUE(strictly_less);
    // At the money-ish early dates (t=0: V(0) is deterministic) exposure is at most the IA-shifted two-way one.
    EXPECT_LE(ia.ee[0], two.ee[0]);
}

// Acceptance 6: MTA on the coarse margin grid against a daily run (1-year swap, same paths).
TEST(CollateralExposure, MtaCoarseMarginGridAgainstDailyGrid) {
    const auto c = test::sample_curve();
    const G2pp m(c, test::typical_params());
    Csa csa;
    csa.mpor_years = 10.0 * kDay;
    const double mta = 50000.0;
    csa.mta = mta;
    Portfolio pf;
    pf.add_netting_set({"S", "cpty", csa});
    pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("S1", "S", 100e6, true, par_rate(c, 1.0) + 0.002, 0.0, 1.0)));
    std::vector<double> daily, coarse;
    for (int k = 0; k <= 252; ++k) daily.push_back(k * kDay);
    for (int j = 0; j <= 50; ++j) coarse.push_back(5.0 * j * kDay); // 5-day grid; t - 10d is on it too
    const auto r = run(pf, m, daily, 4000, 31, true);
    const auto cd = collateral::apply_csa(r.cube, 0, csa, daily);
    const auto cc = collateral::apply_csa(r.cube, 0, csa, coarse);
    const auto pd = exposure::compute_profiles(cd, r.cube, r.sc);
    const auto pc = exposure::compute_profiles(cc, r.cube, r.sc);

    // Both runs hold, at the margin date t - L, a balance within MTA of V(t - L) (a call is made as soon as the
    // gap reaches MTA), so |X_coarse - X_daily| < 2 MTA path-wise, hence also for every EE and for EPE.
    double max_dee = 0.0, epe_d = 0.0, epe_c = 0.0, sum_d = 0.0, sum_c = 0.0;
    for (std::size_t j = 0; j < coarse.size(); ++j) {
        const std::size_t kd = 5 * j;
        ASSERT_NEAR(pd.dates[kd], pc.dates[j], 1e-9);
        max_dee = std::max(max_dee, std::abs(pd.ee[kd] - pc.ee[j]));
        for (std::size_t p = 0; p < r.cube.n_paths; ++p) {
            ASSERT_LT(std::abs(cd.net_row(kd)[p] - cc.net_row(j)[p]), 2.0 * mta + 1e-6);
            // collateral within MTA of V(t - L)
            if (kd >= 10) ASSERT_LT(std::abs(cd.collateral_row(kd)[p] - r.cube.set_row(0, collateral::cube_date_index(r.cube, daily[kd - 10]))[p]), mta);
        }
        if (j >= 1) { // right-endpoint rule on the common 5-day dates, H = 1 year ~ 250 days
            sum_d += pd.ee[kd] * 5.0 * kDay;
            sum_c += pc.ee[j] * 5.0 * kDay;
        }
    }
    epe_d = sum_d / (250.0 * kDay);
    epe_c = sum_c / (250.0 * kDay);
    std::printf("[ mta  ] daily-margin EPE=%.0f  5-day-margin EPE=%.0f  diff=%.0f (%.2f%% of daily)  max |dEE|=%.0f  (MTA %.0f)\n",
                epe_d, epe_c, epe_c - epe_d, 100.0 * (epe_c - epe_d) / epe_d, max_dee, mta);
    ::testing::Test::RecordProperty("epe_daily", std::to_string(epe_d));
    ::testing::Test::RecordProperty("epe_coarse", std::to_string(epe_c));
    EXPECT_LT(max_dee, 2.0 * mta); // rigorous bound derived above; the observed difference is far below it
    EXPECT_LT(std::abs(epe_c - epe_d), 2.0 * mta);
    EXPECT_GT(epe_d, 0.0);
    // The 2 MTA bound is rigorous but wider than EPE itself, so add an empirical one: coarse margining changes
    // only which paths cross the MTA on which day, a second-order effect; 10% of the daily EPE is about 15 times
    // the observed difference (0.7%) and would still catch a mis-aligned margin sequence.
    EXPECT_LT(std::abs(epe_c - epe_d), 0.10 * epe_d);
}

// Coupon spikes (D8) and bracketed reporting dates: a 1y quarterly-pay swap, zero threshold, 10-day MPoR.
// The EE spikes for a window L after each payment p; EPE on the plain quarterly dates weights the spike with the
// whole preceding quarter, EPE on collateral_report_dates ({p - eps, p, p + L - eps, p + L} added) with L.
// Reference: dates every 1/252.
TEST(CollateralExposure, BracketedReportDatesFixCouponSpikeWeighting) {
    const auto c = test::sample_curve();
    const G2pp m(c, test::typical_params());
    Csa csa;
    csa.mpor_years = 10.0 * kDay;
    Portfolio pf;
    pf.add_netting_set({"S", "cpty", csa});
    SwapSpec s = swap_spec("S1", "S", 100e6, true, par_rate(c, 1.0) + 0.01, 0.0, 1.0);
    s.fixed_freq = 4; // payments every quarter on both legs
    pf.add_trade(std::make_shared<InterestRateSwap>(s));

    const std::vector<double> quarterly{0.0, 0.25, 0.5, 0.75, 1.0};
    const auto bracketed = collateral::collateral_report_dates(pf, quarterly);
    const double L = 10.0 * kDay, eps = collateral::kSpikeBracketEps;
    const auto has = [&](double x) {
        return std::any_of(bracketed.begin(), bracketed.end(), [&](double t) { return std::abs(t - x) < 1e-9; });
    };
    // every payment p in (0, 1] contributes p - eps, p itself and (while inside the last base date) p + L - eps and p + L
    for (const double p : {0.25, 0.5, 0.75}) {
        EXPECT_TRUE(has(p - eps));
        EXPECT_TRUE(has(p));
        EXPECT_TRUE(has(p + L - eps));
        EXPECT_TRUE(has(p + L));
    }
    EXPECT_TRUE(has(1.0 - eps));
    // p itself is added even when it is not a base date (E6)
    const std::vector<double> sparse{0.0, 1.0};
    const auto from_sparse = collateral::collateral_report_dates(pf, sparse);
    for (const double p : {0.25, 0.5, 0.75})
        EXPECT_TRUE(std::any_of(from_sparse.begin(), from_sparse.end(), [&](double t) { return std::abs(t - p) < 1e-12; }));
    EXPECT_NEAR(bracketed.back(), 1.0, 1e-12); // nothing beyond the last base date
    EXPECT_GT(bracketed.size(), quarterly.size());
    EXPECT_TRUE(std::is_sorted(bracketed.begin(), bracketed.end()));
    // A portfolio without CSA (or a no-CSA set) adds nothing.
    Portfolio plain;
    plain.add_netting_set({"P", "cpty"});
    plain.add_trade(std::make_shared<InterestRateSwap>(swap_spec("P1", "P", 1e6, true, 0.03, 0.0, 1.0)));
    EXPECT_EQ(collateral::collateral_report_dates(plain, quarterly), quarterly);

    std::vector<double> daily;
    for (int k = 0; k <= 252; ++k) daily.push_back(k * kDay);
    std::vector<double> all = daily;
    all.insert(all.end(), bracketed.begin(), bracketed.end());
    std::sort(all.begin(), all.end());
    all.erase(std::unique(all.begin(), all.end(), [](double a, double b) { return b - a < 1e-10; }), all.end());
    const auto r = run(pf, m, all, 4000, 77, true); // the cube holds every date used below
    const auto epe = [&](const std::vector<double>& dates, double horizon) {
        const auto cs = collateral::apply_csa(r.cube, 0, csa, dates);
        const auto p = exposure::compute_profiles(cs, r.cube, r.sc);
        return exposure::time_weighted_average(p.dates, p.ee, horizon);
    };
    // H = 0.9: the spikes at 0.25, 0.5, 0.75 lie inside the horizon. H = 1.0 is a payment date: its spike
    // lies beyond the horizon and must not count.
    for (const double H : {0.9, 1.0}) {
        const double ref = epe(daily, H), plain_q = epe(quarterly, H), brk = epe(bracketed, H);
        std::printf("[ spike] H=%.1f EPE daily reference=%.0f  quarterly dates=%.0f (%+.1f%%)  bracketed dates=%.0f (%+.1f%%)\n",
                    H, ref, plain_q, 100.0 * (plain_q - ref) / ref, brk, 100.0 * (brk - ref) / ref);
        ::testing::Test::RecordProperty("epe_reference_H" + std::to_string(static_cast<int>(10 * H)), std::to_string(ref));
        ::testing::Test::RecordProperty("epe_bracketed_H" + std::to_string(static_cast<int>(10 * H)), std::to_string(brk));
        // Unbracketed quarterly dates overstate EPE (a spike gets a quarter's weight instead of L = 10 days).
        EXPECT_GT(plain_q, 1.5 * ref) << "H=" << H;
        // Bracketed dates carry the spike over exactly its window; what remains is the sparse sampling of the
        // level between payments (observed: see the print above, well inside), so 5%.
        EXPECT_NEAR(brk, ref, 0.05 * ref) << "H=" << H;
    }
}

// The instantaneous (no MPoR) variant against the classical one on the same cube (acceptance 8, rounding, is
// covered path-wise in test_collateral_rules.cpp).
TEST(CollateralExposure, InstantaneousVariantHasNoLagAndLowerExposure) {
    const auto& w = world();
    CollateralOptions inst;
    inst.model = CollateralModel::Instantaneous;
    const auto ci = collateral::apply_csa(w.pf, w.r.cube, w.idx("TWOWAY"), w.reporting, inst);
    EXPECT_EQ(ci.lag, 0.0);
    for (std::size_t k = 0; k < w.reporting.size(); ++k)
        for (std::size_t p = 0; p < w.r.cube.n_paths; ++p) ASSERT_EQ(ci.net_row(k)[p], 0.0); // zero thr/MTA -> X = 0
    const auto pi = exposure::compute_profiles(ci, w.r.cube, w.r.sc);
    const auto pc = w.prof("TWOWAY");
    for (std::size_t k = 0; k < w.reporting.size(); ++k) EXPECT_LE(pi.ee[k], pc.ee[k]);
}

// Bit-identical results for any thread count, from the simulation to the profiles.
TEST(CollateralExposure, ResultsDoNotDependOnThreadCount) {
    const auto c = test::sample_curve();
    const G2pp m(c, test::typical_params());
    Portfolio pf;
    Csa a;
    a.threshold_cpty = a.threshold_own = 2e6;
    a.mta = 3e5;
    a.rounding = 1e5;
    a.mpor_years = 10.0 * kDay;
    a.independent_amount = 5e5;
    pf.add_netting_set({"A", "cpty", a});
    add_book(pf, c, "A");
    Csa b;
    b.two_way = false;
    b.mpor_years = 5.0 * kDay;
    b.margin_frequency_years = 5.0 * kDay;
    pf.add_netting_set({"B", "cpty", b});
    add_book(pf, c, "B");
    pf.add_netting_set({"C", "cpty"});
    add_book(pf, c, "C");
    std::vector<double> e;
    for (int k = 0; k <= 26; ++k) e.push_back(k / 26.0);

    exposure::ReportOptions ro;
    ro.report_dates = e;
    std::vector<exposure::ExposureReport> reps[2];
    std::vector<collateral::CollateralisedSet> sets[2];
    std::vector<double> cube_data[2];
    const int threads[2] = {1, 4};
    for (int i = 0; i < 2; ++i) {
        const auto r = run(pf, m, e, 3000, 5, true, threads[i]);
        cube_data[i] = r.cube.data;
        CollateralOptions co;
        co.n_threads = threads[i];
        ro.collateral = co;
        ro.profiles.n_threads = threads[i];
        for (std::size_t s = 0; s < 3; ++s) sets[i].push_back(collateral::apply_csa(pf, r.cube, s, e, co));
        reps[i] = exposure::make_exposure_reports(pf, r.cube, r.sc, ro);
    }
    EXPECT_TRUE(same_bits(cube_data[0], cube_data[1]));
    for (std::size_t s = 0; s < 3; ++s) {
        EXPECT_TRUE(same_bits(sets[0][s].collateral, sets[1][s].collateral));
        EXPECT_TRUE(same_bits(sets[0][s].net_values, sets[1][s].net_values));
        EXPECT_TRUE(same_bits(reps[0][s].profiles.ee, reps[1][s].profiles.ee));
        EXPECT_TRUE(same_bits(reps[0][s].profiles.ene, reps[1][s].profiles.ene));
        EXPECT_TRUE(same_bits(reps[0][s].profiles.dee, reps[1][s].profiles.dee));
        EXPECT_TRUE(same_bits(reps[0][s].profiles.pfe[0], reps[1][s].profiles.pfe[0]));
        EXPECT_EQ(reps[0][s].regulatory.epe, reps[1][s].regulatory.epe);
        EXPECT_EQ(reps[0][s].regulatory.eepe, reps[1][s].regulatory.eepe);
    }
    // 3000 paths > one block of 1024: the block loop is exercised; and the collateral is not trivially zero.
    EXPECT_TRUE(std::any_of(sets[0][0].collateral.begin(), sets[0][0].collateral.end(), [](double v) { return v != 0.0; }));
}

// The compute_profiles overload checks its inputs.
TEST(CollateralExposure, ProfilesOverloadValidatesInputs) {
    const auto& w = world();
    auto cs = w.get("TWOWAY");
    auto bad = cs;
    bad.n_paths += 1;
    EXPECT_THROW((void)exposure::compute_profiles(bad, w.r.cube, w.r.sc), std::invalid_argument);
    bad = cs;
    bad.net_values.pop_back();
    EXPECT_THROW((void)exposure::compute_profiles(bad, w.r.cube, w.r.sc), std::invalid_argument);
    bad = cs;
    bad.dates[1] += 1e-3; // no longer a cube date
    EXPECT_THROW((void)exposure::compute_profiles(bad, w.r.cube, w.r.sc), std::invalid_argument);
}

// Report flags: a collateralised report says so and carries the CSA terms; an uncollateralised one is
// the unchanged Phase 3 layout.
TEST(CollateralExposure, ReportFlagsCollateralisedAndWritesCsaHeader) {
    const auto& w = world();
    exposure::ReportOptions ro;
    ro.report_dates = w.reporting;
    const auto rep = exposure::make_exposure_report(w.pf, w.r.cube, w.r.sc, w.idx("IA"), ro);
    EXPECT_TRUE(rep.collateralised);
    ASSERT_TRUE(rep.csa.has_value());
    EXPECT_EQ(rep.csa->independent_amount, 1e6);
    EXPECT_EQ(rep.profiles.dates, w.reporting);
    EXPECT_EQ(rep.profiles.ee, w.prof("IA").ee);
    const auto dir = std::filesystem::temp_directory_path() / "ccr_collateral_report_test";
    std::filesystem::create_directories(dir);
    const auto f1 = (dir / "ia.csv").string(), f2 = (dir / "plain.csv").string();
    exposure::write_exposure_csv(rep, f1);
    exposure::write_exposure_csv(exposure::make_exposure_report(w.pf, w.r.cube, w.r.sc, w.idx("NOCSA"), ro), f2);
    const auto slurp = [](const std::string& p) {
        std::ifstream f(p);
        std::stringstream ss;
        ss << f.rdbuf();
        return ss.str();
    };
    const std::string a = slurp(f1), b = slurp(f2);
    for (const char* key : {"# collateralised: 1", "# csa_model: classical", "# csa_lag: ", "# csa_threshold_cpty: 0",
                            "# csa_independent_amount: 1000000", "# csa_mpor_years: ", "# csa_two_way: 1", "# csa_mta: 0"})
        EXPECT_NE(a.find(key), std::string::npos) << key;
    EXPECT_EQ(b.find("csa_"), std::string::npos);
    EXPECT_EQ(b.find("collateralised"), std::string::npos);
    EXPECT_LT(a.find("# csa_lag"), a.find("time,ee")); // header lines precede the table
    std::filesystem::remove_all(dir);
}
