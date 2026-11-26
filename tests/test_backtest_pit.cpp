#include "ccr/backtest/pit.hpp"
#include "ccr/math/normal.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <vector>

using namespace ccr;
using namespace ccr::backtest;
using market::CivilDate;

namespace {

const std::string kFixture = CCR_FIXTURE_DIR "/treasury_sample.csv";

const CurveHistory& fixture() {
    static const CurveHistory h = load_curve_history(kFixture, {1990, 1, 1}, {2100, 1, 1});
    return h;
}

// Short lookback so that the 20-month fixture yields a dozen forecast dates (fit on ~100 daily changes).
BacktestOptions fixture_options() {
    BacktestOptions o;
    o.lookback_days = 150;
    o.n_paths = 400;
    o.min_test_obs = 2;
    return o;
}

long dn(const CivilDate& d) { return market::days_from_civil(d); }

// Independent re-derivation of the forecast dates from the rules (linear scans, no library helper).
std::vector<std::size_t> expected_forecast_indices(const CurveHistory& h, int lookback, int spacing) {
    std::vector<std::size_t> out;
    const long nominal0 = dn(h.dates.front()) + lookback;
    for (long k = 0;; ++k) {
        const long nominal = nominal0 + k * spacing;
        std::size_t i = 0;
        while (i < h.size() && dn(h.dates[i]) < nominal) ++i;
        if (i == h.size()) break;
        if (out.empty() || i != out.back()) out.push_back(i);
    }
    return out;
}

bool same_bits(double a, double b) { return a == b || (std::isnan(a) && std::isnan(b)); }

} // namespace

TEST(BacktestPit, LabelsAndStrides) {
    EXPECT_EQ(horizon_label(7), "1w");
    EXPECT_EQ(horizon_label(14), "2w");
    EXPECT_EQ(horizon_label(30), "1m");
    EXPECT_EQ(horizon_label(91), "3m");
    EXPECT_EQ(horizon_label(182), "6m");
    EXPECT_EQ(horizon_label(365), "1y");
    EXPECT_EQ(horizon_label(10), "10d");
    // k = max(1, ceil(h / spacing)) with the 28-day spacing
    const std::vector<std::pair<int, std::size_t>> k{{7, 1}, {14, 1}, {28, 1}, {30, 2}, {91, 4}, {182, 7}, {365, 14}};
    for (auto [h, s] : k) EXPECT_EQ(horizon_stride(h, 28), s) << h;
    EXPECT_THROW((void)horizon_stride(0, 28), std::invalid_argument);
    EXPECT_THROW((void)horizon_stride(7, 0), std::invalid_argument);
}

// ---- G6 calendar -----------------------------------------------------------------------------------

TEST(BacktestPit, ForecastDatesFollowTheCalendarRules) {
    const auto& h = fixture();
    auto o = fixture_options();
    const auto got = forecast_date_indices(h, o);
    const auto want = expected_forecast_indices(h, 150, 28);
    ASSERT_FALSE(want.empty());
    EXPECT_EQ(got, want);
    // first date has a full lookback; each snapped date is a trading day on or after its nominal date and < 28 + gap
    EXPECT_GE(dn(h.dates[got.front()]) - dn(h.dates.front()), 150);
    for (std::size_t j = 1; j < got.size(); ++j) {
        const long gap = dn(h.dates[got[j]]) - dn(h.dates[got[j - 1]]);
        EXPECT_GE(gap, 24) << j; // 28 days apart up to snapping of both ends
        EXPECT_LE(gap, 32) << j;
    }
    // an explicit later start moves the first date
    o.first_forecast_date = CivilDate{2019, 6, 1};
    const auto later = forecast_date_indices(h, o);
    ASSERT_FALSE(later.empty());
    EXPECT_GE(dn(h.dates[later.front()]), dn({2019, 6, 1}));
    EXPECT_LT(dn(h.dates[later.front()]), dn({2019, 6, 1}) + 5);
    // a lookback longer than the data: no forecast dates, not an error
    o = fixture_options();
    o.lookback_days = 5000;
    EXPECT_TRUE(forecast_date_indices(h, o).empty());
    EXPECT_TRUE(run_backtest(h, o).pits.empty());
}

// ---- 6. overlap handling ---------------------------------------------------------------------------------

TEST(BacktestPit, NonOverlappingSubsampleCounts) {
    const auto& h = fixture();
    const auto o = fixture_options();
    const auto r = run_backtest(h, o);
    for (const auto& f : r.fits) ASSERT_TRUE(f.ok) << market::to_iso(f.date) << ": " << f.error;
    const auto fd = expected_forecast_indices(h, o.lookback_days, o.spacing_days);
    ASSERT_EQ(r.forecast_dates.size(), fd.size());

    std::size_t checked = 0;
    for (const auto& s : r.stats) {
        // expected observations from the rules: dates with a horizon date inside the data, then every k-th
        std::size_t n_valid = 0;
        for (auto i : fd) {
            const long target = dn(h.dates[i]) + s.horizon_days;
            if (dn(h.dates.back()) >= target) ++n_valid;
        }
        const std::size_t k = (static_cast<std::size_t>(s.horizon_days) + 27) / 28; // ceil(h / 28)
        const std::size_t stride = std::max<std::size_t>(1, k);
        const std::size_t expected_n = (n_valid + stride - 1) / stride;
        EXPECT_EQ(s.n_all, n_valid) << s.subject << " " << s.horizon_days;
        EXPECT_EQ(s.stride, stride);
        EXPECT_EQ(s.n, expected_n) << s.subject << " " << s.horizon_days;
        ++checked;
    }
    EXPECT_EQ(checked, 2u * 5u * 6u); // 2 variants x (3 yields + 2 swaps) x 6 horizons: all groups present

    // the in_test flags of the PIT rows are exactly the forecast indices = 0 mod k, and the stat n counts them
    for (const auto& s : r.stats) {
        std::size_t flagged = 0;
        for (const auto& p : r.pits)
            if (p.variant == s.variant && p.subject == s.subject && p.horizon_days == s.horizon_days) {
                EXPECT_EQ(p.in_test, p.forecast_index % s.stride == 0);
                flagged += p.in_test;
            }
        EXPECT_EQ(flagged, s.n);
    }
    // statistics need min_test_obs observations: the 1y horizon has too few non-overlapping dates here
    for (const auto& s : r.stats)
        if (s.n < o.min_test_obs) EXPECT_EQ(s.light, Light::NotTested);
        else EXPECT_NE(s.light, Light::NotTested);
}

// ---- 4. point-in-time hygiene ---------------------------------------------------------------------------------

TEST(BacktestPit, FitAtADateIgnoresLaterData) {
    const auto& h = fixture();
    const auto o = fixture_options();
    const auto fd = forecast_date_indices(h, o);
    ASSERT_GE(fd.size(), 6u);
    for (std::size_t j : {std::size_t{0}, std::size_t{3}, fd.size() - 1}) {
        const std::size_t idx = fd[j];
        const auto full = fit_point_in_time(h, idx, o);
        CurveHistory cut; // all data after the forecast date removed
        cut.dates.assign(h.dates.begin(), h.dates.begin() + static_cast<long>(idx) + 1);
        cut.curves.assign(h.curves.begin(), h.curves.begin() + static_cast<long>(idx) + 1);
        const auto trunc = fit_point_in_time(cut, idx, o);
        // bit-identical: the same rows go through the same arithmetic
        EXPECT_EQ(full.params.a, trunc.params.a);
        EXPECT_EQ(full.params.b, trunc.params.b);
        EXPECT_EQ(full.params.sigma, trunc.params.sigma);
        EXPECT_EQ(full.params.eta, trunc.params.eta);
        EXPECT_EQ(full.params.rho, trunc.params.rho);
        EXPECT_EQ(full.rmse_corr, trunc.rmse_corr);
        EXPECT_EQ(full.n_obs, trunc.n_obs);
        // garbage after the date (a different curve in every later row) changes nothing either
        CurveHistory junk = h;
        for (std::size_t i = idx + 1; i < junk.size(); ++i) junk.curves[i] = h.curves[0];
        EXPECT_EQ(fit_point_in_time(junk, idx, o).params.sigma, full.params.sigma);
        // the test is sensitive: perturbing a row inside the window does change the fit
        CurveHistory touched = h;
        touched.curves[idx - 20] = h.curves[idx - 40];
        EXPECT_NE(fit_point_in_time(touched, idx, o).params.sigma, full.params.sigma);
        // and a row before the lookback does not
        CurveHistory old = h;
        std::size_t i0 = idx;
        while (i0 > 0 && dn(h.dates[i0 - 1]) >= dn(h.dates[idx]) - o.lookback_days) --i0;
        if (i0 > 2) {
            old.curves[i0 - 2] = h.curves[0];
            EXPECT_EQ(fit_point_in_time(old, idx, o).params.sigma, full.params.sigma);
        }
    }
    EXPECT_THROW((void)fit_point_in_time(h, h.size(), o), std::invalid_argument);
}

// The same property through the whole pipeline: cutting the history right after the 5th forecast date leaves the
// fits (and hence the forecasts) of every date up to it unchanged.
TEST(BacktestPit, PipelineFitsIgnoreLaterData) {
    const auto& h = fixture();
    const auto o = fixture_options();
    const auto full = run_backtest(h, o);
    const std::size_t idx = full.fits[4].date_index;
    CurveHistory cut;
    cut.dates.assign(h.dates.begin(), h.dates.begin() + static_cast<long>(idx) + 1);
    cut.curves.assign(h.curves.begin(), h.curves.begin() + static_cast<long>(idx) + 1);
    const auto part = run_backtest(cut, o);
    ASSERT_EQ(part.fits.size(), 5u);
    for (std::size_t j = 0; j < 5; ++j) {
        EXPECT_EQ(part.fits[j].date, full.fits[j].date);
        EXPECT_EQ(part.fits[j].params.a, full.fits[j].params.a);
        EXPECT_EQ(part.fits[j].params.sigma, full.fits[j].params.sigma);
        EXPECT_EQ(part.fits[j].params.rho, full.fits[j].params.rho);
    }
}

// ---- determinism: results do not depend on the thread count -----------------------------------------

TEST(BacktestPit, ResultsAreBitIdenticalForAnyThreadCount) {
    const auto& h = fixture();
    auto o = fixture_options();
    o.n_threads = 1;
    const auto r1 = run_backtest(h, o);
    ASSERT_FALSE(r1.pits.empty());
    for (int nt : {2, 5, 0}) {
        o.n_threads = nt;
        const auto r = run_backtest(h, o);
        ASSERT_EQ(r.pits.size(), r1.pits.size());
        for (std::size_t i = 0; i < r.pits.size(); ++i) {
            ASSERT_TRUE(same_bits(r.pits[i].pit, r1.pits[i].pit)) << "row " << i << " threads " << nt;
            ASSERT_TRUE(same_bits(r.pits[i].realised, r1.pits[i].realised));
            ASSERT_EQ(r.pits[i].subject, r1.pits[i].subject);
        }
        ASSERT_EQ(r.stats.size(), r1.stats.size());
        for (std::size_t i = 0; i < r.stats.size(); ++i) {
            ASSERT_TRUE(same_bits(r.stats[i].ad.p_value, r1.stats[i].ad.p_value));
            ASSERT_TRUE(same_bits(r.stats[i].ks.statistic, r1.stats[i].ks.statistic));
        }
    }
    // a different seed changes the swap PITs (Monte Carlo) but not the yield PITs (exact)
    o.n_threads = 1;
    o.seed += 1;
    const auto rs = run_backtest(h, o);
    bool swap_differs = false;
    for (std::size_t i = 0; i < rs.pits.size(); ++i) {
        if (rs.pits[i].subject.rfind("zero_", 0) == 0) ASSERT_TRUE(same_bits(rs.pits[i].pit, r1.pits[i].pit));
        else swap_differs = swap_differs || rs.pits[i].pit != r1.pits[i].pit;
    }
    EXPECT_TRUE(swap_differs);
}

TEST(BacktestPit, PitsAreProperProbabilities) {
    const auto r = run_backtest(fixture(), fixture_options());
    ASSERT_FALSE(r.pits.empty());
    for (const auto& p : r.pits) {
        EXPECT_GE(p.pit, 0.0);
        EXPECT_LE(p.pit, 1.0);
        EXPECT_GT(p.horizon_years, 0.0);
        EXPECT_GT(dn(p.horizon_date), dn(p.forecast_date));
        EXPECT_GE(dn(p.horizon_date) - dn(p.forecast_date), p.horizon_days);
        EXPECT_NEAR(p.horizon_years, (dn(p.horizon_date) - dn(p.forecast_date)) / 365.0, 1e-15);
    }
    // vol_scale only changes the forecast spread: the realised values are unchanged, the PITs move towards 0.5 as the vol grows
    auto o = fixture_options();
    o.vol_scale = 4.0;
    const auto wide = run_backtest(fixture(), o);
    ASSERT_EQ(wide.pits.size(), r.pits.size());
    double dev1 = 0, dev4 = 0;
    for (std::size_t i = 0; i < r.pits.size(); ++i) {
        EXPECT_EQ(wide.pits[i].realised, r.pits[i].realised);
        dev1 += std::abs(r.pits[i].pit - 0.5);
        dev4 += std::abs(wide.pits[i].pit - 0.5);
    }
    EXPECT_LT(dev4, dev1);
}

// ---- G4: the exact normal PIT against the Phase 1 simulator --------------------------------------------

// 2,000 simulated (x(h), y(h)) from the Phase 1 simulator give the same distribution of the 5y zero yield as
// the exact normal forecast, for both drift variants. The simulated PIT of z* = mean + q sd is the empirical cdf
// F_N(z*), whose sampling error is sqrt(u (1 - u) / N) (u = Phi(q)); the check allows 4 such standard errors
// (fixed seed; a genuine mismatch of the law moves u by far more).
TEST(BacktestPit, ExactYieldPitMatchesPhase1Simulator) {
    const auto curve = test::sample_curve();
    const auto p = test::typical_params();
    const model::G2pp model(curve, p);
    const double h = 0.25, tau = 5.0;
    const sim::G2ppSimulator simulator(model, {0.0, h});
    sim::SimConfig cfg;
    cfg.n_paths = 2000;
    cfg.seed = 7;
    const auto sc = simulator.simulate(cfg);
    ASSERT_EQ(sc.n_paths, 2000u);
    for (auto variant : {DriftVariant::RnDrift, DriftVariant::NoDrift}) {
        std::vector<double> z;
        for (std::size_t i = 0; i < sc.n_paths; ++i) {
            const double x = sc.x_row(1)[i], y = sc.y_row(1)[i];
            const double P = variant == DriftVariant::RnDrift
                                 ? model.zcb(h, h + tau, x, y)
                                 : curve.df(tau) * std::exp(-model::B(p.a, tau) * x - model::B(p.b, tau) * y);
            z.push_back(-std::log(P) / tau);
        }
        const auto f = zero_yield_forecast(model, variant, h, tau);
        for (double q : {-2.0, -1.0, -0.3, 0.0, 0.7, 1.5, 2.2}) {
            const double zstar = f.mean + f.sd * q;
            const double exact = math::norm_cdf(q);
            const double mc = static_cast<double>(std::count_if(z.begin(), z.end(), [&](double v) { return v < zstar; })) / 2000.0;
            const double se = std::sqrt(exact * (1.0 - exact) / 2000.0);
            EXPECT_NEAR(mc, exact, 4.0 * se + 1e-12) << to_string(variant) << " q=" << q;
        }
    }
    // the two variants differ only in the mean (same state law): sd equal, mean differs by the drift
    const auto rn = zero_yield_forecast(model, DriftVariant::RnDrift, h, tau);
    const auto nd = zero_yield_forecast(model, DriftVariant::NoDrift, h, tau);
    EXPECT_DOUBLE_EQ(rn.sd, nd.sd);
    EXPECT_NE(rn.mean, nd.mean);
    EXPECT_NEAR(nd.mean, curve.zero_rate(tau), 1e-14); // curve unchanged
    EXPECT_THROW((void)zero_yield_forecast(model, DriftVariant::RnDrift, 0.0, tau), std::invalid_argument);
}

// ---- G5: swap helpers ---------------------------------------------------------------------------------------

TEST(BacktestPit, ParSwapIsWorthZeroAtTheForecastDate) {
    const auto curve = test::sample_curve();
    for (int T : {2, 5, 10}) {
        const double K = par_swap_rate(curve, T);
        double annuity = 0.0;
        std::vector<double> dfs;
        for (int i = 1; i <= T; ++i) {
            annuity += curve.df(i);
            dfs.push_back(curve.df(i));
        }
        EXPECT_NEAR(K * annuity, 1.0 - curve.df(T), 1e-15);
        EXPECT_NEAR(payer_swap_value(dfs, 1, T, K, curve.df(1)), 0.0, 1e-15);
    }
}

// Cash-flow by cash-flow valuation on a shifted curve, independent of the telescoped float leg.
TEST(BacktestPit, PayerSwapValueMatchesCashflowValuation) {
    const auto curve0 = test::sample_curve();
    const int T = 5;
    const double K = par_swap_rate(curve0, T), df0_1 = curve0.df(1.0);
    for (double h : {0.02, 0.25, 0.9, 1.0, 1.004}) {
        const int i0 = static_cast<int>(std::floor(h)) + 1;
        auto P = [&](double s) { return s <= 0.0 ? 1.0 : curve0.df(s) * std::exp(-0.013 * s); }; // some other curve at h
        std::vector<double> dfs;
        for (int i = i0; i <= T; ++i) dfs.push_back(P(i - h));
        double value = 0.0, prev = 1.0;
        for (int i = i0; i <= T; ++i) {
            const double s = i - h;
            double coupon; // float coupon paid at t_i (accrual 1 year)
            if (i == 1) coupon = 1.0 / df0_1 - 1.0;          // fixed at the forecast date
            else if (i == i0) coupon = 1.0 / P(s) - 1.0;     // period reset at h
            else coupon = prev / P(s) - 1.0;                 // forward set by the curve at h
            value += (coupon - K) * P(s);
            prev = P(s);
        }
        EXPECT_NEAR(payer_swap_value(dfs, i0, T, K, df0_1), value, 1e-14) << "h=" << h;
    }
    EXPECT_THROW((void)payer_swap_value({0.9}, 1, 5, K, df0_1), std::invalid_argument); // wrong length
    EXPECT_THROW((void)payer_swap_value({0.9, 0.8}, 6, 5, K, df0_1), std::invalid_argument);
    EXPECT_THROW((void)par_swap_rate(curve0, 0), std::invalid_argument);
}

// ---- input validation ---------------------------------------------------------------------------------------

TEST(BacktestPit, OptionValidation) {
    const auto& h = fixture();
    auto bad = [&](auto&& mutate) {
        auto o = fixture_options();
        mutate(o);
        EXPECT_THROW((void)run_backtest(h, o), std::invalid_argument);
    };
    bad([](BacktestOptions& o) { o.horizons_days.clear(); });
    bad([](BacktestOptions& o) { o.horizons_days = {7, 7}; });
    bad([](BacktestOptions& o) { o.horizons_days = {0}; });
    bad([](BacktestOptions& o) { o.horizons_days = {7, 400}; }); // swap valuation only up to 1y
    bad([](BacktestOptions& o) { o.spacing_days = 0; });
    bad([](BacktestOptions& o) { o.lookback_days = 0; });
    bad([](BacktestOptions& o) { o.fit_tenors = {2, 5}; });
    bad([](BacktestOptions& o) { o.yield_tenors = {-1.0}; });
    bad([](BacktestOptions& o) { o.swap_tenors = {1}; });
    bad([](BacktestOptions& o) { o.variants.clear(); });
    bad([](BacktestOptions& o) { o.yield_tenors.clear(); o.swap_tenors.clear(); });
    bad([](BacktestOptions& o) { o.n_paths = 5; });
    bad([](BacktestOptions& o) { o.vol_scale = 0.0; });
    bad([](BacktestOptions& o) { o.min_test_obs = 1; });
    // yields only: horizons beyond 1y are then allowed and the swap rows are absent
    auto o = fixture_options();
    o.swap_tenors.clear();
    o.horizons_days = {7, 400};
    const auto r = run_backtest(h, o);
    for (const auto& p : r.pits) EXPECT_EQ(p.subject.rfind("zero_", 0), 0u);
}

TEST(BacktestPit, EveryFitFailingThrows) {
    // a history too short for any fit (20-day lookback: fewer than 30 daily changes) must not return a silent empty result
    const auto& h = fixture();
    CurveHistory tiny;
    tiny.dates.assign(h.dates.begin(), h.dates.begin() + 40);
    tiny.curves.assign(h.curves.begin(), h.curves.begin() + 40);
    auto o2 = fixture_options();
    o2.lookback_days = 20;
    ASSERT_FALSE(forecast_date_indices(tiny, o2).empty());
    try {
        (void)run_backtest(tiny, o2);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        const std::string msg = e.what();
        EXPECT_NE(msg.find("fits failed"), std::string::npos) << msg;
        EXPECT_NE(msg.find("30 daily changes"), std::string::npos) << msg; // carries the first fit error
    }
}

TEST(BacktestPit, ScoreCountsTrafficLights) {
    std::vector<StatRow> rows(5);
    const Light l[] = {Light::Green, Light::Amber, Light::Red, Light::Red, Light::NotTested};
    for (int i = 0; i < 5; ++i) {
        rows[i].variant = i < 4 ? DriftVariant::RnDrift : DriftVariant::NoDrift;
        rows[i].subject = i == 1 ? "payer_5y" : "zero_2y";
        rows[i].light = l[i];
    }
    rows[4].variant = DriftVariant::RnDrift;
    const auto s = score(rows, DriftVariant::RnDrift);
    EXPECT_EQ(s.green, 1);
    EXPECT_EQ(s.amber, 1);
    EXPECT_EQ(s.red, 2);
    EXPECT_EQ(s.not_tested, 1);
    EXPECT_EQ(s.value(), 5); // amber + 2 red
    EXPECT_EQ(score(rows, DriftVariant::RnDrift, "payer").amber, 1);
    EXPECT_EQ(score(rows, DriftVariant::RnDrift, "payer").value(), 1);
    EXPECT_EQ(score(rows, DriftVariant::NoDrift).value(), 0);
}

// ---- mid-rank Monte Carlo PIT and saturated rows -------------------------------------------------------------

TEST(BacktestPit, McPitIsMidRankStrictlyInsideTheUnitInterval) {
    const std::size_t N = 400;
    // realised value below every draw / above every draw: 0.5/(N+1) and 1 - 0.5/(N+1), never exactly 0 or 1
    EXPECT_DOUBLE_EQ(mc_pit(0, 0, N), 0.5 / 401.0);
    EXPECT_DOUBLE_EQ(mc_pit(N, 0, N), 1.0 - 0.5 / 401.0);
    EXPECT_DOUBLE_EQ(mc_pit(200, 0, N), 200.5 / 401.0);        // 200 draws below: (200 + 0.5) / 401
    EXPECT_DOUBLE_EQ(mc_pit(10, 4, N), (10.0 + 2.0 + 0.5) / 401.0); // ties count half
    EXPECT_DOUBLE_EQ(mc_pit(0, N, N), 0.5);                    // every draw equal to the realised value
    EXPECT_THROW((void)mc_pit(0, 0, 0), std::invalid_argument);
    EXPECT_THROW((void)mc_pit(300, 101, N), std::invalid_argument);
    // one saturated row no longer dominates Anderson-Darling: u = 0.5/(N+1) instead of the 1e-15 clamp. The sum in A^2
    // gets ln(u) = -34.5 vs ln(0.5/401) = -6.7 for that row, i.e. about (34.5 - 6.7) / n = 0.56 less A^2 at n = 50.
    std::vector<double> u;
    for (int i = 0; i < 50; ++i) u.push_back((i + 0.5) / 50.0);
    auto lo = u, zero = u;
    lo[0] = mc_pit(0, 0, N);
    zero[0] = 0.0;
    const double a_mid = anderson_darling_test(lo).statistic, a_zero = anderson_darling_test(zero).statistic;
    EXPECT_GT(a_zero - a_mid, 0.5);
    EXPECT_LT(a_zero - a_mid, 0.6);
}

TEST(BacktestPit, SaturatedSwapPitsAreFlaggedAndCounted) {
    // vol_scale -> 0 collapses the forecast onto a point, so the realised MtM is outside all N draws almost everywhere
    auto o = fixture_options();
    o.vol_scale = 1e-4;
    const auto r = run_backtest(fixture(), o);
    const double lo = 0.5 / (static_cast<double>(o.n_paths) + 1.0), hi = 1.0 - lo;
    std::size_t n_sat = 0;
    for (const auto& p : r.pits) {
        if (p.subject.rfind("payer_", 0) == 0) {
            EXPECT_GT(p.pit, 0.0);
            EXPECT_LT(p.pit, 1.0);
            const bool at_edge = p.pit == lo || p.pit == hi;
            EXPECT_EQ(p.saturated, at_edge) << p.subject << " " << market::to_iso(p.forecast_date);
            if (p.saturated) ++n_sat;
        } else {
            EXPECT_FALSE(p.saturated); // exact normal cdf: no draws, nothing to saturate
        }
    }
    EXPECT_GT(n_sat, 0u);
    std::size_t total = 0;
    for (const auto& s : r.stats) {
        std::size_t expect = 0;
        for (const auto& p : r.pits)
            if (p.in_test && p.saturated && p.variant == s.variant && p.subject == s.subject && p.horizon_days == s.horizon_days)
                ++expect;
        EXPECT_EQ(s.n_saturated, expect) << s.subject << " " << s.horizon_days;
        EXPECT_LE(s.n_saturated, s.n);
        if (s.subject.rfind("zero_", 0) == 0) EXPECT_EQ(s.n_saturated, 0u);
        total += s.n_saturated;
    }
    EXPECT_GT(total, 0u);
}

// ---- one real-data-style PIT row against an independent hand computation -------------------------------------

namespace {
// G2++ V(t, T) with tau = T - t (Brigo & Mercurio, eq. 4.10), in long double: the b -> 0 branch cancels badly in double.
long double v_hand(const model::G2ppParams& p, long double tau) {
    const long double a = p.a, b = p.b, s = p.sigma, e = p.eta, r = p.rho;
    auto f = [&](long double k) { return tau + 2.0L / k * expl(-k * tau) - 1.0L / (2.0L * k) * expl(-2.0L * k * tau) - 3.0L / (2.0L * k); };
    return s * s / (a * a) * f(a) + e * e / (b * b) * f(b) +
           2.0L * r * s * e / (a * b) *
               (tau + (expl(-a * tau) - 1.0L) / a + (expl(-b * tau) - 1.0L) / b - (expl(-(a + b) * tau) - 1.0L) / (a + b));
}
} // namespace

TEST(BacktestPit, ZeroYieldPitRowMatchesHandComputationOnTheFixture) {
    const auto& h = fixture();
    auto o = fixture_options();
    o.swap_tenors.clear();
    o.horizons_days = {30};
    o.yield_tenors = {5.0};
    const auto r = run_backtest(h, o);
    const std::size_t fi = 4;
    ASSERT_GT(r.fits.size(), fi);
    const auto& fit = r.fits[fi];
    ASSERT_TRUE(fit.ok);
    const auto p = fit.params; // vol_scale = 1: the forecast uses the fitted parameters
    const double tau = 5.0;

    // snapped horizon date: first trading day on or after forecast date + 30 calendar days
    const long target = dn(h.dates[fit.date_index]) + 30;
    std::size_t ih = 0;
    while (dn(h.dates[ih]) < target) ++ih;
    const long double hy = static_cast<long double>(dn(h.dates[ih]) - dn(h.dates[fit.date_index])) / 365.0L;
    const auto& c0 = h.curves[fit.date_index];
    const auto& ch = h.curves[ih];

    // state covariance at h and the exact normal law of the zero yield
    const long double a = p.a, b = p.b, s = p.sigma, e = p.eta, rho = p.rho;
    const long double vxx = s * s * (1.0L - expl(-2.0L * a * hy)) / (2.0L * a);
    const long double vyy = e * e * (1.0L - expl(-2.0L * b * hy)) / (2.0L * b);
    const long double vxy = rho * s * e * (1.0L - expl(-(a + b) * hy)) / (a + b);
    const long double ba = (1.0L - expl(-a * tau)) / a, bb = (1.0L - expl(-b * tau)) / b;
    const long double sd = sqrtl(ba * ba * vxx + bb * bb * vyy + 2.0L * ba * bb * vxy) / tau;
    // RN mean = forward yield + convexity; NoDrift mean = today's zero yield at the same tenor
    const long double T = hy + tau;
    const long double forward = -(logl(c0.df(static_cast<double>(T))) - logl(c0.df(static_cast<double>(hy)))) / tau;
    const long double convexity = -0.5L * (v_hand(p, tau) - v_hand(p, T) + v_hand(p, hy)) / tau;
    const long double rn_mean = forward + convexity;
    const long double nd_mean = -logl(c0.df(tau)) / tau;
    const long double realised = -logl(ch.df(tau)) / tau;
    ASSERT_GT(std::abs(static_cast<double>(rn_mean - nd_mean)), 1e-6); // the two variants really differ here

    int seen = 0;
    for (const auto& row : r.pits) {
        if (row.forecast_index != fi) continue;
        ++seen;
        EXPECT_EQ(row.subject, "zero_5y");
        EXPECT_EQ(row.horizon_date, h.dates[ih]);
        EXPECT_NEAR(row.horizon_years, static_cast<double>(hy), 1e-14);
        EXPECT_NEAR(row.realised, static_cast<double>(realised), 1e-14);
        const long double mean = row.variant == DriftVariant::RnDrift ? rn_mean : nd_mean;
        const long double z = (realised - mean) / sd;
        const double pit_hand = static_cast<double>(0.5L * erfcl(-z / sqrtl(2.0L)));
        EXPECT_NEAR(row.pit, pit_hand, 1e-9) << to_string(row.variant);
        // the library's own forecast agrees with the hand mean and s.d.
        const model::G2pp model(c0, p);
        const auto f = zero_yield_forecast(model, row.variant, static_cast<double>(hy), tau);
        EXPECT_NEAR(f.mean, static_cast<double>(mean), 1e-9) << to_string(row.variant);
        EXPECT_NEAR(f.sd, static_cast<double>(sd), 1e-9 * static_cast<double>(sd) + 1e-12) << to_string(row.variant);
    }
    EXPECT_EQ(seen, 2); // one row per variant
}
