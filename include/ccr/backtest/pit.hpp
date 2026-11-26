#pragma once
// Point-in-time (PIT) backtest of the real-world G2++ forecast distributions against Treasury history.
//
// At every forecast date d (every `spacing_days`, snapped to a trading day) the G2++ shape and vol
// parameters are fitted to the daily changes of zero yields at `fit_tenors` over the `lookback_days`
// ending at d inclusive (calib::fit_g2pp_history; no later data is touched), the model is built on
// the curve of date d, and for each horizon h the forecast distribution of
//   * the zero yields at `yield_tenors` (exact bivariate-normal law: no Monte Carlo noise), and
//   * the mark-to-market of at-the-money payer swaps (`swap_tenors`, annual fixed / annual float,
//     single curve, struck at par on the date-d curve; Monte Carlo over (x(h), y(h)); mid-rank PIT
//     (less + equal/2 + 1/2) / (N + 1), strictly inside (0, 1))
// is compared with what happened: u = F(realised value), uniform when the model is right.
//
// Drift variants (state (x, y) is a zero-mean OU pair with the fitted (a, b, sigma, eta, rho), its
// law at h exactly bivariate normal; tau = T - h):
//   RnDrift : P(h, T) = G2pp formula with phi fitted to the date-d curve (risk-neutral forward drift),
//   NoDrift : P(h, T) = P0(tau) exp(-B_a(tau) x - B_b(tau) y), P0 the date-d curve (curve shape unchanged,
//             only the state moves: "martingale in yields").
// Receiver PITs are 1 - payer PITs, so only payers are reported.
//
// Calendar: horizons in calendar days, forecast dates every spacing_days from the first date with a full
// lookback; a date snaps to the first trading day on or after it; the model horizon is the ACT/365F time
// between the two snapped dates; (date, horizon) pairs whose horizon date is beyond the data are dropped.
// Statistics use the non-overlapping subsample of forecast dates with index = 0 mod k,
// k = max(1, ceil(h / spacing)), and every statistic row reports its n.
#include "ccr/backtest/history.hpp"
#include "ccr/backtest/stats.hpp"
#include "ccr/calib/g2pp_historical.hpp"
#include "ccr/model/g2pp.hpp"

#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace ccr::backtest {

enum class DriftVariant { RnDrift, NoDrift };
[[nodiscard]] const char* to_string(DriftVariant v) noexcept; // "rn_drift" / "no_drift"

// Historical-fit options used by the backtest by default: the built-in multi-start of
// calib::fit_g2pp_history plus a few moderate starts (a = 0.15 .. 0.8, rho -0.6 .. -0.9) and one in the high-vol basin (b = 0.18). With the
// built-in starts alone, a few real-data fits end in a worse local minimum on the vol bound (a = 5)
// than a fit inside a tighter box; the extra starts remove those.
[[nodiscard]] calib::HistoricalFitOptions default_backtest_fit_options();

struct BacktestOptions {
    std::vector<int> horizons_days{7, 14, 30, 91, 182, 365}; // 1w 2w 1m 3m 6m 1y
    int spacing_days{28};
    int lookback_days{1096};                    // 3 years
    std::vector<double> fit_tenors{2, 3, 5, 7, 10};
    std::vector<double> yield_tenors{2, 5, 10}; // risk-factor backtest (zero yields); empty = skip
    std::vector<int> swap_tenors{5, 10};        // portfolio backtest (whole years); empty = skip
    std::vector<DriftVariant> variants{DriftVariant::RnDrift, DriftVariant::NoDrift};
    std::size_t n_paths{2000};                  // draws of (x(h), y(h)) for the swap forecast
    std::uint64_t seed{20240607};               // per (forecast date, horizon) seeds derive from this and the date index
    double vol_scale{1.0};                      // multiplies the fitted sigma and eta in the forecast (mis-specification test)
    std::optional<market::CivilDate> first_forecast_date; // earliest nominal forecast date (default: first date with full lookback)
    std::size_t min_test_obs{8};                // fewer non-overlapping observations: statistics are NaN, light = NotTested
    int n_threads{0};                           // OpenMP threads over forecast dates; 0 = default. Results do not depend on it.
    calib::HistoricalFitOptions fit{default_backtest_fit_options()};
};

struct FitRecord {
    market::CivilDate date;                     // snapped forecast date
    std::size_t date_index{};                   // index in CurveHistory
    bool ok{false};                             // false: the fit or model construction threw (message in error); date skipped
    std::string error;
    model::G2ppParams params;                   // as fitted (before vol_scale)
    double rmse_corr{};
    std::size_t n_obs{};
    calib::CalibrationStatus status{calib::CalibrationStatus::MaxIter};
};

struct PitRow {
    DriftVariant variant{};
    std::string subject;                        // "zero_2y", "payer_5y", ...
    int horizon_days{};
    std::size_t forecast_index{};               // index in BacktestResult::forecast_dates
    market::CivilDate forecast_date;
    market::CivilDate horizon_date;
    double horizon_years{};                     // ACT/365F between the two dates
    double realised{};                          // zero yield (decimal) or swap MtM per unit notional
    double pit{};
    bool in_test{};                             // member of the non-overlapping subsample
    bool saturated{};                           // swap PIT: the realised MtM lies outside all Monte Carlo draws (always false for yields)
};

struct StatRow {
    DriftVariant variant{};
    std::string subject;
    int horizon_days{};
    std::size_t n_all{};                        // all PITs of the group
    std::size_t stride{};                       // k(h)
    std::size_t n{};                            // observations used by the statistics (the subsample)
    std::size_t n_saturated{};                  // of those n, rows whose realised value is outside all MC draws (swap rows; 0 for yields)
    TestResult ad, ks, cvm;                     // NaN statistics / p-values when n < min_test_obs
    ExceedanceTest lower, upper;                // u < 0.01 and u > 0.99 vs Binomial(n, 0.01)
    Light light{Light::NotTested};              // from the AD p-value
};

struct BacktestResult {
    std::vector<market::CivilDate> forecast_dates; // snapped, all (before dropping horizons / failed fits)
    std::vector<FitRecord> fits;                   // one per forecast date
    std::vector<PitRow> pits;                      // ordered by variant, subject, horizon, date
    std::vector<StatRow> stats;                    // same grouping
};

// Throws std::invalid_argument on invalid options, or when every forecast date's fit fails (a result with no PITs
// would otherwise look like a clean run). Individual failed fits are recorded in BacktestResult::fits and skipped.
[[nodiscard]] BacktestResult run_backtest(const CurveHistory& history, const BacktestOptions& options = {});

// Traffic-light tally of the tested rows of one variant (subjects whose name starts with `prefix`, "" = all).
struct Score {
    int green{}, amber{}, red{}, not_tested{};
    [[nodiscard]] int value() const noexcept { return amber + 2 * red; } // lower is better
};
[[nodiscard]] Score score(const std::vector<StatRow>& stats, DriftVariant variant, const std::string& prefix = "");

// ---- building blocks, exposed for tests ---------------------------------------------------------

// "1w", "2w", "1m", "3m", "6m", "1y" for 7, 14, 30, 91, 182, 365 days, otherwise "<d>d".
[[nodiscard]] std::string horizon_label(int horizon_days);
// k(h) = max(1, ceil(h / spacing)).
[[nodiscard]] std::size_t horizon_stride(int horizon_days, int spacing_days);
// Indices into the history of the snapped forecast dates (G6): nominal date_0 = max(first date +
// lookback_days, options.first_forecast_date), date_k = date_0 + k * spacing_days, each snapped to the
// first trading day on or after it; dates after the last date are dropped, duplicates collapse.
[[nodiscard]] std::vector<std::size_t> forecast_date_indices(const CurveHistory& history, const BacktestOptions& options);

// Point-in-time fit at history index `index`: uses only rows with date in [date - lookback_days, date]
// of the zero yields at options.fit_tenors. Throws like calib::fit_g2pp_history (fewer than 30 changes ...).
[[nodiscard]] calib::HistoricalFitResult fit_point_in_time(const CurveHistory& history, std::size_t index,
                                                           const BacktestOptions& options);

// Covariance of (x(h), y(h)) of the zero-mean OU pair.
struct StateCov {
    double vxx{}, vyy{}, vxy{};
};
[[nodiscard]] StateCov state_covariance(const model::G2ppParams& p, double h);

// Zero yield z(h, h + tau) = c + (Ba x + Bb y) / tau is exactly normal; returns mean c and std dev.
struct NormalForecast {
    double mean{};
    double sd{};
};
[[nodiscard]] NormalForecast zero_yield_forecast(const model::G2pp& model, DriftVariant variant, double h, double tau);

// Monte Carlo PIT from the rank of the realised value among n draws: `less` draws below it, `equal` tied.
// Mid-rank with the realised value counted as one more sample, u = (less + equal/2 + 1/2) / (n + 1), strictly
// inside (0, 1): a realised value below (above) all n draws gives 0.5/(n+1) (1 - 0.5/(n+1)).
[[nodiscard]] double mc_pit(std::size_t less, std::size_t equal, std::size_t n);

// Par fixed rate of the annual swap of `tenor_years` whole years on the curve.
[[nodiscard]] double par_swap_rate(const curve::DiscountCurve& curve, int tenor_years);
// Payer swap value per unit notional at time h in (0, 1+] given dfs[k] = P(h, t_{i0+k}), t_i = i years,
// i0 = first i with t_i > h (ex-coupon), through i = tenor_years. Fixed leg strike * sum dfs; float leg
// (i0 == 1: first coupon fixed at the forecast date, 1/P0(1) - 1, i.e. dfs[0] / df0_1; i0 > 1: reset at h,
// i.e. 1) minus the final-maturity df. Returns float - fixed.
[[nodiscard]] double payer_swap_value(const std::vector<double>& dfs, int first_remaining, int tenor_years,
                                      double strike, double df0_1);

} // namespace ccr::backtest
