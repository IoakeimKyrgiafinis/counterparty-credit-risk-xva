#pragma once
// Dated discount curves for the point-in-time backtest. One curve per trading day, bootstrapped from
// the US Treasury par row with curve::bootstrap_par_curve (the same bootstrap as
// market::load_treasury_zero_history), or built from a zero-yield grid for synthetic histories.
#include "ccr/curve/discount_curve.hpp"
#include "ccr/market/dates.hpp"
#include "ccr/market/treasury_history.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace ccr::backtest {

struct CurveHistory {
    std::vector<market::CivilDate> dates;   // strictly ascending trading days present in the data
    std::vector<curve::DiscountCurve> curves; // curves[i]: P(date_i, date_i + t), t in ACT/365F years
    std::size_t rows_in_window{};           // CSV rows with from <= date <= to (loader only)
    std::size_t rows_skipped{};             // of those: longest quoted tenor too short / bootstrap failed

    [[nodiscard]] std::size_t size() const noexcept { return dates.size(); }

    // Continuously compounded zero yields -ln P(t) / t of every curve at the tenors (years, > 0).
    [[nodiscard]] market::ZeroYieldHistory zero_yields(const std::vector<double>& tenors) const;

    // Index of the first trading day on or after `d`, or size() when `d` is after the last date.
    [[nodiscard]] std::size_t first_on_or_after(const market::CivilDate& d) const;

    // Synthetic constructor: yields[day][k] is the zero yield at grid_tenors[k] (years, strictly
    // increasing, > 0) on dates[day]; each day's curve is DiscountCurve::from_zero_rates on the grid.
    // Throws std::invalid_argument on a size mismatch, dates not strictly ascending, a bad grid, or a
    // curve the DiscountCurve rejects (negative zero rate; the message names the day).
    [[nodiscard]] static CurveHistory from_zero_yields(const std::vector<market::CivilDate>& dates,
                                                       const std::vector<double>& grid_tenors,
                                                       const std::vector<std::vector<double>>& yields);
};

// Reads the merged Treasury par CSV (format of market::load_treasury_zero_history) and keeps every
// row with from <= date <= to whose longest quoted tenor is at least `min_longest_tenor` and whose
// bootstrap succeeds (others are counted in rows_skipped; weekends and holidays are simply absent
// from the file). Missing tenors (empty cells) are left out of the bootstrap. Same error contract as
// the market loader: std::invalid_argument naming the file and line.
[[nodiscard]] CurveHistory load_curve_history(const std::string& path, const market::CivilDate& from,
                                              const market::CivilDate& to, double min_longest_tenor = 10.0);

} // namespace ccr::backtest
