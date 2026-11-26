#pragma once
#include "ccr/curve/discount_curve.hpp"
#include "ccr/market/dates.hpp"

#include <string>
#include <vector>

namespace ccr::market {

// Eris Futures end-of-day SOFR discount factors (Eris_<yyyymmdd>_EOD_DiscountFactors_SOFR.csv).
// The file is a daily grid of P(0, d) starting at the valuation date (first row, DF = 1).
// times are ACT/365F year fractions from valuation_date, strictly increasing and > 0 (the t = 0
// row is dropped); dfs are the file's discount factors.
struct ErisCurve {
    CivilDate valuation_date;
    std::vector<double> times;
    std::vector<double> dfs;

    // Log-linear discount curve through the grid. Throws std::invalid_argument (from
    // DiscountCurve) if a DF exceeds 1, i.e. the file implies a negative zero rate.
    [[nodiscard]] curve::DiscountCurve curve() const { return curve::DiscountCurve(times, dfs); }
};

// Read an Eris EOD discount factor file. Columns are located by header name ("Date",
// "DiscountFactor"; dates are MM/DD/YYYY, other columns are ignored). Blank lines are skipped;
// comment lines are not supported (the real files have none). Throws std::invalid_argument naming
// the file and line for: unreadable file, missing header column, bad date or DF, DF <= 0, dates
// not strictly increasing, first row not DF = 1; and naming the file if no rows follow the first.
[[nodiscard]] ErisCurve load_eris_discount_factors(const std::string& path);

} // namespace ccr::market
