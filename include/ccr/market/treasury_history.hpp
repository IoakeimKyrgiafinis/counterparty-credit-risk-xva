#pragma once
#include "ccr/market/dates.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace ccr::market {

// Daily continuously compounded zero yields (decimal) at fixed tenors (years).
struct ZeroYieldHistory {
    std::vector<CivilDate> dates;               // ascending
    std::vector<double> tenors;                 // the requested tenors
    std::vector<std::vector<double>> yields;    // [day][tenor]
    std::size_t rows_in_window{};               // rows of the CSV inside [from, to]
    std::size_t rows_skipped{};                 // of those: tenor coverage too short or bootstrap failed
};

// Reads the merged US Treasury par yield CSV written by python/treasury_history.py
// (header `date,1M,2M,3M,4M,6M,1Y,2Y,3Y,5Y,7Y,10Y,20Y,30Y`, ISO dates, percent, empty = missing).
// For every row with from <= date <= to: bootstraps the available par yields with
// curve::bootstrap_par_curve (bills < 1y money-market, semi-annual coupons >= 1y) and stores the
// zero yield -ln P(T) / T at each requested tenor. A row is skipped (counted) when its longest
// quoted tenor is shorter than the longest requested tenor, or when the bootstrap throws (e.g. a
// negative bill yield). Columns may appear in any order; unknown columns are ignored.
// Throws std::invalid_argument on a missing file, no `date` column, a malformed number or date
// (message names the file and line), or empty / non-positive tenors.
[[nodiscard]] ZeroYieldHistory load_treasury_zero_history(const std::string& path, const std::vector<double>& tenors,
                                                          const CivilDate& from, const CivilDate& to);

} // namespace ccr::market
