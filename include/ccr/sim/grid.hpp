#pragma once
#include <cstddef>
#include <span>
#include <vector>

namespace ccr::sim {

// Two times closer than this (in years) are the same time: used for grid merging, for matching a
// cash-flow / reset time to a grid point and for dropping degenerate stub periods.
inline constexpr double kTimeTol = 1e-10;

// Simulation grid with the exposure dates marked on it.
struct SimGrid {
    std::vector<double> times;                    // sorted, unique (tolerance kTimeTol), times[0] == 0
    std::vector<char> is_exposure;                // per grid point: 1 if the MtM cube is stored there
    std::vector<std::size_t> exposure_grid_index; // grid indices of the exposure points, ascending (= cube dates)
    std::vector<std::size_t> request_to_grid;     // for each requested exposure date (input order): its grid index

    [[nodiscard]] std::size_t size() const noexcept { return times.size(); }
    [[nodiscard]] std::size_t n_exposure() const noexcept { return exposure_grid_index.size(); }
    // Time of the d-th exposure point.
    [[nodiscard]] double exposure_time(std::size_t d) const { return times[exposure_grid_index[d]]; }
};

// Default exposure dates, in ACT/365F years: 0, then weekly (k/52) to 3 months, monthly (k/12) to
// 1 year, quarterly (k/4) after, truncated at last_date, which is always the final date. Time 0
// is included so the profile starts at V(0). Throws std::invalid_argument if last_date <= 0.
[[nodiscard]] std::vector<double> default_exposure_dates(double last_date);

// Merge exposure dates, trade-required times (resets, expiries) and caller-supplied extra times
// (e.g. date - MPoR for Phase 4) with the origin 0 into one sorted grid. Points within kTimeTol
// are merged (the earliest of a cluster is kept; a cluster is an exposure point if any member is).
// Every time must be finite and >= 0, else std::invalid_argument. Time 0 is a grid point but an
// exposure point only if it was requested.
[[nodiscard]] SimGrid build_grid(std::span<const double> exposure_dates, std::span<const double> trade_times,
                                 std::span<const double> extra_times = {});

} // namespace ccr::sim
