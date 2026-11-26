#include "ccr/sim/grid.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string>

namespace ccr::sim {

std::vector<double> default_exposure_dates(double last_date) {
    if (!(last_date > 0.0) || !std::isfinite(last_date))
        throw std::invalid_argument("default_exposure_dates: last_date must be finite and > 0.");
    std::vector<double> d{0.0};
    auto push = [&](double t) {
        if (t < last_date - kTimeTol) d.push_back(t);
    };
    for (int k = 1; k <= 13; ++k) push(k / 52.0); // weekly to 3 months (13 weeks = 0.25 y)
    for (int k = 4; k <= 12; ++k) push(k / 12.0); // monthly 4m .. 12m (3m is 13/52 already)
    for (int k = 5; k / 4.0 < last_date; ++k) push(k / 4.0);
    d.push_back(last_date);
    return d;
}

SimGrid build_grid(std::span<const double> exposure_dates, std::span<const double> trade_times,
                   std::span<const double> extra_times) {
    struct Item {
        double t;
        bool exposure;
        std::size_t request; // index into exposure_dates for exposure items
    };
    std::vector<Item> items;
    items.reserve(1 + exposure_dates.size() + trade_times.size() + extra_times.size());
    items.push_back({0.0, false, 0});
    auto check = [](double t, const char* what) {
        if (!std::isfinite(t) || t < 0.0)
            throw std::invalid_argument(std::string("build_grid: ") + what + " must be finite and >= 0.");
    };
    for (std::size_t i = 0; i < exposure_dates.size(); ++i) {
        check(exposure_dates[i], "exposure date");
        items.push_back({exposure_dates[i], true, i});
    }
    for (double t : trade_times) {
        check(t, "trade-required time");
        items.push_back({t, false, 0});
    }
    for (double t : extra_times) {
        check(t, "extra time");
        items.push_back({t, false, 0});
    }
    std::stable_sort(items.begin(), items.end(), [](const Item& a, const Item& b) { return a.t < b.t; });

    SimGrid g;
    g.request_to_grid.assign(exposure_dates.size(), 0);
    for (const auto& it : items) {
        // A cluster is anchored at its first (smallest) member: no chaining drift.
        if (g.times.empty() || it.t - g.times.back() > kTimeTol) {
            g.times.push_back(it.t);
            g.is_exposure.push_back(0);
        }
        const std::size_t idx = g.times.size() - 1;
        if (it.exposure) {
            g.is_exposure[idx] = 1;
            g.request_to_grid[it.request] = idx;
        }
    }
    for (std::size_t k = 0; k < g.times.size(); ++k)
        if (g.is_exposure[k]) g.exposure_grid_index.push_back(k);
    return g;
}

} // namespace ccr::sim
