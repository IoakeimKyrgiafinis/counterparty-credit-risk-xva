#include "ccr/trade/schedule.hpp"

#include "ccr/sim/grid.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace ccr::trade {

std::vector<Period> make_schedule(double start, double maturity, int freq) {
    if (!std::isfinite(start)) throw std::invalid_argument("make_schedule: start must be finite.");
    if (!std::isfinite(maturity)) throw std::invalid_argument("make_schedule: maturity must be finite.");
    if (!(maturity > start)) throw std::invalid_argument("make_schedule: maturity must be after start.");
    if (freq < 1) throw std::invalid_argument("make_schedule: frequency must be >= 1 per year.");

    // Boundaries from the back; the front boundary is `start` itself (a stub shorter than the
    // tolerance is absorbed by not emitting its boundary).
    std::vector<double> b{maturity};
    for (int i = 1;; ++i) {
        const double d = maturity - static_cast<double>(i) / static_cast<double>(freq);
        if (!(d > start + sim::kTimeTol)) break;
        b.push_back(d);
    }
    b.push_back(start);
    std::reverse(b.begin(), b.end());

    std::vector<Period> out;
    out.reserve(b.size() - 1);
    for (std::size_t i = 0; i + 1 < b.size(); ++i)
        out.push_back({b[i], b[i + 1], b[i + 1], b[i], b[i + 1] - b[i]});
    return out;
}

} // namespace ccr::trade
