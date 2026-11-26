#include "ccr/trade/fixing_history.hpp"

#include "ccr/sim/grid.hpp"

#include <cmath>
#include <stdexcept>

namespace ccr::trade {

void FixingHistory::add(const std::string& trade_id, double reset_time, double rate) {
    if (!std::isfinite(reset_time)) throw std::invalid_argument("FixingHistory::add: reset time must be finite.");
    if (!std::isfinite(rate)) throw std::invalid_argument("FixingHistory::add: rate must be finite.");
    auto& m = fixings_[trade_id];
    // Overwrite an existing entry within tolerance rather than keeping two near-equal keys.
    const auto it = m.lower_bound(reset_time - sim::kTimeTol);
    if (it != m.end() && std::abs(it->first - reset_time) <= sim::kTimeTol) {
        it->second = rate;
        return;
    }
    m[reset_time] = rate;
}

std::optional<double> FixingHistory::find(const std::string& trade_id, double reset_time) const {
    const auto t = fixings_.find(trade_id);
    if (t == fixings_.end()) return std::nullopt;
    const auto it = t->second.lower_bound(reset_time - sim::kTimeTol);
    if (it != t->second.end() && std::abs(it->first - reset_time) <= sim::kTimeTol) return it->second;
    return std::nullopt;
}

double FixingHistory::get(const std::string& trade_id, double reset_time) const {
    const auto v = find(trade_id, reset_time);
    if (!v)
        throw std::invalid_argument("FixingHistory: missing fixing for trade '" + trade_id + "' at reset time " +
                                    std::to_string(reset_time) + " y.");
    return *v;
}

} // namespace ccr::trade
