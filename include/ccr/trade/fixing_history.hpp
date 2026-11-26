#pragma once
#include <map>
#include <optional>
#include <string>

namespace ccr::trade {

// Past floating-rate fixings of seasoned trades: (trade id, reset time) -> simple rate.
// Reset times are year fractions from the valuation date (negative for resets in the past) and
// are matched with a tolerance of 1e-10 y (sim::kTimeTol). A reset at exactly 0 needs no history:
// the pricer takes the time-0 curve forward.
class FixingHistory {
public:
    // Adds or overwrites a fixing. Throws std::invalid_argument if reset_time or rate is not finite.
    void add(const std::string& trade_id, double reset_time, double rate);

    [[nodiscard]] std::optional<double> find(const std::string& trade_id, double reset_time) const;

    // Throws std::invalid_argument naming the trade and the reset time if the fixing is missing.
    [[nodiscard]] double get(const std::string& trade_id, double reset_time) const;

    [[nodiscard]] bool empty() const noexcept { return fixings_.empty(); }

private:
    std::map<std::string, std::map<double, double>> fixings_;
};

} // namespace ccr::trade
