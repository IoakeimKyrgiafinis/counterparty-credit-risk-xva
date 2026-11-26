#pragma once
#include "ccr/collateral/csa.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/sim/grid.hpp"
#include "ccr/trade/fixing_history.hpp"
#include "ccr/trade/trade.hpp"

#include <cstddef>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace ccr::exposure {

struct NettingSet {
    std::string id;
    std::string counterparty;
    // Variation-margin CSA of the set (Phase 4); absent = uncollateralised. Validated by
    // Portfolio::add_netting_set. The MtM cube itself is always uncollateralised.
    std::optional<collateral::Csa> csa{};
};

// Trades grouped into netting sets. Trade ids must be unique (fixings are keyed by trade id);
// every trade's netting_set_id must name a netting set added before the trade.
class Portfolio {
public:
    // Throws std::invalid_argument on an empty or duplicate id or an invalid CSA (collateral::validate_csa).
    void add_netting_set(NettingSet ns);
    // Throws std::invalid_argument for a null trade, a duplicate trade id or an unknown netting set.
    void add_trade(std::shared_ptr<const trade::Trade> t);

    [[nodiscard]] const std::vector<NettingSet>& netting_sets() const noexcept { return sets_; }
    [[nodiscard]] const std::vector<std::shared_ptr<const trade::Trade>>& trades() const noexcept { return trades_; }
    // Index into netting_sets() of the netting set of trade i.
    [[nodiscard]] std::size_t netting_set_of(std::size_t trade_index) const { return set_of_trade_[trade_index]; }
    // Latest last_date() over the trades (0 if empty).
    [[nodiscard]] double last_date() const noexcept;

private:
    std::vector<NettingSet> sets_;
    std::vector<std::shared_ptr<const trade::Trade>> trades_;
    std::vector<std::size_t> set_of_trade_;
};

// Grid for a portfolio: exposure dates (default_exposure_dates(portfolio.last_date()) if empty)
// plus every time the trades require (resets inside the horizon, expiries) plus extra_times.
// The horizon passed to Trade::required_times is the latest of the portfolio last date, the
// exposure dates and the extra times.
[[nodiscard]] sim::SimGrid portfolio_grid(const Portfolio& pf, std::span<const double> exposure_dates = {},
                                          std::span<const double> extra_times = {});

struct CubeOptions {
    bool per_trade{false}; // also keep the trade-level cube (n_trades x n_dates x n_paths doubles)
    int n_threads{0};      // 0 -> OpenMP default; the result never depends on it
};

// MtM cube of undiscounted values V(t_d) in time-t money, date-major: element (set s, date d,
// path p) at ((s * n_dates + d) * n_paths + p), so one date across all paths is contiguous.
// Dates are the exposure points of the grid. Dates at or after a trade's last_date contribute 0.
// Phase 3 discounts with ScenarioSet::disc_at(grid_index[d], p).
struct MtmCube {
    std::size_t n_sets{}, n_dates{}, n_paths{};
    std::vector<double> dates;            // exposure times (n_dates)
    std::vector<std::size_t> grid_index;  // grid index of each cube date (n_dates)
    std::vector<double> data;             // netting sets
    std::vector<double> trade_data;       // [trade][date][path], only if CubeOptions::per_trade
    std::size_t n_trades{};               // trades in trade_data (0 if not stored)

    // Timing of the last run (seconds), for benchmarking: ZCB coefficients, Trade::prepare of all
    // trades (swaption tables), the block loop.
    double seconds_coeffs{}, seconds_prepare{}, seconds_pricing{};

    [[nodiscard]] std::span<const double> set_row(std::size_t set, std::size_t d) const {
        return {data.data() + (set * n_dates + d) * n_paths, n_paths};
    }
    [[nodiscard]] std::span<const double> trade_row(std::size_t trade, std::size_t d) const {
        return {trade_data.data() + (trade * n_dates + d) * n_paths, n_paths};
    }
};

// Value the whole portfolio on every exposure date and path.
//
// scenarios.grid must equal grid.times (same size, equal within kTimeTol), else
// std::invalid_argument. The paths are split into blocks of PricingContext::kChunk paths priced
// independently with OpenMP (path-wise state, fixings included, never crosses blocks). Within a
// block all grid points are visited in increasing order, trade by trade, each call vectorised
// over the block's paths: an exposure point calls Trade::value, any other point
// Trade::advance (fixings are captured on non-exposure reset dates too). Before the block loop
// every trade's Trade::prepare runs once with the full context and the grid's exposure flags;
// its result is passed to every advance()/value() call of that trade. Trades are accumulated
// into their netting set in portfolio order, so the cube is bit-identical for any thread count
// and a netting-set row equals the sum of its trades' rows exactly (summed in the same order
// starting from 0). The first exception (lowest block) thrown while pricing is rethrown.
// Cash-flow times are deduplicated portfolio-wide and the ZcbCoeffs are computed once per
// (date, cash-flow time).
[[nodiscard]] MtmCube compute_mtm_cube(const Portfolio& pf, const model::G2pp& model,
                                       const sim::ScenarioSet& scenarios, const sim::SimGrid& grid,
                                       const trade::FixingHistory& fixings = {}, const CubeOptions& opts = {});

} // namespace ccr::exposure
