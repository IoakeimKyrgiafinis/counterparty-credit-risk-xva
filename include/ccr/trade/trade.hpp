#pragma once
#include "ccr/trade/pricing_context.hpp"

#include <cstddef>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace ccr::trade {

// A trade that can be valued on every date and path of a ScenarioSet.
//
// Conventions every implementation must follow (Phases 3-5 depend on them):
//  * Values are in time-t money (NOT discounted to 0), to the trade holder. The cube stores them
//    undiscounted; discounting uses ScenarioSet::disc_at.
//  * Ex-coupon: a cash flow paid at a time within sim::kTimeTol of the valuation time t_k is
//    EXCLUDED from V(t_k) (it has just been paid). A trade is worth 0 at and after last_date().
//  * Pricing is re-entrant: value()/advance() are const and keep no state in the trade object.
//    Anything that must survive between dates (e.g. fixings stored when a reset date is passed)
//    lives in the `state` span, which the pricer allocates per trade and per run
//    (state_size(n_paths) doubles, zero-initialised).
//  * Dates are visited in increasing grid order 0, 1, 2, ...: for every grid index k below
//    last_date the pricer calls exactly one of advance() (non-exposure point) or value()
//    (exposure point); value() must itself perform whatever advance() would do for k.
//  * Coefficient cache: PricingContext holds P(t, T) coefficients for every cash-flow time T at the
//    exposure dates (where value() runs), but at other grid points only the pairs declared by
//    zcb_requests(); see pricing_context.hpp.
//  * Run-wide precomputation: the pricer works block-major (blocks of PricingContext::kChunk paths,
//    each priced independently), so anything that depends on ALL paths or is expensive to rebuild
//    per block (e.g. an interpolation table spanning the whole scenario set) is built once per run
//    and trade by prepare(), which sees the full context (path_offset() == 0, all paths) and the
//    grid's exposure flags, before any block is priced. Its result (nullptr if the trade needs
//    nothing) is kept alive by the pricer and handed, read-only, as `prepared` to every
//    advance()/value() call of that trade in that run; it must be safe to read from several threads.
//    prepare() may throw (it runs before the parallel region) and may use OpenMP itself, but the
//    result must not depend on the thread count.
class Trade {
public:
    Trade(std::string trade_id, std::string netting_set_id)
        : trade_id_(std::move(trade_id)), netting_set_id_(std::move(netting_set_id)) {}
    virtual ~Trade() = default;

    [[nodiscard]] const std::string& trade_id() const noexcept { return trade_id_; }
    [[nodiscard]] const std::string& netting_set_id() const noexcept { return netting_set_id_; }

    // Time of the last cash flow (or the last date the trade can have value).
    [[nodiscard]] virtual double last_date() const = 0;

    // Append the times in (0, horizon] that must be grid points (floating resets, option expiries).
    virtual void required_times(double horizon, std::vector<double>& out) const = 0;

    // Append every time T for which value() or advance() asks the context for P(t, T | x, y), t <= T.
    virtual void zcb_times(std::vector<double>& out) const = 0;

    // Append every (grid time t, maturity T) pair for which advance() reads P(t, T | x, y) from the
    // context at a grid point that may NOT be an exposure date (an advance() that values something,
    // e.g. a swaption exercising at its expiry, must list everything that valuation reads). T must
    // be covered by zcb_times(). Pairs at exposure dates are redundant (those hold full rows);
    // pairs whose t is not a grid point are ignored. Reading an undeclared pair at a non-exposure
    // date throws std::logic_error. Default: none.
    virtual void zcb_requests(std::vector<ZcbRequest>& out) const { (void)out; }

    // Doubles of per-run state this trade needs (zero-initialised by the pricer).
    [[nodiscard]] virtual std::size_t state_size(std::size_t n_paths) const { (void)n_paths; return 0; }

    // Build the run-wide data described above. full_ctx covers every path of the scenario set;
    // is_exposure[k] != 0 marks the grid points at which value() will be called (size n_dates, or
    // empty meaning every point).
    [[nodiscard]] virtual std::shared_ptr<const void> prepare(const PricingContext& full_ctx,
                                                              std::span<const char> is_exposure) const {
        (void)full_ctx; (void)is_exposure;
        return nullptr;
    }

    // Update the state for grid index k without producing a value. `prepared` is what prepare()
    // returned for this run (the trade casts it back to its own type).
    virtual void advance(const PricingContext& ctx, std::span<double> state, std::size_t k,
                         const void* prepared) const {
        (void)ctx; (void)state; (void)k; (void)prepared;
    }

    // Value at grid index k for all ctx.n_paths() paths, written to out (size n_paths).
    // May throw std::invalid_argument (e.g. missing fixing); parallel regions are entered only
    // after all such checks.
    virtual void value(const PricingContext& ctx, std::span<double> state, std::size_t k, const void* prepared,
                       std::span<double> out) const = 0;

private:
    std::string trade_id_;
    std::string netting_set_id_;
};

} // namespace ccr::trade
