#pragma once
#include "ccr/trade/schedule.hpp"
#include "ccr/trade/trade.hpp"

#include <string>
#include <vector>

namespace ccr::trade {

struct SwapSpec {
    std::string trade_id;
    std::string netting_set_id;
    double notional{1.0};   // > 0; the direction is given by payer_fixed
    bool payer_fixed{true}; // true: pay fixed / receive float; false: receive fixed / pay float
    double fixed_rate{0.0}; // annual-style simple rate: the fixed coupon is notional * rate * yf
    double start{0.0};      // effective date, years from valuation: > 0 forward-starting, < 0 seasoned
    double maturity{1.0};   // > 0 and > start
    int fixed_freq{1};      // fixed periods per year
    int float_freq{4};      // floating periods per year
    double float_spread{0.0}; // added to the simple forward rate of every floating period
};

// Single-curve fixed-vs-float interest rate swap, valued under G2++ on every path.
//
// Floating period [s, e] (yf = e - s) with spread z, value to the *receiver of float* at t:
//   t <= s (unfixed):  N [ (P(t,s) - P(t,e)) + z yf P(t,e) ]
//   s < t < e (fixed): N (L + z) yf P(t,e),  L = (1 / P(s,e | x_s, y_s) - 1) / yf  fixed on the path at s
// Fixed coupon: N K yf P(t, pay). The holder's value is  sign * (float leg - fixed leg)  with
// sign = +1 for the payer of fixed. Values are in time-t money (not discounted to 0).
//
// Conventions
//  * Ex-coupon: a cash flow with |pay - t| <= 1e-10 (sim::kTimeTol) is excluded from V(t); the
//    swap is worth exactly 0 at and after maturity. Phase 4 relies on this: the coupon paid on an
//    exposure date is not part of that date's exposure.
//  * Fixings: every reset time in (0, horizon] is a required grid point (required_times()); when
//    the pricer reaches that grid index it stores L for every path in the trade's state (only the
//    fixing of the period currently accruing is kept, as periods are contiguous). A reset at
//    exactly 0 (|s| <= 1e-10) uses the time-0 curve forward, so needs no history (it is computed
//    at grid index 0 from P(0, e | 0, 0) = P(0, e)). A reset before 0 (seasoned) is looked up in
//    the FixingHistory at the first date; a missing fixing throws std::invalid_argument naming
//    the trade and the reset time.
//  * A float period is "alive" until its payment; at a date t = s exactly the period is treated as
//    unfixed (P(t, s) = 1 gives the same number) and the fixing is stored.
//  * Pricing is vectorised over paths in chunks of PricingContext::kChunk paths, OpenMP over
//    chunks; per-path results do not depend on the thread count.
class InterestRateSwap final : public Trade {
public:
    // Throws std::invalid_argument for non-finite or out-of-range inputs.
    explicit InterestRateSwap(SwapSpec spec);

    [[nodiscard]] const SwapSpec& spec() const noexcept { return spec_; }
    [[nodiscard]] const std::vector<Period>& fixed_periods() const noexcept { return fixed_; }
    [[nodiscard]] const std::vector<Period>& float_periods() const noexcept { return float_; }

    [[nodiscard]] double last_date() const override { return spec_.maturity; }
    void required_times(double horizon, std::vector<double>& out) const override;
    void zcb_times(std::vector<double>& out) const override;
    // advance() reads P(s, e) at every reset s (the fixing, e = the period's payment).
    void zcb_requests(std::vector<ZcbRequest>& out) const override;
    // The pairs value() at time t reads (for a wrapper that values the swap inside its advance()).
    void value_zcb_requests(double t, std::vector<ZcbRequest>& out) const;
    // state: n_paths fixings of the accruing float period, then [valid flag, its reset time].
    [[nodiscard]] std::size_t state_size(std::size_t n_paths) const override { return n_paths + 2; }
    // `prepared` is unused (nullptr).
    void advance(const PricingContext& ctx, std::span<double> state, std::size_t k, const void* prepared) const override;
    void value(const PricingContext& ctx, std::span<double> state, std::size_t k, const void* prepared,
               std::span<double> out) const override;

private:
    SwapSpec spec_;
    std::vector<Period> fixed_;
    std::vector<Period> float_;
};

} // namespace ccr::trade
