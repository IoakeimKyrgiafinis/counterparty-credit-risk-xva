#pragma once
#include "ccr/model/g2pp.hpp"
#include "ccr/trade/interest_rate_swap.hpp"
#include "ccr/trade/trade.hpp"

#include <array>
#include <cstddef>
#include <string>
#include <vector>

namespace ccr::trade {

// Physically settled European swaption on a fixed-vs-float swap, valued under G2++ on every path.
//
// The underlying InterestRateSwap gives the notional, the fixed rate K, the schedules and the
// direction: payer_fixed == true is a PAYER swaption (the holder pays fixed), false a receiver
// swaption. `long_position` is the side of the option holder: long = the option buyer, short = the
// writer. Requirements (std::invalid_argument naming the input otherwise): expiry finite and > 0
// (seasoned swaptions, expiry <= 0, are out of scope), the underlying's fixed and floating legs
// both start exactly at the expiry (1e-10), float_spread == 0 and fixed_rate >= 0 (so the Phase 1
// closed form G2pp::swaption applies: its floating leg is at par at expiry).
//
// Value in time-t money, to the position (long: +, short: -):
//   t < expiry:   +/- N * G2pp::swaption(t, x, y, spec)         (conditional G2++ price, below)
//   t == expiry:  +/- max(S, 0)       S = underlying swap value to the holder on the path
//   t > expiry:   +/- (exercised ? S_t : 0),   S_t the underlying swap's value (InterestRateSwap
//                 valuation and fixing logic, ex-coupon convention included), exercised being the
//                 per-path flag fixed at the expiry grid point: S(expiry) > 0.
// The trade is worth 0 at and after the underlying's maturity (last_date()). The long and short
// values are exact negatives of each other. Exercised paths carry the underlying's cash flows
// after the expiry, none before; the cash flows are the underlying swap's, paid by/to the holder.
// The expiry is a required grid point (as are the underlying's resets). State: n_paths exercise
// flags (0/1), one "decided" marker, then the underlying swap's state (n_paths + 2).
//
// Pre-expiry interpolation table. G2pp::swaption costs ~50-200 us per call, so each (exposure
// date before the expiry, trade) gets a table of the unit-notional price over (x, y), built once
// per run in prepare() (the pricer is block-major, so a table built inside value() would be rebuilt
// for every block of paths):
//   * Range: [min, max] of x_k and of y_k over ALL simulated paths of the scenario set, padded by
//     1% of the range on each side (minimum half-width 1e-6 so that the degenerate date 0 works).
//     Every path of the run lies inside, so no extrapolation is ever needed (a path outside, e.g.
//     from a foreign context, falls back to the direct formula).
//   * Interpolant: tensor-product Chebyshev polynomial of degree < n in each variable (nodes are
//     the Chebyshev points of the first kind; coefficients by the discrete cosine transform;
//     evaluation by the three-term recurrence, O(n^2) per path). Exponentially convergent for the
//     analytic price surface.
//   * Node count: n is the first of kTableNodeCounts = {12, 16, 24, 32, 48, 64, 96, 128} (with
//     n^2 <= number of paths, i.e. the build costs no more than evaluating every path directly)
//     whose max abs error against the direct formula at 576 off-node check points (24 x 24 lattice,
//     checked first on an 8 x 8 subset, and in full unless the Chebyshev coefficients of the last
//     three degrees are all < 1e-7; scaled
//     coordinates cos(pi (a + 0.37) / 24) in each variable) is <= kBuildCheckTol = 2e-6 per unit
//     notional (a 5x margin below the target kTableTol = 1e-5, since the max over all points can
//     exceed the max over the 576 check points). If no n qualifies (very close to the expiry the
//     price has a kink the polynomial cannot follow; or very few paths) the date is priced
//     directly path by path: exact, and never slower than the table would be.
//     Nodes (and check points) are independent direct evaluations spread over OpenMP threads, so
//     the table is identical for any thread count.
//   * Measured accuracy (tests/test_trade_swaption.cpp, TableMatchesDirectFormula: 5,000 paths,
//     typical G2++ parameters, 1y expiry on a 6y swap struck at the forward rate, max abs error per
//     unit notional over 400 random points of each box vs the direct formula at quad_tol 1e-11):
//       t = 0.25: n = 12, 6.5e-7;  0.50: n = 24, 1.2e-8;  0.75: n = 24, 4.8e-6;  0.90: n = 48, 6.7e-7;
//       0.97 (3 weeks before expiry): direct evaluation (no n with n^2 <= 5000 meets the bound).
//     i.e. <= 1e-5 * notional everywhere (asserted in the test). Build time per (date, trade) was
//     3-14 ms on 16 threads (n^2 = 144..2304 direct evaluations of ~45 us each, plus 576 check points).
class EuropeanSwaption final : public Trade {
public:
    // Target absolute error of the table per unit notional, and the stricter threshold used for
    // the build-time check.
    static constexpr double kTableTol = 1e-5;
    static constexpr double kBuildCheckTol = 2e-6;
    static constexpr std::array<int, 8> kTableNodeCounts{12, 16, 24, 32, 48, 64, 96, 128};
    // Absolute quadrature tolerance (per unit notional) passed to G2pp::swaption for nodes and for
    // directly priced dates.
    static constexpr double kQuadTol = 1e-9;

    // The table of one (date, trade).
    struct DateTable {
        bool valid{false};  // a table or a direct evaluation was prepared for this grid point
        bool direct{false}; // no table met the bound: value() calls G2pp::swaption per path
        int n{0};           // nodes per dimension (0 if direct)
        double xmid{0}, xhalf{1}, ymid{0}, yhalf{1}; // box [mid - half, mid + half]
        std::vector<double> coef;   // n * n Chebyshev coefficients, index a * n + b (a in x, b in y)
        double max_check_error{0};  // of the accepted (or, if direct, the last tried) table, per unit notional
        double build_seconds{0};    // wall time of the whole selection for this date
        // Table price per unit notional at scaled coordinates sx, sy in [-1, 1].
        [[nodiscard]] double eval_scaled(double sx, double sy) const;
        // Same at model coordinates; NaN if (x, y) is outside the box (never for simulated paths).
        [[nodiscard]] double eval(double x, double y) const;
    };
    // What prepare() returns: one entry per grid point (valid only at exposure points before the expiry).
    struct Tables {
        std::vector<DateTable> by_date;
        double build_seconds{0};
    };

    // underlying: see the class comment for what is required of it. Throws std::invalid_argument.
    EuropeanSwaption(std::string trade_id, std::string netting_set_id, InterestRateSwap underlying, double expiry,
                     bool long_position);

    [[nodiscard]] const InterestRateSwap& underlying() const noexcept { return underlying_; }
    [[nodiscard]] double expiry() const noexcept { return expiry_; }
    [[nodiscard]] bool is_long() const noexcept { return long_; }
    [[nodiscard]] bool is_payer() const noexcept { return underlying_.spec().payer_fixed; }
    // The Phase 1 specification of the underlying fixed leg (with the swap's notional).
    [[nodiscard]] const model::SwaptionSpec& swaption_spec() const noexcept { return spec_; }

    [[nodiscard]] double last_date() const override { return underlying_.last_date(); }
    void required_times(double horizon, std::vector<double>& out) const override;
    void zcb_times(std::vector<double>& out) const override;
    // The underlying's resets, plus everything the underlying's value reads at the expiry (the
    // exercise decision is taken inside advance() when the expiry is not an exposure date).
    void zcb_requests(std::vector<ZcbRequest>& out) const override;
    [[nodiscard]] std::size_t state_size(std::size_t n_paths) const override {
        return n_paths + 1 + underlying_.state_size(n_paths);
    }
    [[nodiscard]] std::shared_ptr<const void> prepare(const PricingContext& full_ctx,
                                                      std::span<const char> is_exposure) const override;
    void advance(const PricingContext& ctx, std::span<double> state, std::size_t k, const void* prepared) const override;
    void value(const PricingContext& ctx, std::span<double> state, std::size_t k, const void* prepared,
               std::span<double> out) const override;

private:
    // Underlying value into out on a date at or after the expiry; fixes the exercise flags at the
    // expiry and turns out into the swaption value of the position.
    void value_from_expiry(const PricingContext& ctx, std::span<double> state, std::size_t k,
                           std::span<double> out) const;

    InterestRateSwap underlying_;
    double expiry_;
    bool long_;
    model::SwaptionSpec spec_;      // notional = the swap's
    model::SwaptionSpec unit_spec_; // notional = 1 (tables are per unit notional)
};

} // namespace ccr::trade
