#pragma once
#include "ccr/collateral/csa.hpp"
#include "ccr/exposure/mtm_cube.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace ccr::collateral {

// Classical: the collateral that protects the exposure at t is the balance agreed at the last margin date
// <= t - L (no margin flows during the lag, trade flows are paid). Instantaneous: L = 0, C(t) from V(t),
// the "no margin period of risk" comparison.
enum class CollateralModel { Classical, Instantaneous };

struct CollateralOptions {
    CollateralModel model{CollateralModel::Classical};
    int n_threads{0}; // 0 -> OpenMP default; the result never depends on it (each path is one thread's work)
};

// Effective lag L = mpor_years + max(margin_frequency_years - 1 business day, 0) (Basel: MPoR plus the
// remargining period minus one day); 0 for CollateralModel::Instantaneous.
[[nodiscard]] double effective_lag(const Csa& csa, CollateralModel model = CollateralModel::Classical);

// Credit support target for net value v (Gregory's formulation), before MTA and rounding:
//   max(v - threshold_cpty, 0) - (two_way ? max(-v - threshold_own, 0) : 0).
[[nodiscard]] double credit_support_target(const Csa& csa, double v);

// Variation-margin balance after the margin call at a margin date with net value v, given the previous
// balance c_prev. With delta = target(v) - c_prev: if delta != 0 and |delta| >= mta, delta is rounded to the
// nearest multiple of `rounding` (ties away from zero; rounding == 0: no rounding, the balance is then exactly
// the target) and, if the rounded delta != 0, the balance becomes c_prev + rounded delta; otherwise it stays
// c_prev. Rounding acts on the transfer, never on the balance. The independent amount is not part of this.
[[nodiscard]] double updated_balance(const Csa& csa, double c_prev, double v);

// Margin dates of a CSA for the reporting dates E (sorted, finite, >= 0): E united with {max(t - L, 0)}, sorted,
// points closer than sim::kTimeTol merged (the earliest is kept). L = effective_lag(csa, model).
// Throws std::invalid_argument on an invalid CSA or reporting dates.
[[nodiscard]] std::vector<double> margin_dates(const Csa& csa, std::span<const double> reporting_dates,
                                               CollateralModel model = CollateralModel::Classical);

// Offset eps (years) of the spike bracket of collateral_report_dates: far above sim::kTimeTol (1e-10) so the
// dates are distinct grid points, far below any step (~30 s of a year) so the weights are unaffected.
inline constexpr double kSpikeBracketEps = 1e-6;

// Cash-flow spikes and why reporting dates should be bracketed. In the classical model the collateral that
// protects date t is the balance of t - L, while trade flows paid in (t - L, t] are already gone from V(t).
// For a payment at time p, X(t) = V(t) - C(t - L) therefore carries the paid cash for t in [p, p + L): the
// collateralised EE jumps (we net-pay) or dips (we net-receive) by roughly the net coupon for a window of width L after every payment date
// (Andersen-Pykhtin-Sokol), and falls back to the usual sqrt(L) level at p + L. The effect is real, but a
// grid that samples the spike at p and the next date a quarter later gives the spike the weight of the whole
// preceding gap in the right-endpoint EPE / EEPE (time_weighted_average). collateral_report_dates therefore
// adds {p - eps, p, p + L - eps, p + L} around every payment p: under the right-endpoint rule EE(p + L - eps)
// is weighted by (p, p + L - eps], the spike window up to eps, and EE(p + L) (back at the usual level) by eps.
// A payment at the EPE horizon H = p then contributes only eps of spike inside the horizon, as it should.
// The date p itself (D12b, extended in Phase 5) makes the step "holds on [p, p + L)" a bracketed step for the
// midpoint rule of the XVA integrals too: EE(p - eps) is the level before the spike, EE(p) the first value of the
// spike and EE(p + L - eps) its last, so both rules weight the jump by L (up to O(eps)).
//
// Reporting dates for a portfolio with CSAs: base_dates united with {T - eps, T, T + L - eps, T + L} for every
// time T in Trade::zcb_times() of the trades of each netting set that has a CSA (L = effective_lag of that
// set's CSA; zcb_times is a superset of the payment times, which only adds dates). Only points in
// (0, last base date] are kept; the result is sorted and merged at sim::kTimeTol. The dates are shared by all
// sets of the run.
// Pass the result as ReportOptions::report_dates, and collateral_cube_dates of it to the grid builder.
// Throws std::invalid_argument for an invalid CSA or base dates (as margin_dates).
[[nodiscard]] std::vector<double> collateral_report_dates(const exposure::Portfolio& pf,
                                                          std::span<const double> base_dates,
                                                          CollateralModel model = CollateralModel::Classical);

// Dates the MtM cube must hold to collateralise the portfolio: the reporting dates united with the margin
// dates of every netting set that has a CSA (sorted, merged at sim::kTimeTol). Pass the result as the
// exposure dates of exposure::portfolio_grid. Margin dates for the Classical model are a superset of the
// Instantaneous ones, so one grid serves both.
[[nodiscard]] std::vector<double> collateral_cube_dates(const exposure::Portfolio& pf,
                                                        std::span<const double> reporting_dates,
                                                        CollateralModel model = CollateralModel::Classical);

// Index of the cube date equal to t within sim::kTimeTol. Throws std::invalid_argument naming t if there is none.
[[nodiscard]] std::size_t cube_date_index(const exposure::MtmCube& cube, double t);

// Collateralised net values of one netting set on the reporting dates; layout [date][path] (element (d, p) at
// d * n_paths + p).
//   collateral = C_vm used at the reporting date: the balance at the last margin date <= t - L (C_vm(0) when
//                t - L < 0), 0 for a set without CSA;
//   net_values = X(t) = V(t) - C_vm - IA, the quantity whose positive part is the collateralised exposure
//                (X = V for a set without CSA). The independent amount is constant and sits outside C_vm.
struct CollateralisedSet {
    std::vector<double> dates; // reporting dates
    std::size_t n_paths{};
    double lag{};              // effective lag L used
    std::vector<double> collateral;
    std::vector<double> net_values;

    [[nodiscard]] std::size_t n_dates() const noexcept { return dates.size(); }
    [[nodiscard]] std::span<const double> collateral_row(std::size_t d) const {
        return {collateral.data() + d * n_paths, n_paths};
    }
    [[nodiscard]] std::span<const double> net_row(std::size_t d) const {
        return {net_values.data() + d * n_paths, n_paths};
    }
};

// Apply `csa` to netting set `set` of an uncollateralised cube. The margin sequence starts at time 0 with a
// zero balance and runs over margin_dates(csa, reporting_dates) of this set only (so the result never depends
// on another set's CSA); MTA and rounding act at every margin date including the first. Margining on this
// sequence approximates daily margining: between margin dates the balance is held, see the Phase 4 test
// comparing it with a daily run.
// Every margin date and reporting date must be a cube date (within sim::kTimeTol; build the grid with
// collateral_cube_dates), else std::invalid_argument naming the missing time. Also throws for an invalid CSA,
// set out of range, or empty / non-finite / negative / non-increasing reporting dates.
[[nodiscard]] CollateralisedSet apply_csa(const exposure::MtmCube& cube, std::size_t set, const Csa& csa,
                                          std::span<const double> reporting_dates, const CollateralOptions& opts = {});

// Same for the CSA of the portfolio's netting set `set`; a set without CSA gives collateral = 0 and
// net_values = V on the reporting dates (which must still be cube dates).
[[nodiscard]] CollateralisedSet apply_csa(const exposure::Portfolio& pf, const exposure::MtmCube& cube,
                                          std::size_t set, std::span<const double> reporting_dates,
                                          const CollateralOptions& opts = {});

} // namespace ccr::collateral
