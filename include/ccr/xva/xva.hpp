#pragma once
#include "ccr/collateral/collateral.hpp"
#include "ccr/credit/hazard_curve.hpp"
#include "ccr/curve/discount_curve.hpp"
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/exposure/profiles.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/sim/grid.hpp"
#include "ccr/trade/fixing_history.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace ccr::xva {

// ---- Phase 5: CVA, DVA, bilateral CVA / DVA and funding adjustments --------------------------------------
//
// Conventions (decisions E3 to E8 of the Phase 5 spec).
//
// Integration rule. On the exposure dates t_0 = 0 < t_1 < ... < t_n and for each interval (t_{i-1}, t_i]:
//   Rule::Midpoint (default): the discounted exposure of the interval is (dEE(t_{i-1}) + dEE(t_i)) / 2 (the
//     average of the two end-point values, "exposure at the interval midpoint"); Rule::RightEndpoint: dEE(t_i).
//   The survival probabilities of the *other* party, the funding spread and the joint survival are
//   evaluated at the interval midpoint t_i* = (t_{i-1} + t_i) / 2 under both rules. Intervals before t_0 do not
//   exist (t_0 must be 0); exposure after t_n is ignored, so the grid must reach the last maturity.
// dEE = E[D max(X, 0)], dENE = E[D min(X, 0)], X the (collateralised) net value and D the path discount factor.
//
// Formulas (R_c, R_b recoveries of the counterparty and of the bank itself, S_c, S_b survival, independent
// default times, exposure independent of default: no wrong-way risk):
//   CVA   = (1 - R_c) sum_i dEE*_i        [S_c(t_{i-1}) - S_c(t_i)]
//   DVA   = (1 - R_b) sum_i (-dENE*_i)    [S_b(t_{i-1}) - S_b(t_i)]
//   BCVA  = (1 - R_c) sum_i dEE*_i        [S_c(t_{i-1}) - S_c(t_i)] S_b(t_i*)     (first-to-default)
//   BDVA  = (1 - R_b) sum_i (-dENE*_i)    [S_b(t_{i-1}) - S_b(t_i)] S_c(t_i*)
//   FCA   = sum_i s_f(t_i*) dEE*_i      dt_i S_c(t_i*) S_b(t_i*)     (funding cost: borrow spread on the exposure)
//   FBA   = sum_i s_b(t_i*) (-dENE*_i)  dt_i S_c(t_i*) S_b(t_i*)     (funding benefit: lend spread on the negative one)
// Sign convention: every number above is reported as a positive amount (a cost for CVA, FCA; a benefit for
// DVA, FBA). The adjustment to the risk-free value (P&L sense) is
//     total = -BCVA + BDVA - FCA + FBA,
// but the reported `total` excludes FBA by default (XvaOptions::include_fba == false): with a funding spread
// close to the bank's own credit spread the benefit FBA is the same economic effect as the benefit BDVA
// (the own-default funding benefit), so counting both double counts it. Funding: s_f is the borrow spread,
// s_b the lend spread; by default symmetric (s_b = s_f, XvaOptions::lend unset). An asymmetric choice (s_b < s_f,
// e.g. no benefit for lending at the own spread) is made by setting XvaOptions::lend. Unilateral CVA / DVA are
// reported alongside and do not enter `total`.
//
// Monte Carlo error. Each measure is linear in the discounted exposure profiles, hence a mean over paths of
// per-path contributions. The Phase 3 sampling rule gives the independent units whose means are iid: pair means
// for antithetic pseudo-random paths, replicate means for randomised QMC, the paths themselves otherwise; the
// s.e. is sd(unit contributions) / sqrt(n_units); NaN for a single Sobol sequence (SamplingInfo). Portfolio
// totals and differences between runs (CRN) use the per-unit sums / differences, so correlations are kept.

struct Estimate {
    double value{};
    double se{}; // NaN when unavailable
};

enum class Rule { Midpoint, RightEndpoint };

// Piecewise-constant funding spread (decimal, per year): s_k on (T_{k-1}, T_k], the last spread flat beyond T_m.
struct FundingCurve {
    std::vector<double> tenors{1.0};  // right ends, finite, strictly increasing, > 0
    std::vector<double> spreads{0.0}; // finite, >= 0

    [[nodiscard]] static FundingCurve flat(double spread) { return {{1.0}, {spread}}; }
    [[nodiscard]] double spread(double t) const;
    // Throws std::invalid_argument naming `what` unless the curve is valid.
    void validate(const char* what) const;
};

struct XvaOptions {
    Rule rule{Rule::Midpoint};
    FundingCurve borrow{};              // s_f, FCA (default: no funding spread)
    std::optional<FundingCurve> lend{}; // s_b, FBA (default: the same as borrow, symmetric funding)
    bool include_fba{false};            // add FBA to `total` (see the note above)
    // Keep the per-unit contributions: needed for s.e., totals with s.e. and xva_change. false computes
    // the values from the mean profiles only (s.e. NaN, SetXva::units empty), which is what cs01 uses.
    bool standard_errors{true};
};

// ---- exposure input -------------------------------------------------------------------------------------

// Discounted exposure profiles of one netting set on a date grid, with the per-unit means needed for s.e.
// Layout [date][unit]: element (d, u) at d * n_units + u.
struct DiscountedExposure {
    std::string netting_set_id;
    std::vector<double> dates;            // dates[0] == 0, strictly increasing
    std::size_t n_paths{}, n_units{};
    exposure::SamplingInfo sampling;
    bool se_available{};
    std::vector<double> dee, dene;        // E[D max(X, 0)], E[D min(X, 0)] (<= 0), per date
    std::vector<double> dee_units, dene_units;

    [[nodiscard]] std::size_t n_dates() const noexcept { return dates.size(); }
};

// Generic input, as exposure::compute_profiles: values[d] the n_paths net values X, discounts[d] the path
// discount factors D(0, dates[d]). Same validation and the same unit rule as compute_profiles. OpenMP over
// dates; the result is bit-identical for any thread count (n_threads 0 -> default).
[[nodiscard]] DiscountedExposure make_discounted_exposure(std::string netting_set_id, std::span<const double> dates,
                                                          std::span<const std::span<const double>> values,
                                                          std::span<const std::span<const double>> discounts,
                                                          const exposure::SamplingInfo& sampling, int n_threads = 0);
// Netting set `set` of an uncollateralised cube on its dates, discounted with the scenario set's path discounts.
[[nodiscard]] DiscountedExposure discounted_exposure(std::string netting_set_id, const exposure::MtmCube& cube,
                                                     const sim::ScenarioSet& sc, std::size_t set, int n_threads = 0);
// Collateralised net values of a set (Phase 4) on its reporting dates; `cube` must be the cube it came from.
[[nodiscard]] DiscountedExposure discounted_exposure(std::string netting_set_id,
                                                     const collateral::CollateralisedSet& cs,
                                                     const exposure::MtmCube& cube, const sim::ScenarioSet& sc,
                                                     int n_threads = 0);
// One DiscountedExposure per netting set of the portfolio, in portfolio order: sets with a CSA are
// collateralised (collateral::apply_csa), the others keep V, all on reporting_dates (empty: the cube dates). The
// reporting dates must be cube dates; build them with collateral::collateral_report_dates and the grid with
// collateral::collateral_cube_dates when sets have a CSA.
[[nodiscard]] std::vector<DiscountedExposure> discounted_exposures(const exposure::Portfolio& pf,
                                                                   const exposure::MtmCube& cube,
                                                                   const sim::ScenarioSet& sc,
                                                                   std::span<const double> reporting_dates = {},
                                                                   const collateral::CollateralOptions& copts = {},
                                                                   int n_threads = 0);
// Simulate (cfg, on `grid`), price the cube and return discounted_exposures. cfg.n_threads is used for the
// simulation, the cube, the CSA application and the profiles. With the same cfg (seed), grid and portfolio and a
// bumped model this is the common-random-numbers re-run of the rates delta.
[[nodiscard]] std::vector<DiscountedExposure> simulate_exposures(const exposure::Portfolio& pf, const model::G2pp& model,
                                                                 const sim::SimGrid& grid, const sim::SimConfig& cfg,
                                                                 std::span<const double> reporting_dates = {},
                                                                 const trade::FixingHistory& fixings = {},
                                                                 const collateral::CollateralOptions& copts = {});

// P(T) -> P(T) exp(-shift T): the curve with a parallel shift of the continuously compounded zero rates (also of
// the forwards). Throws std::invalid_argument if a shifted discount factor would exceed 1.
[[nodiscard]] curve::DiscountCurve shifted_curve(const curve::DiscountCurve& curve, double shift);

// ---- XVA ------------------------------------------------------------------------------------------------

enum class Measure : std::size_t { Cva, Dva, Bcva, Bdva, Fca, Fba, Total };
inline constexpr std::size_t kNumMeasures = 7;

struct SetXva {
    std::string netting_set_id;
    std::size_t n_units{};
    bool se_available{};
    std::array<Estimate, kNumMeasures> est{};
    // Per-unit contributions of each measure (n_units values), empty if XvaOptions::standard_errors == false.
    std::array<std::vector<double>, kNumMeasures> units{};

    [[nodiscard]] const Estimate& get(Measure m) const { return est[static_cast<std::size_t>(m)]; }
    [[nodiscard]] const Estimate& cva() const { return get(Measure::Cva); }
    [[nodiscard]] const Estimate& dva() const { return get(Measure::Dva); }
    [[nodiscard]] const Estimate& bcva() const { return get(Measure::Bcva); }
    [[nodiscard]] const Estimate& bdva() const { return get(Measure::Bdva); }
    [[nodiscard]] const Estimate& fca() const { return get(Measure::Fca); }
    [[nodiscard]] const Estimate& fba() const { return get(Measure::Fba); }
    [[nodiscard]] const Estimate& total() const { return get(Measure::Total); }
};

struct PortfolioXva {
    std::vector<SetXva> sets;
    SetXva total; // netting_set_id "TOTAL": the sum over the sets (s.e. from the per-unit sums)
};

// XVA of one netting set. `cpty` is the counterparty's hazard curve (its recovery R_c), `own` the bank's (R_b).
// Throws std::invalid_argument for an exposure whose first date is not 0, fewer than 2 dates, inconsistent sizes
// or an invalid funding curve.
[[nodiscard]] SetXva compute_xva(const DiscountedExposure& exposure, const credit::HazardCurve& cpty,
                                 const credit::HazardCurve& own, const XvaOptions& opts = {});
// All netting sets (cpty[k] is the counterparty curve of exposures[k]) and the total. The sets must come from the
// same simulation (same n_units and sampling) for the total.
[[nodiscard]] PortfolioXva compute_xva(std::span<const DiscountedExposure> exposures,
                                       std::span<const credit::HazardCurve> cpty, const credit::HazardCurve& own,
                                       const XvaOptions& opts = {});

// Difference of two runs on the same random numbers: scale * (bumped - base) per measure, with the s.e. from the
// per-unit differences (so common random numbers cancel the Monte Carlo noise). Both runs need per-unit
// contributions and the same netting sets and n_units. Use scale = 1 / bump for a derivative.
struct XvaChange {
    std::string netting_set_id;
    std::array<Estimate, kNumMeasures> est{};
    [[nodiscard]] const Estimate& get(Measure m) const { return est[static_cast<std::size_t>(m)]; }
};
struct PortfolioXvaChange {
    std::vector<XvaChange> sets;
    XvaChange total;
};
[[nodiscard]] PortfolioXvaChange xva_change(const PortfolioXva& base, const PortfolioXva& bumped, double scale = 1.0);

// ---- credit sensitivities -------------------------------------------------------------------------------

// Quotes and recovery of one name.
struct CreditName {
    std::vector<credit::CdsQuote> quotes;
    double recovery{0.4};
};

struct Cs01Options {
    double bump_bp{1.0}; // spread bump; the results are changes per 1 bp (change / bump_bp)
};

// CS01 of one netting set: change of the value per +1 bp on the par CDS spreads, re-bootstrapping the hazard
// curve and re-pricing on the SAME exposures (no re-simulation). cva / bcva: bump of the counterparty curve (by
// quote tenor and all tenors together); bdva: bump of the own curve. One-sided (bumped - base) / bump_bp.
// The parallel CS01 is positive for a normal exposure; a single-tenor CS01 can be negative: re-bootstrapping
// raises the hazard of the bumped interval and lowers the next one (the longer quotes stay fixed), which moves
// default probability earlier, and with an exposure that rises over time that lowers CVA.
struct SetCs01 {
    std::string netting_set_id;
    std::vector<double> cpty_tenors;
    std::vector<double> cva, bcva;       // per counterparty tenor
    double parallel_cva{}, parallel_bcva{};
    std::vector<double> own_tenors;
    std::vector<double> bdva;            // per own tenor
    double parallel_bdva{};
};

// One SetCs01 per exposure (cpty[k] the counterparty quotes of exposures[k]). The base curves are bootstrapped from
// the quotes off `disc` (the Phase 1 curve). Throws what bootstrap_hazard_curve throws.
[[nodiscard]] std::vector<SetCs01> cs01(const curve::DiscountCurve& disc, std::span<const DiscountedExposure> exposures,
                                        std::span<const CreditName> cpty, const CreditName& own,
                                        const XvaOptions& opts = {}, const Cs01Options& copts = {});

} // namespace ccr::xva
