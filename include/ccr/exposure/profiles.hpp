#pragma once
#include "ccr/collateral/collateral.hpp"
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/sim/g2pp_simulator.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace ccr::exposure {

// How the paths of the sample were generated: selects the standard-error estimator.
//  * Pseudo, antithetic == false: iid paths, plain sample s.e. sd / sqrt(n);
//  * Pseudo, antithetic == true: paths (2j, 2j+1) are an antithetic pair (n even); the units are the
//    n/2 pair means, s.e. = sd(pair means) / sqrt(n/2);
//  * Sobol, n_replicates = R >= 2: the paths are R equal contiguous groups, each an independently
//    shifted Sobol sequence (SimConfig::rqmc_replicates); s.e. = sd(R replicate means) / sqrt(R)
//    (batch means; n % R == 0). Valid whatever the pairing inside a replicate;
//  * Sobol, R = 1: a single QMC sequence has no honest s.e.: every s.e. is NaN and
//    ExposureProfiles::se_available is false.
// n_replicates is ignored for Pseudo.
struct SamplingInfo {
    sim::RngKind rng{sim::RngKind::Pseudo};
    bool antithetic{false};
    std::size_t n_replicates{1};

    [[nodiscard]] static SamplingInfo from(const sim::ScenarioSet& sc) {
        return {sc.rng, sc.antithetic, sc.n_replicates};
    }
};

struct ProfileOptions {
    // PFE quantile levels, each in (0, 1).
    std::vector<double> quantiles{0.95, 0.99};
    // Normal quantile of the PFE confidence interval (1.96 -> 95%).
    double ci_z{1.96};
    int n_threads{0}; // 0 -> OpenMP default; results never depend on it (each date is one thread's work)
};

// A sample quantile with a confidence interval from order statistics.
struct QuantileEstimate {
    double value{}; // Hyndman-Fan type 7
    double lo{}, hi{};
    std::size_t rank_lo{}, rank_hi{}; // 1-based ranks of the CI end points among the n sorted values
};

// Sample quantiles of x (reorders x). Definition (Hyndman & Fan 1996, type 7, the R / NumPy default):
// with x_(1) <= ... <= x_(n), h = (n - 1) q + 1, Q(q) = x_(floor h) + (h - floor h)(x_(floor h + 1) - x_(floor h)).
// Confidence interval for the population quantile from order statistics: the number of sample points
// below the true q-quantile is Binomial(n, q), approximated by a normal with mean nq and variance
// nq(1-q), so the interval is [x_(rl), x_(ru)] with
//   rl = floor(nq - z sqrt(nq(1-q))),  ru = ceil(nq + z sqrt(nq(1-q))),  both clipped to [1, n].
// It assumes iid sampling: for antithetic or randomised-QMC samples it is only indicative.
// Uses nth_element, never a full sort. Throws std::invalid_argument for an empty sample or q outside (0, 1).
[[nodiscard]] std::vector<QuantileEstimate> sample_quantiles_inplace(std::span<double> x, std::span<const double> qs,
                                                                     double z = 1.96);
// Same on a copy of x.
[[nodiscard]] std::vector<QuantileEstimate> sample_quantiles(std::span<const double> x, std::span<const double> qs,
                                                             double z = 1.96);

// Exposure profiles of one netting set (or any stream of per-path net values) on the exposure dates.
// With V the net value on a path and D = D(0, t) the path discount factor:
//   ee   = E[max(V,0)]       ene  = E[min(V,0)]     (undiscounted, time-t money)
//   dee  = E[D max(V,0)]     dene = E[D min(V,0)]   (discounted to 0; CVA / DVA integrands)
//   mtm  = E[V]              (diagnostic)
//   pfe[q][d]  type-7 quantile of max(V,0) at level quantiles[q], with CI [pfe_lo, pfe_hi].
// *_se: Monte Carlo standard errors (see SamplingInfo); NaN when se_available is false.
// Every vector is indexed by date.
struct ExposureProfiles {
    std::vector<double> dates;
    std::size_t n_paths{};
    SamplingInfo sampling;
    bool se_available{};
    std::vector<double> ee, ene, dee, dene, mtm;
    std::vector<double> ee_se, ene_se, dee_se, dene_se, mtm_se;
    std::vector<double> quantiles;
    std::vector<std::vector<double>> pfe, pfe_lo, pfe_hi; // [quantile][date]

    [[nodiscard]] std::size_t n_dates() const noexcept { return dates.size(); }
};

// Generic input: for each exposure date d, values[d] holds the n_paths net values V on the paths and
// discounts[d] the n_paths discount factors D(0, dates[d]) (so a collateralised V - C from Phase 4
// goes through the same code). All rows must have the same positive length, dates must be finite and
// strictly increasing, values and discount factors finite; the antithetic / replicate layout of
// `sampling` must fit n_paths (even; divisible by n_replicates for Sobol R >= 2), else
// std::invalid_argument. OpenMP over dates; each date's sums run in path order on one thread
// (Neumaier-compensated), so the result is bit-identical for any thread count.
[[nodiscard]] ExposureProfiles compute_profiles(std::span<const double> dates,
                                                std::span<const std::span<const double>> values,
                                                std::span<const std::span<const double>> discounts,
                                                const SamplingInfo& sampling, const ProfileOptions& opts = {});

// Convenience: netting set `set` of an uncollateralised cube, discounted with the scenario set's path
// discount factors at the cube dates; sampling taken from the scenario set. Throws if the scenario
// set's path count differs from the cube's.
[[nodiscard]] ExposureProfiles compute_profiles(const MtmCube& cube, const sim::ScenarioSet& sc, std::size_t set,
                                                const ProfileOptions& opts = {});

// Collateralised exposure (Phase 4): the profiles of the net values X = V - C of a CollateralisedSet on its
// reporting dates, discounted with the scenario set's path discount factors at those dates (looked up in
// `cube`, which must be the cube the set came from; every reporting date must be a cube date). Sampling taken
// from the scenario set. Throws std::invalid_argument if the path counts of the set, cube and scenario set
// differ or a reporting date is not a cube date.
[[nodiscard]] ExposureProfiles compute_profiles(const collateral::CollateralisedSet& cs, const MtmCube& cube,
                                                const sim::ScenarioSet& sc, const ProfileOptions& opts = {});

// ---- regulatory metrics -----------------------------------------------------------------------

struct RegulatoryOptions {
    double alpha{1.4};        // EAD multiplier
    double horizon_cap{1.0};  // years (Basel IMM: one year)
};

// Basel IMM style metrics for one netting set.
//   horizon H = min(horizon_cap, maturity), maturity = last date with a live trade in the set;
//   EffEE(t_0) = EE(t_0), EffEE(t_k) = max(EffEE(t_{k-1}), EE(t_k));
//   EPE  = sum_k EE(t_k) w_k / H,   EEPE = sum_k EffEE(t_k) w_k / H   (right-endpoint rectangle rule),
//   w_k = min(t_k, H) - t_{k-1} for k >= 1 with t_{k-1} < H, else 0: the date at or just past H gets the
//   partial weight, EE(t_0) gets none, and the weights sum to H when the dates reach H;
//   EAD  = alpha * EEPE.
// Peak PFE: the largest pfe[q][d] over ALL dates (not only up to H), and the date where it occurs.
struct RegulatoryMetrics {
    double maturity{};
    double horizon{};
    double alpha{};
    double epe{}, eepe{}, ead{};
    std::vector<double> eff_ee;        // per date
    std::vector<double> quantiles;     // as in the profiles
    std::vector<double> peak_pfe;      // per quantile
    std::vector<double> peak_pfe_date; // per quantile
};

// Running maximum of ee: EffEE.
[[nodiscard]] std::vector<double> effective_ee(std::span<const double> ee);

// sum_k values[k] w_k / horizon with the weights w_k above. Throws std::invalid_argument when
// horizon <= 0, sizes differ, dates are not increasing, or the last date is below the horizon
// (tolerance sim::kTimeTol).
[[nodiscard]] double time_weighted_average(std::span<const double> dates, std::span<const double> values,
                                           double horizon);

// Throws std::invalid_argument for maturity < 0 or non-positive alpha / horizon_cap. maturity == 0
// (no live trade) gives H = 0 and EPE = EEPE = EAD = 0.
[[nodiscard]] RegulatoryMetrics regulatory_metrics(const ExposureProfiles& prof, double maturity,
                                                   const RegulatoryOptions& opts = {});

} // namespace ccr::exposure
