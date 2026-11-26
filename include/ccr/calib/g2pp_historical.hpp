#pragma once
// Historical (real-world) estimate of the G2++ shape parameters (a, b, rho) from the covariance of
// daily changes in zero yields. Industry practice for XVA models: mean reversions and the factor
// correlation are hard to identify from a sparse swaption grid, so they are estimated from rate
// history and held fixed, and only the vol levels (sigma, eta) are calibrated to swaptions.
//
// Model: G2++ zero yields are affine in the factors,
//   z(t, t+tau) = const(t, tau) + Ba(tau) x_t + Bb(tau) y_t,   Bk(tau) = (1 - e^{-k tau}) / (k tau),
// so over one step dt the change in z at tenors tau_i has covariance
//   C_ij = Ba_i Ba_j Vxx + Bb_i Bb_j Vyy + (Ba_i Bb_j + Bb_i Ba_j) Vxy,
//   Vxx = sigma^2 (1 - e^{-2a dt}) / (2a),  Vyy = eta^2 (1 - e^{-2b dt}) / (2b),
//   Vxy = rho sigma eta (1 - e^{-(a+b) dt}) / (a+b)
// (factor increments; the mean-reversion drift adds O(dt^2) variance and the deterministic part
// none). The fit matches C to the sample covariance on the correlation scale:
//   r_ij = (C_ij - S_ij) / sqrt(S_ii S_jj),  i <= j,
// by bounded Levenberg-Marquardt (the ParamBounds map of the swaption calibrator), multi-start.
// sigma, eta estimated this way are real-world (P) daily vols and are NOT used for pricing.
#include "ccr/calib/g2pp_calibrator.hpp"
#include "ccr/market/treasury_history.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace ccr::calib {

struct HistoricalFitOptions {
    double dt{1.0 / 252.0};  // one observation step in years (business days)
    ParamBounds bounds{};
    int max_iter{400};
    double tol{1e-14};
    double gtol{1e-6};
    // Additional multi-start points tried after the built-in ones (default none: the fit is then
    // unchanged). Used when the built-in starts can end in a worse local minimum at a bound.
    std::vector<model::G2ppParams> extra_starts{};
};

struct HistoricalFitResult {
    model::G2ppParams params;                   // labelled so that a > b
    double rmse_corr{};                         // rms of r_ij (correlation scale) over i <= j
    std::vector<std::vector<double>> sample_cov; // of daily changes, decimal^2
    std::vector<std::vector<double>> model_cov;
    std::size_t n_obs{};                         // number of daily changes
    CalibrationStatus status{CalibrationStatus::MaxIter};
    double gradient_measure{};
    std::vector<std::string> at_bound;
};

// Model covariance C (see header comment) of one-step zero-yield changes at the tenors.
[[nodiscard]] std::vector<std::vector<double>> g2pp_yield_change_cov(const model::G2ppParams& p,
                                                                     const std::vector<double>& tenors, double dt);

// Fit (a, b, sigma, eta, rho) to a given sample covariance. Throws std::invalid_argument on fewer
// than 3 tenors (fewer covariance entries than parameters), a non-square / mismatched matrix,
// non-positive variances, or invalid bounds / dt.
[[nodiscard]] HistoricalFitResult fit_g2pp_yield_covariance(const std::vector<double>& tenors,
                                                            const std::vector<std::vector<double>>& sample_cov,
                                                            std::size_t n_obs, const HistoricalFitOptions& options = {});

// Sample covariance (unbiased, mean removed) of consecutive-row changes of a yield history, then the
// fit above. Consecutive rows are consecutive observations (weekends / holidays are not gaps in
// business time). Throws std::invalid_argument on fewer than 30 changes.
[[nodiscard]] HistoricalFitResult fit_g2pp_history(const market::ZeroYieldHistory& history,
                                                   const HistoricalFitOptions& options = {});

} // namespace ccr::calib
