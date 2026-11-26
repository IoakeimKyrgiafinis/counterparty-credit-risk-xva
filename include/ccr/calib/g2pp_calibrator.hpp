#pragma once
#include "ccr/curve/discount_curve.hpp"
#include "ccr/market/market_data.hpp"
#include "ccr/model/g2pp.hpp"

#include <optional>
#include <string>
#include <vector>

namespace ccr::calib {

// Box for the calibrated parameters. Each positive parameter v is mapped from an unconstrained
// theta by  ln v = ln lo + (ln hi - ln lo) * logistic(theta),  and rho = rho_max * tanh(theta),
// so LM can never leave the box (nor reach a = 0, b = 0 or |rho| = 1).
struct ParamBounds {
    double mr_min{1e-4}, mr_max{5.0};   // a, b
    double vol_min{1e-5}, vol_max{0.2}; // sigma, eta (absolute short-rate vols)
    double rho_max{0.999};
    void validate() const; // throws std::invalid_argument unless 0 < min < max and 0 < rho_max < 1
};

// Parameters held fixed during a calibration (e.g. a, b, rho estimated from yield history, with
// only the vol levels sigma, eta fitted to swaptions). A fixed value must lie strictly inside the
// bounds; for rho, |rho| < rho_max.
struct FixedParams {
    std::optional<double> a, b, sigma, eta, rho;
    [[nodiscard]] int count() const noexcept {
        return int(a.has_value()) + int(b.has_value()) + int(sigma.has_value()) + int(eta.has_value()) +
               int(rho.has_value());
    }
};

enum class CalibrationStatus {
    Converged, // LM gradient test met: max_j |J_j' r| / (||J_j|| ||r||) <= gtol
    Stalled,   // no further cost reduction although the gradient test fails
    MaxIter,   // iteration limit reached
};
[[nodiscard]] const char* to_string(CalibrationStatus s) noexcept;

struct CalibrationOptions {
    int fixed_freq{1};          // underlying fixed-leg payments per year (USD SOFR swaps: annual)
    int max_iter{200};          // LM iterations per start
    double tol{1e-12};          // LM relative cost / step tolerance
    double quad_tol{1e-10};     // swaption quadrature tolerance per unit notional
    double gtol{1e-4};          // LM gradient (orthogonality) convergence test
    ParamBounds bounds{};
    // Optional per-quote weights w_i > 0 (input order): LM minimises sum w_i (model_i - market_i)^2.
    // Empty -> equal weights. With w_i = number of trades behind a quote this is inverse-variance
    // weighting when each quote is an average / median of independent noisy trade vols.
    std::vector<double> weights;
    // Parameters not calibrated (see FixedParams). The number of quotes must be at least the
    // number of free parameters. With any of a, b, sigma, eta fixed the (a, sigma) <-> (b, eta)
    // relabelling of the result is skipped, so the fixed values come back where they were given.
    FixedParams fixed;
    // Starting points (must lie strictly inside the bounds); empty -> built-in set of 4 seeds
    // spanning typical G2++ fits.
    std::vector<model::G2ppParams> starts;
};

struct CalibrationResult {
    model::G2ppParams params;         // best fit, labelled so that a > b
    double rmse_bp{};                 // sqrt(mean(err^2)) over instruments, in bp (unweighted)
    double weighted_rmse_bp{};        // sqrt(sum w err^2 / sum w); equals rmse_bp without weights
    std::vector<double> errors_bp;    // model - market normal vol, per instrument (input order)
    std::vector<double> model_vols_bp;
    std::vector<double> market_vols_bp;
    int iterations{};                 // LM iterations of the best start
    int total_iterations{};           // summed over all starts
    CalibrationStatus status{CalibrationStatus::MaxIter}; // of the best start
    bool converged{};                 // status == Converged
    double gradient_measure{};        // LM gradient test value of the best start
    // Names ("a", "b", "sigma", "eta", "rho") of parameters within 0.1% of the width of their
    // (log-)box of a bound. A fit with entries here is a boundary solution: the data want a
    // value the box excludes, so treat those parameters as not identified.
    std::vector<std::string> at_bound; // free parameters only
    std::vector<std::string> fixed;    // names of the parameters held fixed
    int best_start{};                 // index of the winning start
};

// Model ATM normal vol (bp) of the expiry x tenor swaption: G2++ price -> Bachelier implied vol.
[[nodiscard]] double g2pp_atm_normal_vol_bp(const model::G2pp& model, double expiry, double tenor,
                                            int fixed_freq = 1, double quad_tol = 1e-10);

// Levenberg-Marquardt fit of (a, b, sigma, eta, rho) to ATM normal vols (residuals in bp), over the
// bounded parameter map of ParamBounds. Multi-start, lowest cost kept; the result carries an honest
// status (Converged / Stalled / MaxIter) and the list of parameters sitting at a bound.
// Throws std::invalid_argument on fewer quotes than free parameters (5 without FixedParams), no free
// parameter, a fixed value outside the bounds, empty quotes, non-positive vols / expiries / tenors, invalid
// bounds, a start outside the bounds, or weights of the wrong size / not finite and > 0.
[[nodiscard]] CalibrationResult calibrate_g2pp(const curve::DiscountCurve& curve,
                                               const std::vector<market::SwaptionVolQuote>& quotes,
                                               const CalibrationOptions& options = {});

} // namespace ccr::calib
