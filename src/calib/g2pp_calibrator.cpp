#include "ccr/calib/g2pp_calibrator.hpp"

#include "ccr/math/optimize.hpp"
#include "param_map.hpp"
#include "ccr/model/bachelier.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace ccr::calib {

double g2pp_atm_normal_vol_bp(const model::G2pp& model, double expiry, double tenor, int fixed_freq,
                              double quad_tol) {
    auto spec = model::SwaptionSpec::regular(expiry, tenor, 0.0, true, fixed_freq);
    const double A = model.annuity(spec);
    spec.strike = model.forward_swap_rate(spec);
    const double price = model.swaption(spec, quad_tol);
    return 1e4 * model::bachelier_implied_vol(price, spec.strike, spec.strike, expiry, A, true);
}

void ParamBounds::validate() const {
    if (!(mr_min > 0.0) || !(mr_max > mr_min) || !std::isfinite(mr_max))
        throw std::invalid_argument("ParamBounds: need 0 < mr_min < mr_max.");
    if (!(vol_min > 0.0) || !(vol_max > vol_min) || !std::isfinite(vol_max))
        throw std::invalid_argument("ParamBounds: need 0 < vol_min < vol_max.");
    if (!(rho_max > 0.0) || !(rho_max < 1.0)) throw std::invalid_argument("ParamBounds: need 0 < rho_max < 1.");
}

const char* to_string(CalibrationStatus s) noexcept {
    switch (s) {
    case CalibrationStatus::Converged: return "converged";
    case CalibrationStatus::Stalled: return "stalled";
    case CalibrationStatus::MaxIter: return "max_iter";
    }
    return "unknown";
}

namespace {
using detail::Mapper;

std::vector<model::G2ppParams> default_starts() {
    return {
        {0.50, 0.050, 0.010, 0.008, -0.70},
        {1.00, 0.100, 0.015, 0.010, -0.90},
        {0.20, 0.020, 0.006, 0.006, -0.30},
        {0.08, 0.800, 0.006, 0.015, -0.50},
    };
}

} // namespace

CalibrationResult calibrate_g2pp(const curve::DiscountCurve& curve, const std::vector<market::SwaptionVolQuote>& quotes,
                                 const CalibrationOptions& options) {
    if (quotes.empty()) throw std::invalid_argument("calibrate_g2pp: no swaption quotes.");
    const auto& fx = options.fixed;
    const int n_free = 5 - fx.count();
    if (n_free == 0) throw std::invalid_argument("calibrate_g2pp: all five parameters are fixed; nothing to calibrate.");
    if (quotes.size() < static_cast<std::size_t>(n_free)) // G2++ has 5 parameters (a, b, sigma, eta, rho)
        throw std::invalid_argument("calibrate_g2pp: need at least " + std::to_string(n_free) + " quotes for " +
                                    std::to_string(n_free) + " free parameters, got " +
                                    std::to_string(quotes.size()) + ".");
    for (std::size_t i = 0; i < quotes.size(); ++i) {
        const auto& q = quotes[i];
        if (!(q.expiry > 0.0) || !(q.tenor > 0.0) || !(q.normal_vol_bp > 0.0) || !std::isfinite(q.normal_vol_bp))
            throw std::invalid_argument("calibrate_g2pp: quote " + std::to_string(i) +
                                        " needs expiry > 0, tenor > 0 and normal vol > 0.");
    }
    if (curve.empty()) throw std::invalid_argument("calibrate_g2pp: curve is empty.");
    options.bounds.validate();
    const Mapper map{options.bounds};
    const auto n = static_cast<Eigen::Index>(quotes.size());
    {
        const auto& bd = options.bounds;
        auto inside = [](const std::optional<double>& v, double lo, double hi) { return !v || (*v > lo && *v < hi); };
        if (!inside(fx.a, bd.mr_min, bd.mr_max) || !inside(fx.b, bd.mr_min, bd.mr_max) ||
            !inside(fx.sigma, bd.vol_min, bd.vol_max) || !inside(fx.eta, bd.vol_min, bd.vol_max) ||
            !inside(fx.rho, -bd.rho_max, bd.rho_max))
            throw std::invalid_argument("calibrate_g2pp: a fixed parameter lies outside the parameter bounds.");
    }
    // theta index of each parameter: 0 a, 1 b, 2 sigma, 3 eta, 4 rho. LM runs on the free ones.
    const std::optional<double> fixed_vals[5] = {fx.a, fx.b, fx.sigma, fx.eta, fx.rho};
    const char* names[5] = {"a", "b", "sigma", "eta", "rho"};
    std::vector<Eigen::Index> free_idx;
    for (Eigen::Index j = 0; j < 5; ++j)
        if (!fixed_vals[j]) free_idx.push_back(j);
    auto with_fixed = [&](model::G2ppParams p) {
        if (fx.a) p.a = *fx.a;
        if (fx.b) p.b = *fx.b;
        if (fx.sigma) p.sigma = *fx.sigma;
        if (fx.eta) p.eta = *fx.eta;
        if (fx.rho) p.rho = *fx.rho;
        return p;
    };
    Eigen::VectorXd theta_full; // set per start; the fixed components never change
    auto full_theta = [&](const Eigen::VectorXd& sub) {
        Eigen::VectorXd th = theta_full;
        for (std::size_t k = 0; k < free_idx.size(); ++k) th(free_idx[k]) = sub(static_cast<Eigen::Index>(k));
        return th;
    };
    if (!options.weights.empty() && options.weights.size() != quotes.size())
        throw std::invalid_argument("calibrate_g2pp: weights has " + std::to_string(options.weights.size()) +
                                    " entries for " + std::to_string(quotes.size()) + " quotes.");
    Eigen::VectorXd sqrt_w = Eigen::VectorXd::Ones(n);
    for (std::size_t i = 0; i < options.weights.size(); ++i) {
        const double w = options.weights[i];
        if (!(w > 0.0) || !std::isfinite(w))
            throw std::invalid_argument("calibrate_g2pp: weight " + std::to_string(i) + " must be finite and > 0.");
        sqrt_w(static_cast<Eigen::Index>(i)) = std::sqrt(w);
    }
    constexpr double kPenalty = 1e4; // bp, returned for parameter sets the model rejects

    auto model_vols = [&](const model::G2ppParams& p, Eigen::VectorXd& out) {
        try {
            const model::G2pp m(curve, p);
            for (Eigen::Index i = 0; i < n; ++i) {
                const auto& q = quotes[static_cast<std::size_t>(i)];
                out(i) = g2pp_atm_normal_vol_bp(m, q.expiry, q.tenor, options.fixed_freq, options.quad_tol);
            }
        } catch (const std::invalid_argument&) {
            out.setConstant(std::numeric_limits<double>::quiet_NaN());
        }
    };
    auto residuals = [&](const Eigen::VectorXd& th) {
        Eigen::VectorXd r(n);
        model_vols(with_fixed(map.from_theta(full_theta(th))), r);
        for (Eigen::Index i = 0; i < n; ++i) {
            const double e = r(i) - quotes[static_cast<std::size_t>(i)].normal_vol_bp;
            r(i) = sqrt_w(i) * (std::isfinite(e) ? e : kPenalty);
        }
        return r;
    };

    auto starts = options.starts.empty() ? default_starts() : options.starts;
    if (options.starts.empty()) // keep the built-in seeds strictly inside a tighter rho cap
        for (auto& s : starts) s.rho = std::clamp(s.rho, -0.95 * options.bounds.rho_max, 0.95 * options.bounds.rho_max);
    CalibrationResult best;
    double best_cost = std::numeric_limits<double>::infinity();
    int total_it = 0;
    for (std::size_t k = 0; k < starts.size(); ++k) {
        starts[k].validate();
        theta_full = map.to_theta(with_fixed(starts[k]));
        Eigen::VectorXd sub(static_cast<Eigen::Index>(free_idx.size()));
        for (std::size_t j = 0; j < free_idx.size(); ++j) sub(static_cast<Eigen::Index>(j)) = theta_full(free_idx[j]);
        const auto res = math::levenberg_marquardt(residuals, sub, options.max_iter, options.tol, 1e-6, options.gtol);
        total_it += res.iterations;
        if (std::isfinite(res.fx) && res.fx < best_cost) {
            best_cost = res.fx;
            best.params = with_fixed(map.from_theta(full_theta(res.x)));
            best.iterations = res.iterations;
            best.status = res.converged ? CalibrationStatus::Converged
                          : res.stalled ? CalibrationStatus::Stalled
                                        : CalibrationStatus::MaxIter;
            best.converged = res.converged;
            best.gradient_measure = res.gradient_measure;
            best.best_start = static_cast<int>(k);
        }
    }
    if (!std::isfinite(best_cost)) throw std::runtime_error("calibrate_g2pp: no start produced a finite fit.");

    // The model is symmetric under (a, sigma) <-> (b, eta); report the fast factor first.
    const bool can_relabel = !fx.a && !fx.b && !fx.sigma && !fx.eta;
    if (can_relabel && best.params.a < best.params.b) {
        std::swap(best.params.a, best.params.b);
        std::swap(best.params.sigma, best.params.eta);
    }
    best.total_iterations = total_it;
    for (const auto& name : map.at_bound(best.params)) {
        const auto j = std::find_if(names, names + 5, [&](const char* s) { return name == s; }) - names;
        if (!fixed_vals[j]) best.at_bound.push_back(name);
    }
    for (int j = 0; j < 5; ++j)
        if (fixed_vals[j]) best.fixed.emplace_back(names[j]);
    Eigen::VectorXd mv(n);
    model_vols(best.params, mv);
    double ss = 0.0, wss = 0.0, wsum = 0.0;
    for (Eigen::Index i = 0; i < n; ++i) {
        const double mkt = quotes[static_cast<std::size_t>(i)].normal_vol_bp;
        const double e = mv(i) - mkt, w = sqrt_w(i) * sqrt_w(i);
        best.model_vols_bp.push_back(mv(i));
        best.market_vols_bp.push_back(mkt);
        best.errors_bp.push_back(e);
        ss += e * e;
        wss += w * e * e;
        wsum += w;
    }
    best.rmse_bp = std::sqrt(ss / static_cast<double>(n));
    best.weighted_rmse_bp = std::sqrt(wss / wsum);
    return best;
}

} // namespace ccr::calib
