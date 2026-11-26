#include "ccr/calib/g2pp_historical.hpp"

#include "ccr/math/optimize.hpp"
#include "param_map.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace ccr::calib {

namespace {

// (1 - e^{-k tau}) / (k tau), stable for small k tau.
double loading(double k, double tau) {
    const double x = k * tau;
    return std::abs(x) < 1e-8 ? 1.0 - 0.5 * x : -std::expm1(-x) / x;
}
// (1 - e^{-k dt}) / k, stable for small k dt.
double accum(double k, double dt) {
    const double x = k * dt;
    return std::abs(x) < 1e-8 ? dt * (1.0 - 0.5 * x) : -std::expm1(-x) / k;
}

std::vector<model::G2ppParams> historical_starts() {
    // Shapes typical of yield-change fits: one fast and one slow factor, strongly negative rho.
    return {
        {0.50, 0.020, 0.010, 0.008, -0.70},
        {1.50, 0.050, 0.015, 0.010, -0.90},
        {0.20, 0.005, 0.008, 0.008, -0.50},
        {3.00, 0.100, 0.020, 0.010, -0.95},
    };
}

} // namespace

std::vector<std::vector<double>> g2pp_yield_change_cov(const model::G2ppParams& p, const std::vector<double>& tenors,
                                                       double dt) {
    const double vxx = p.sigma * p.sigma * accum(2.0 * p.a, dt);
    const double vyy = p.eta * p.eta * accum(2.0 * p.b, dt);
    const double vxy = p.rho * p.sigma * p.eta * accum(p.a + p.b, dt);
    const std::size_t n = tenors.size();
    std::vector<double> la(n), lb(n);
    for (std::size_t i = 0; i < n; ++i) {
        la[i] = loading(p.a, tenors[i]);
        lb[i] = loading(p.b, tenors[i]);
    }
    std::vector<std::vector<double>> c(n, std::vector<double>(n));
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            c[i][j] = la[i] * la[j] * vxx + lb[i] * lb[j] * vyy + (la[i] * lb[j] + lb[i] * la[j]) * vxy;
    return c;
}

HistoricalFitResult fit_g2pp_yield_covariance(const std::vector<double>& tenors,
                                              const std::vector<std::vector<double>>& sample_cov, std::size_t n_obs,
                                              const HistoricalFitOptions& options) {
    const std::size_t n = tenors.size();
    if (n < 3)
        throw std::invalid_argument("fit_g2pp_yield_covariance: need at least 3 tenors (6 covariance entries for 5 "
                                    "parameters).");
    if (sample_cov.size() != n)
        throw std::invalid_argument("fit_g2pp_yield_covariance: sample_cov must be tenors.size() square.");
    for (const auto& row : sample_cov)
        if (row.size() != n) throw std::invalid_argument("fit_g2pp_yield_covariance: sample_cov must be square.");
    for (std::size_t i = 0; i < n; ++i)
        if (!(sample_cov[i][i] > 0.0) || !std::isfinite(sample_cov[i][i]))
            throw std::invalid_argument("fit_g2pp_yield_covariance: variance " + std::to_string(i) + " must be > 0.");
    if (!(options.dt > 0.0) || !std::isfinite(options.dt))
        throw std::invalid_argument("fit_g2pp_yield_covariance: dt must be > 0.");
    options.bounds.validate();
    const detail::Mapper map{options.bounds};

    const auto m = static_cast<Eigen::Index>(n * (n + 1) / 2);
    auto resid_of = [&](const model::G2ppParams& p) {
        const auto c = g2pp_yield_change_cov(p, tenors, options.dt);
        Eigen::VectorXd r(m);
        Eigen::Index k = 0;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = i; j < n; ++j)
                r(k++) = (c[i][j] - sample_cov[i][j]) / std::sqrt(sample_cov[i][i] * sample_cov[j][j]);
        return r;
    };
    auto residuals = [&](const Eigen::VectorXd& th) { return resid_of(map.from_theta(th)); };

    HistoricalFitResult best;
    double best_cost = std::numeric_limits<double>::infinity();
    auto starts = historical_starts();
    starts.insert(starts.end(), options.extra_starts.begin(), options.extra_starts.end());
    for (auto s : starts) {
        s.rho = std::clamp(s.rho, -0.95 * options.bounds.rho_max, 0.95 * options.bounds.rho_max);
        const auto res = math::levenberg_marquardt(residuals, map.to_theta(s), options.max_iter, options.tol, 1e-6,
                                                   options.gtol);
        if (std::isfinite(res.fx) && res.fx < best_cost) {
            best_cost = res.fx;
            best.params = map.from_theta(res.x);
            best.status = res.converged ? CalibrationStatus::Converged
                          : res.stalled ? CalibrationStatus::Stalled
                                        : CalibrationStatus::MaxIter;
            best.gradient_measure = res.gradient_measure;
        }
    }
    if (!std::isfinite(best_cost)) throw std::runtime_error("fit_g2pp_yield_covariance: no start produced a finite fit.");
    if (best.params.a < best.params.b) { // symmetric under (a, sigma) <-> (b, eta): fast factor first
        std::swap(best.params.a, best.params.b);
        std::swap(best.params.sigma, best.params.eta);
    }
    best.at_bound = map.at_bound(best.params);
    best.rmse_corr = std::sqrt(resid_of(best.params).squaredNorm() / static_cast<double>(m));
    best.sample_cov = sample_cov;
    best.model_cov = g2pp_yield_change_cov(best.params, tenors, options.dt);
    best.n_obs = n_obs;
    return best;
}

HistoricalFitResult fit_g2pp_history(const market::ZeroYieldHistory& h, const HistoricalFitOptions& options) {
    const std::size_t n = h.tenors.size();
    if (h.yields.size() < 31) throw std::invalid_argument("fit_g2pp_history: need at least 30 daily changes.");
    const std::size_t T = h.yields.size() - 1;
    std::vector<double> mean(n, 0.0);
    for (std::size_t t = 0; t < T; ++t) {
        if (h.yields[t].size() != n || h.yields[t + 1].size() != n)
            throw std::invalid_argument("fit_g2pp_history: a row has the wrong number of tenors.");
        for (std::size_t i = 0; i < n; ++i) mean[i] += h.yields[t + 1][i] - h.yields[t][i];
    }
    for (auto& v : mean) v /= static_cast<double>(T);
    std::vector<std::vector<double>> s(n, std::vector<double>(n, 0.0));
    for (std::size_t t = 0; t < T; ++t)
        for (std::size_t i = 0; i < n; ++i) {
            const double di = h.yields[t + 1][i] - h.yields[t][i] - mean[i];
            for (std::size_t j = 0; j < n; ++j) s[i][j] += di * (h.yields[t + 1][j] - h.yields[t][j] - mean[j]);
        }
    for (auto& row : s)
        for (auto& v : row) v /= static_cast<double>(T - 1);
    return fit_g2pp_yield_covariance(h.tenors, s, T, options);
}

} // namespace ccr::calib
