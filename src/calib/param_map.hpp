#pragma once
// Private to src/calib: the bounded (a, b, sigma, eta, rho) <-> unconstrained theta map shared by the
// swaption calibrator and the historical yield-covariance fit.
#include "ccr/calib/g2pp_calibrator.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace ccr::calib::detail {

inline constexpr double kBoundFlag = 1e-3; // fraction of the (log-)box width counted as "at the bound"

inline double logistic(double t) { return t >= 0 ? 1.0 / (1.0 + std::exp(-t)) : std::exp(t) / (1.0 + std::exp(t)); }

// Positive parameter in [lo, hi] <-> theta (log-scale logistic).
inline double pos_from(double t, double lo, double hi) {
    // clamp: exp(log(lo)) can round one ulp outside the box
    return std::clamp(std::exp(std::log(lo) + (std::log(hi) - std::log(lo)) * logistic(t)), lo, hi);
}
inline double pos_to(double v, double lo, double hi) {
    const double u = (std::log(v) - std::log(lo)) / (std::log(hi) - std::log(lo));
    return std::log(u / (1.0 - u));
}
// Position of v within its box on the mapped scale, in [0, 1].
inline double pos_frac(double v, double lo, double hi) {
    return (std::log(v) - std::log(lo)) / (std::log(hi) - std::log(lo));
}

struct Mapper {
    ParamBounds bd;
    [[nodiscard]] Eigen::VectorXd to_theta(const model::G2ppParams& p) const {
        auto inside = [](double v, double lo, double hi) { return v > lo && v < hi; };
        if (!inside(p.a, bd.mr_min, bd.mr_max) || !inside(p.b, bd.mr_min, bd.mr_max) ||
            !inside(p.sigma, bd.vol_min, bd.vol_max) || !inside(p.eta, bd.vol_min, bd.vol_max) ||
            !(std::abs(p.rho) < bd.rho_max))
            throw std::invalid_argument("calibrate_g2pp: a starting point lies outside the parameter bounds.");
        Eigen::VectorXd th(5);
        th << pos_to(p.a, bd.mr_min, bd.mr_max), pos_to(p.b, bd.mr_min, bd.mr_max),
            pos_to(p.sigma, bd.vol_min, bd.vol_max), pos_to(p.eta, bd.vol_min, bd.vol_max), std::atanh(p.rho / bd.rho_max);
        return th;
    }
    [[nodiscard]] model::G2ppParams from_theta(const Eigen::VectorXd& th) const {
        return {pos_from(th(0), bd.mr_min, bd.mr_max), pos_from(th(1), bd.mr_min, bd.mr_max),
                pos_from(th(2), bd.vol_min, bd.vol_max), pos_from(th(3), bd.vol_min, bd.vol_max),
                bd.rho_max * std::tanh(th(4))};
    }
    [[nodiscard]] std::vector<std::string> at_bound(const model::G2ppParams& p) const {
        std::vector<std::string> out;
        auto flag = [&](double f, const char* name) {
            if (f < kBoundFlag || f > 1.0 - kBoundFlag) out.emplace_back(name);
        };
        flag(pos_frac(p.a, bd.mr_min, bd.mr_max), "a");
        flag(pos_frac(p.b, bd.mr_min, bd.mr_max), "b");
        flag(pos_frac(p.sigma, bd.vol_min, bd.vol_max), "sigma");
        flag(pos_frac(p.eta, bd.vol_min, bd.vol_max), "eta");
        flag(0.5 * (p.rho / bd.rho_max + 1.0), "rho");
        return out;
    }
};

} // namespace ccr::calib::detail
