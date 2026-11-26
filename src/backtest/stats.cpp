#include "ccr/backtest/stats.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

namespace ccr::backtest {

namespace {

std::vector<double> checked_sorted(const std::vector<double>& u, const char* who) {
    if (u.empty()) throw std::invalid_argument(std::string(who) + ": empty sample.");
    std::vector<double> s(u);
    for (double v : s)
        if (!std::isfinite(v) || v < 0.0 || v > 1.0)
            throw std::invalid_argument(std::string(who) + ": PIT values must be finite and in [0, 1].");
    std::sort(s.begin(), s.end());
    return s;
}

} // namespace

// ---------------------------------------------------------------------------------------------
// Kolmogorov distribution. Q_KS(l) = 2 sum_{k>=1} (-1)^{k-1} e^{-2 k^2 l^2} converges fast for l >= 1.18;
// below that the Jacobi-transformed series cdf = sqrt(2 pi) / l sum_{k>=1} e^{-(2k-1)^2 pi^2 / (8 l^2)}
// is used (Numerical Recipes, probks / the standard theta-function identity).
// ---------------------------------------------------------------------------------------------
double kolmogorov_sf(double lambda) {
    if (!(lambda > 0.0)) return 1.0;
    if (lambda < 1.18) {
        const double pi = std::numbers::pi;
        const double y = pi * pi / (8.0 * lambda * lambda);
        double s = 0.0;
        for (int k = 1; k < 100; ++k) {
            const double t = std::exp(-(2 * k - 1) * (2 * k - 1) * y);
            s += t;
            if (t < 1e-18 * s) break;
        }
        return std::clamp(1.0 - std::sqrt(2.0 * pi) / lambda * s, 0.0, 1.0);
    }
    double s = 0.0, sign = 1.0;
    for (int k = 1; k < 100; ++k) {
        const double t = std::exp(-2.0 * k * k * lambda * lambda);
        s += sign * t;
        sign = -sign;
        if (t < 1e-18) break;
    }
    return std::clamp(2.0 * s, 0.0, 1.0);
}

TestResult ks_test(const std::vector<double>& u) {
    const auto s = checked_sorted(u, "ks_test");
    const double n = static_cast<double>(s.size());
    double d = 0.0;
    for (std::size_t i = 0; i < s.size(); ++i) {
        const double hi = static_cast<double>(i + 1) / n - s[i];
        const double lo = s[i] - static_cast<double>(i) / n;
        d = std::max({d, hi, lo});
    }
    const double sn = std::sqrt(n);
    return {d, kolmogorov_sf(d * (sn + 0.12 + 0.11 / sn)), s.size()};
}

// ---------------------------------------------------------------------------------------------
// Anderson-Darling, Marsaglia & Marsaglia (2004) J. Stat. Software 9(2), section 3 (C routines
// `adinf` and `errfix`).
// ---------------------------------------------------------------------------------------------
double ad_cdf_asymptotic(double z) {
    if (!(z > 0.0)) return 0.0;
    if (z < 2.0)
        return std::exp(-1.2337141 / z) / std::sqrt(z) *
               (2.00012 + (0.247105 - (0.0649821 - (0.0347962 - (0.011672 - 0.00168691 * z) * z) * z) * z) * z);
    return std::exp(-std::exp(1.0776 - (2.30695 - (0.43424 - (0.082433 - (0.008056 - 0.0003146 * z) * z) * z) * z) * z));
}

namespace {
double ad_errfix(double n, double x) {
    if (x > 0.8)
        return (-130.2137 + (745.2337 - (1705.091 - (1950.646 - (1116.360 - 255.7844 * x) * x) * x) * x) * x) / n;
    const double c = 0.01265 + 0.1757 / n;
    if (x < c) {
        double t = x / c;
        t = std::sqrt(t) * (1.0 - t) * (49.0 * t - 102.0);
        return t * (0.0037 / (n * n) + 0.00078 / n + 0.00006) / n;
    }
    double t = (x - c) / (0.8 - c);
    t = -0.00022633 + (6.54034 - (14.6538 - (14.458 - (8.259 - 1.91864 * t) * t) * t) * t) * t;
    return t * (0.04213 + 0.01365 / n) / n;
}
} // namespace

double ad_cdf(std::size_t n, double z) {
    const double x = ad_cdf_asymptotic(z);
    return x + ad_errfix(static_cast<double>(n), x);
}

TestResult anderson_darling_test(const std::vector<double>& u) {
    auto s = checked_sorted(u, "anderson_darling_test");
    constexpr double eps = 1e-15; // guard only: the backtest's mid-rank PITs lie strictly inside (0, 1)
    for (auto& v : s) v = std::clamp(v, eps, 1.0 - eps);
    const std::size_t n = s.size();
    double sum = 0.0;
    for (std::size_t i = 0; i < n; ++i)
        sum += (2.0 * static_cast<double>(i) + 1.0) * (std::log(s[i]) + std::log1p(-s[n - 1 - i]));
    const double a2 = -static_cast<double>(n) - sum / static_cast<double>(n);
    return {a2, std::clamp(1.0 - ad_cdf(n, a2), 0.0, 1.0), n};
}

// ---------------------------------------------------------------------------------------------
// Cramer-von Mises. Asymptotic cdf of W^2 (Smirnov 1936; Anderson & Darling 1952, eq. 2.8):
//   F(x) = 1 / (pi sqrt(x)) sum_{j>=0} (-1)^j C(-1/2, j)... written with c_j = Gamma(j + 1/2) / (Gamma(1/2) j!)
//        = binom(2j, j) / 4^j :   F(x) = 1 / (pi sqrt x) sum_j c_j sqrt(4j + 1) e^{-z_j} K_{1/4}(z_j),
//   z_j = (4j + 1)^2 / (16 x).
// ---------------------------------------------------------------------------------------------
double cvm_cdf_asymptotic(double x) {
    if (!(x > 0.0)) return 0.0;
    double cj = 1.0, sum = 0.0;
    for (int j = 0; j < 400; ++j) {
        const double zj = (4.0 * j + 1.0) * (4.0 * j + 1.0) / (16.0 * x);
        if (zj > 300.0) break; // e^{-2 z} underflow
        const double term = cj * std::sqrt(4.0 * j + 1.0) * std::exp(-zj) * std::cyl_bessel_k(0.25, zj);
        sum += term;
        if (j > 2 && term < 1e-17 * sum) break;
        cj *= (2.0 * j + 1.0) / (2.0 * j + 2.0); // c_{j+1} = c_j (2j+1) / (2j+2)
    }
    return std::clamp(sum / (std::numbers::pi * std::sqrt(x)), 0.0, 1.0);
}

TestResult cramer_von_mises_test(const std::vector<double>& u) {
    const auto s = checked_sorted(u, "cramer_von_mises_test");
    const double n = static_cast<double>(s.size());
    double w2 = 1.0 / (12.0 * n);
    for (std::size_t i = 0; i < s.size(); ++i) {
        const double d = s[i] - (2.0 * static_cast<double>(i) + 1.0) / (2.0 * n);
        w2 += d * d;
    }
    const double w_star = std::max((w2 - 0.4 / n + 0.6 / (n * n)) * (1.0 + 1.0 / n), 0.0);
    return {w2, std::clamp(1.0 - cvm_cdf_asymptotic(w_star), 0.0, 1.0), s.size()};
}

// ---------------------------------------------------------------------------------------------
// Exceedances.
// ---------------------------------------------------------------------------------------------
double binomial_two_sided_p(std::size_t k, std::size_t n, double p0) {
    if (!(p0 > 0.0 && p0 < 1.0)) throw std::invalid_argument("binomial_two_sided_p: p0 must be in (0, 1).");
    if (k > n) throw std::invalid_argument("binomial_two_sided_p: k > n.");
    const double dn = static_cast<double>(n);
    auto log_pmf = [&](std::size_t j) {
        const double dj = static_cast<double>(j);
        return std::lgamma(dn + 1.0) - std::lgamma(dj + 1.0) - std::lgamma(dn - dj + 1.0) + dj * std::log(p0) +
               (dn - dj) * std::log1p(-p0);
    };
    const double lo = log_pmf(k);
    double p = 0.0;
    for (std::size_t j = 0; j <= n; ++j) {
        const double l = log_pmf(j);
        if (l <= lo + 1e-7) p += std::exp(l); // relative slack 1e-7 as in R's binom.test
    }
    return std::min(p, 1.0);
}

ExceedanceTest lower_exceedance_test(const std::vector<double>& u, double level) {
    if (u.empty()) throw std::invalid_argument("lower_exceedance_test: empty sample.");
    if (!(level > 0.0 && level < 0.5)) throw std::invalid_argument("exceedance test: level must be in (0, 0.5).");
    std::size_t c = 0;
    for (double v : u) {
        if (!std::isfinite(v) || v < 0.0 || v > 1.0)
            throw std::invalid_argument("lower_exceedance_test: PIT values must be finite and in [0, 1].");
        if (v < level) ++c;
    }
    return {u.size(), c, static_cast<double>(u.size()) * level, binomial_two_sided_p(c, u.size(), level)};
}

ExceedanceTest upper_exceedance_test(const std::vector<double>& u, double level) {
    if (u.empty()) throw std::invalid_argument("upper_exceedance_test: empty sample.");
    if (!(level > 0.0 && level < 0.5)) throw std::invalid_argument("exceedance test: level must be in (0, 0.5).");
    std::size_t c = 0;
    for (double v : u) {
        if (!std::isfinite(v) || v < 0.0 || v > 1.0)
            throw std::invalid_argument("upper_exceedance_test: PIT values must be finite and in [0, 1].");
        if (v > 1.0 - level) ++c;
    }
    return {u.size(), c, static_cast<double>(u.size()) * level, binomial_two_sided_p(c, u.size(), level)};
}

Light traffic_light(double p) {
    if (std::isnan(p)) return Light::NotTested;
    if (p >= 0.05) return Light::Green;
    if (p >= 0.01) return Light::Amber;
    return Light::Red;
}

const char* to_string(Light l) noexcept {
    switch (l) {
    case Light::Green: return "green";
    case Light::Amber: return "amber";
    case Light::Red: return "red";
    case Light::NotTested: return "n/a";
    }
    return "n/a";
}

} // namespace ccr::backtest
