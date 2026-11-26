#include "ccr/backtest/stats.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <random>
#include <stdexcept>
#include <vector>

using namespace ccr::backtest;

namespace {

// Composite Simpson (independent of the library's series / closed forms).
template <class F>
double simpson(F f, double lo, double hi, int n = 2000) {
    const double h = (hi - lo) / n;
    double s = f(lo) + f(hi);
    for (int i = 1; i < n; ++i) s += f(lo + i * h) * (i % 2 ? 4.0 : 2.0);
    return s * h / 3.0;
}

// Anderson & Darling (1952) series for the asymptotic cdf of A^2, with the w-integral by Simpson:
//   P(A^2 <= z) = sqrt(2 pi) / z sum_j (-1)^j Gamma(j + 1/2) (4j + 1) / (Gamma(1/2) j!) e^{-(4j+1)^2 pi^2 / (8z)}
//                 * int_0^inf exp(z / (8 (w^2 + 1)) - (4j + 1)^2 pi^2 w^2 / (8z)) dw.
double ad_cdf_series(double z) {
    const double pi = std::numbers::pi;
    double sum = 0.0, c = 1.0; // c = Gamma(j + 1/2) / (Gamma(1/2) j!)
    for (int j = 0; j < 40; ++j) {
        const double k = (4.0 * j + 1.0) * (4.0 * j + 1.0) * pi * pi / (8.0 * z);
        const double wmax = std::sqrt(60.0 / k);
        const double integral = simpson([&](double w) { return std::exp(z / (8.0 * (w * w + 1.0)) - k * w * w); }, 0.0, wmax, 4000);
        const double term = ((j % 2) ? -1.0 : 1.0) * c * (4.0 * j + 1.0) * std::exp(-k) * integral;
        sum += term;
        c *= (j + 0.5) / (j + 1.0);
    }
    return std::sqrt(2.0 * pi) / z * sum;
}

// W^2 = n int_0^1 (F_n(u) - u)^2 du and A^2 = n int_0^1 (F_n(u) - u)^2 / (u (1 - u)) du, by Simpson on each
// piece where the empirical cdf is constant.
double integral_statistic(std::vector<double> u, bool anderson) {
    std::sort(u.begin(), u.end());
    const std::size_t n = u.size();
    double total = 0.0;
    for (std::size_t i = 0; i <= n; ++i) {
        const double lo = i == 0 ? 0.0 : u[i - 1], hi = i == n ? 1.0 : u[i];
        const double f = static_cast<double>(i) / static_cast<double>(n);
        if (hi <= lo) continue;
        total += simpson(
            [&](double x) {
                const double d = (f - x) * (f - x);
                if (!anderson) return d;
                return d == 0.0 ? 0.0 : d / (x * (1.0 - x)); // the end points where F_n = u are 0/0 -> limit 0
            },
            lo, hi, 4000);
    }
    return total * static_cast<double>(n);
}

std::vector<double> uniform_sample(std::mt19937_64& g, std::size_t n) {
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<double> u(n);
    for (auto& v : u) v = U(g);
    return u;
}

// Exact Binomial(n, p) pmf by the multiplicative recursion (independent of lgamma).
std::vector<double> binomial_pmf(std::size_t n, double p) {
    std::vector<double> pm(n + 1);
    pm[0] = std::pow(1.0 - p, static_cast<double>(n));
    for (std::size_t k = 1; k <= n; ++k)
        pm[k] = pm[k - 1] * (static_cast<double>(n - k + 1) / static_cast<double>(k)) * (p / (1.0 - p));
    return pm;
}

} // namespace

// ---- 1. p-values against published tabulated values -------------------------------------------

// Kolmogorov distribution: critical values of sqrt(n) D_n as n -> infinity (Massey 1951; Numerical Recipes
// table, Smirnov): P(K > 1.224) = 0.10, P(K > 1.358) = 0.05, P(K > 1.628) = 0.01, P(K > 1.949) = 0.001.
// The tabulated lambdas have three decimals (rounding 5e-4, slope of the sf <= 0.14 per unit), so the
// p-values must agree to ~1e-4; 2e-4 allows for that.
TEST(BacktestStats, KolmogorovMatchesPublishedCriticalValues) {
    EXPECT_NEAR(kolmogorov_sf(1.224), 0.10, 2e-4);
    EXPECT_NEAR(kolmogorov_sf(1.358), 0.05, 2e-4);
    EXPECT_NEAR(kolmogorov_sf(1.628), 0.01, 2e-4);
    EXPECT_NEAR(kolmogorov_sf(1.949), 0.001, 2e-4);
    EXPECT_DOUBLE_EQ(kolmogorov_sf(0.0), 1.0);
    EXPECT_LT(kolmogorov_sf(8.0), 1e-25);
    // the two series representations (lambda below / above 1.18) agree where they meet
    EXPECT_NEAR(kolmogorov_sf(1.18 - 1e-9), kolmogorov_sf(1.18 + 1e-9), 1e-8);
}

// Anderson-Darling: asymptotic upper-tail points for a fully specified null (D'Agostino & Stephens 1986,
// Table 4.2, case 0): 10% 1.933, 5% 2.492, 2.5% 3.070, 1% 3.857. These are Stephens' 1974 approximations
// quoted to three decimals (the 2.5% point is about 0.005 off the exact value), hence the 5e-4 tolerance on the cdf.
TEST(BacktestStats, AndersonDarlingMatchesPublishedCriticalValues) {
    EXPECT_NEAR(ad_cdf_asymptotic(1.933), 0.90, 5e-4);
    EXPECT_NEAR(ad_cdf_asymptotic(2.492), 0.95, 5e-4);
    EXPECT_NEAR(ad_cdf_asymptotic(3.070), 0.975, 5e-4);
    EXPECT_NEAR(ad_cdf_asymptotic(3.857), 0.99, 5e-4);
}

// Against the exact Anderson-Darling (1952) series evaluated independently (quadrature above; converged to 1e-9).
// The coefficients of `adinf` were checked against the paper's listing, which states a maximum absolute error
// 2e-6 (z < 2) and 8e-7 (z >= 2); the measured deviation from the exact series is larger, up to 1.6e-5 (near z = 0.8),
// so the bound asserted here is 2e-5 (harmless: p-values near 0.01-0.05 are affected in the 4th digit).
TEST(BacktestStats, AndersonDarlingAsymptoticMatchesExactSeries) {
    for (double z : {0.4, 0.8, 1.2, 1.933, 2.492, 3.0, 3.857, 5.0, 7.0})
        EXPECT_NEAR(ad_cdf_asymptotic(z), ad_cdf_series(z), 2e-5) << "z = " << z;
}

// Cramer-von Mises: asymptotic upper-tail points of W^2 (Stephens 1986 in D'Agostino & Stephens, Table 4.2,
// case 0): 10% 0.347, 5% 0.461, 2.5% 0.581, 1% 0.743, 0.5% 0.869, 0.1% 1.167. Three decimals: 5e-4 on the cdf.
TEST(BacktestStats, CramerVonMisesMatchesPublishedCriticalValues) {
    EXPECT_NEAR(cvm_cdf_asymptotic(0.347), 0.90, 5e-4);
    EXPECT_NEAR(cvm_cdf_asymptotic(0.461), 0.95, 5e-4);
    EXPECT_NEAR(cvm_cdf_asymptotic(0.581), 0.975, 5e-4);
    EXPECT_NEAR(cvm_cdf_asymptotic(0.743), 0.99, 5e-4);
    EXPECT_NEAR(cvm_cdf_asymptotic(0.869), 0.995, 5e-4);
    EXPECT_NEAR(cvm_cdf_asymptotic(1.167), 0.999, 5e-4);
    EXPECT_DOUBLE_EQ(cvm_cdf_asymptotic(0.0), 0.0);
}

// The statistics themselves against independent constructions: a hand-computed KS distance, and A^2 / W^2 as
// integrals of the empirical cdf (Simpson on each constant piece).
TEST(BacktestStats, StatisticsMatchIndependentConstructions) {
    const std::vector<double> u{0.7, 0.1, 0.4};
    EXPECT_NEAR(ks_test(u).statistic, 0.3, 1e-15); // max over i of (i/n - u_(i), u_(i) - (i-1)/n): 1 - 0.7 = 0.3
    std::mt19937_64 g(5);
    for (std::size_t n : {1u, 3u, 17u, 120u}) {
        const auto s = uniform_sample(g, n);
        // Simpson error on smooth pieces ~1e-12; the A^2 integrand is singular only at the ends where it is bounded.
        EXPECT_NEAR(cramer_von_mises_test(s).statistic, integral_statistic(s, false), 1e-9) << "n=" << n;
        EXPECT_NEAR(anderson_darling_test(s).statistic, integral_statistic(s, true), 1e-7) << "n=" << n;
    }
}

// Finite-n calibration of the three p-values at n = 10 (where Stephens' / Marsaglia's corrections matter):
// 20000 replications at a fixed seed; the 5% and 1% rejection rates must lie within 4 binomial standard
// errors of nominal (4 sqrt(p (1 - p) / 20000): 0.006 and 0.0028).
TEST(BacktestStats, FiniteSampleRejectionRates) {
    std::mt19937_64 g(11);
    const int reps = 20000;
    int ks5 = 0, ad5 = 0, cvm5 = 0, ad1 = 0, cvm1 = 0;
    for (int r = 0; r < reps; ++r) {
        const auto s = uniform_sample(g, 10);
        const auto k = ks_test(s), a = anderson_darling_test(s), c = cramer_von_mises_test(s);
        ks5 += k.p_value < 0.05;
        ad5 += a.p_value < 0.05;
        cvm5 += c.p_value < 0.05;
        ad1 += a.p_value < 0.01;
        cvm1 += c.p_value < 0.01;
    }
    const double b5 = 4.0 * std::sqrt(0.05 * 0.95 / reps), b1 = 4.0 * std::sqrt(0.01 * 0.99 / reps);
    EXPECT_NEAR(ks5 / double(reps), 0.05, b5);
    EXPECT_NEAR(ad5 / double(reps), 0.05, b5);
    EXPECT_NEAR(cvm5 / double(reps), 0.05, b5);
    EXPECT_NEAR(ad1 / double(reps), 0.01, b1);
    EXPECT_NEAR(cvm1 / double(reps), 0.01, b1);
}

// 200 replications of n = 10,000 U(0,1): the number of 5% rejections of each test is Binomial(200, 0.05); fixed
// seed, and the acceptance band is the central region that leaves at most 5e-4 probability in each tail.
TEST(BacktestStats, UniformSamplesAreNotSystematicallyRejected) {
    const std::size_t reps = 200, n = 10000;
    const auto pm = binomial_pmf(reps, 0.05);
    std::size_t lo = 0, hi = reps;
    for (double c = 0.0; lo < reps && c + pm[lo] <= 5e-4; ++lo) c += pm[lo];
    for (double c = 0.0; hi > 0 && c + pm[hi] <= 5e-4; --hi) c += pm[hi];
    std::mt19937_64 g(20240607);
    std::size_t ks = 0, ad = 0, cvm = 0;
    double mean_p[3] = {0, 0, 0};
    for (std::size_t r = 0; r < reps; ++r) {
        const auto s = uniform_sample(g, n);
        const double pk = ks_test(s).p_value, pa = anderson_darling_test(s).p_value, pc = cramer_von_mises_test(s).p_value;
        ks += pk < 0.05;
        ad += pa < 0.05;
        cvm += pc < 0.05;
        mean_p[0] += pk / reps;
        mean_p[1] += pa / reps;
        mean_p[2] += pc / reps;
    }
    EXPECT_GE(ks, lo) << "bounds " << lo << ".." << hi;
    EXPECT_LE(ks, hi);
    EXPECT_GE(ad, lo);
    EXPECT_LE(ad, hi);
    EXPECT_GE(cvm, lo);
    EXPECT_LE(cvm, hi);
    // p is U(0,1) under the null: mean 1/2, standard error 1/sqrt(12 * 200) = 0.0204; 4.5 standard errors.
    for (double m : mean_p) EXPECT_NEAR(m, 0.5, 0.092);
}

// Beta(2,2) (the median of three uniforms) is not uniform: all three tests reject at n = 10,000.
TEST(BacktestStats, Beta22SamplesAreRejected) {
    std::mt19937_64 g(3);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<double> s(10000);
    for (auto& v : s) {
        double a = U(g), b = U(g), c = U(g);
        v = std::max(std::min(a, b), std::min(std::max(a, b), c));
    }
    EXPECT_LT(ks_test(s).p_value, 1e-10);
    // Marsaglia & Marsaglia's finite-n correction is only accurate to ~1e-7 absolute in the far tail, so AD gets 1e-6.
    EXPECT_LT(anderson_darling_test(s).p_value, 1e-6);
    EXPECT_LT(cramer_von_mises_test(s).p_value, 1e-10);
    EXPECT_EQ(traffic_light(anderson_darling_test(s).p_value), Light::Red);
}

// ---- exceedances and the traffic light ---------------------------------------------------------

TEST(BacktestStats, BinomialTwoSidedPValue) {
    // n = 100, p0 = 0.01: P(0) = 0.99^100 < P(1) so the outcomes no likelier than 0 are {0, 2, 3, ...}:
    // p = 1 - P(1) = 1 - 100 * 0.01 * 0.99^99.
    EXPECT_NEAR(binomial_two_sided_p(0, 100, 0.01), 1.0 - 100 * 0.01 * std::pow(0.99, 99), 1e-12);
    // k = 5: only the upper tail P(X >= 5) is no likelier (P(4) > P(5) > P(6)); sum by recursion.
    const auto pm = binomial_pmf(100, 0.01);
    double upper = 0.0;
    for (std::size_t k = 5; k <= 100; ++k) upper += pm[k];
    EXPECT_NEAR(binomial_two_sided_p(5, 100, 0.01), upper, 1e-12);
    // the mode has p-value 1
    EXPECT_NEAR(binomial_two_sided_p(1, 100, 0.01), 1.0, 1e-12);
    // symmetric case p0 = 0.5, n = 10, k = 2: 2 * P(X <= 2) = 2 * 56 / 1024
    EXPECT_NEAR(binomial_two_sided_p(2, 10, 0.5), 112.0 / 1024.0, 1e-12);
    EXPECT_THROW((void)binomial_two_sided_p(11, 10, 0.5), std::invalid_argument);
    EXPECT_THROW((void)binomial_two_sided_p(1, 10, 0.0), std::invalid_argument);
    EXPECT_THROW((void)binomial_two_sided_p(1, 10, 1.0), std::invalid_argument);
}

TEST(BacktestStats, ExceedanceCounts) {
    std::vector<double> u(200, 0.5);
    u[0] = 0.0;   // < 0.01
    u[1] = 0.009; // < 0.01
    u[2] = 0.01;  // not an exceedance (strict)
    u[3] = 0.991; // > 0.99
    u[4] = 0.99;  // not an exceedance (strict)
    u[5] = 1.0;   // > 0.99
    u[6] = 0.995; // > 0.99
    const auto lo = lower_exceedance_test(u), up = upper_exceedance_test(u);
    EXPECT_EQ(lo.count, 2u);
    EXPECT_EQ(up.count, 3u);
    EXPECT_EQ(lo.n, 200u);
    EXPECT_DOUBLE_EQ(lo.expected, 2.0);
    EXPECT_NEAR(lo.p_value, binomial_two_sided_p(2, 200, 0.01), 1e-15);
    EXPECT_NEAR(up.p_value, binomial_two_sided_p(3, 200, 0.01), 1e-15);
    EXPECT_EQ(lower_exceedance_test(u, 0.05).count, 3u); // 0.01 now counts
}

TEST(BacktestStats, TrafficLightThresholds) {
    EXPECT_EQ(traffic_light(1.0), Light::Green);
    EXPECT_EQ(traffic_light(0.05), Light::Green);
    EXPECT_EQ(traffic_light(0.0499), Light::Amber);
    EXPECT_EQ(traffic_light(0.01), Light::Amber);
    EXPECT_EQ(traffic_light(0.0099), Light::Red);
    EXPECT_EQ(traffic_light(0.0), Light::Red);
    EXPECT_EQ(traffic_light(std::numeric_limits<double>::quiet_NaN()), Light::NotTested);
    EXPECT_STREQ(to_string(Light::Amber), "amber");
}

// ---- input validation ------------------------------------------------------------------------

TEST(BacktestStats, RejectsBadSamples) {
    const std::vector<double> empty, neg{0.5, -0.1}, big{0.5, 1.1}, nan{0.5, std::numeric_limits<double>::quiet_NaN()};
    for (const auto* s : {&empty, &neg, &big, &nan}) {
        EXPECT_THROW((void)ks_test(*s), std::invalid_argument);
        EXPECT_THROW((void)anderson_darling_test(*s), std::invalid_argument);
        EXPECT_THROW((void)cramer_von_mises_test(*s), std::invalid_argument);
        EXPECT_THROW((void)lower_exceedance_test(*s), std::invalid_argument);
        EXPECT_THROW((void)upper_exceedance_test(*s), std::invalid_argument);
    }
    const std::vector<double> ok{0.2, 0.8};
    EXPECT_THROW((void)lower_exceedance_test(ok, 0.0), std::invalid_argument);
    EXPECT_THROW((void)upper_exceedance_test(ok, 0.5), std::invalid_argument);
    // PITs of exactly 0 or 1 give a huge finite AD statistic, not NaN / inf
    const auto r = anderson_darling_test({0.0, 0.3, 1.0});
    EXPECT_TRUE(std::isfinite(r.statistic));
    EXPECT_LT(r.p_value, 1e-3);
}
