#pragma once
// Goodness-of-fit statistics for probability integral transforms (PITs) u_i in [0, 1] that should be
// iid U(0, 1) when the forecast distribution is right. All p-values are upper-tail ("the data are
// at least this far from uniform").
//
//  * Kolmogorov-Smirnov: D = sup |F_n - u|; p = Q_KS(lambda) with lambda = D (sqrt(n) + 0.12 +
//    0.11 / sqrt(n)), Stephens' finite-n modification (Stephens 1970; Numerical Recipes sec. 14.3),
//    Q_KS the asymptotic Kolmogorov survival function.
//  * Anderson-Darling: A^2 = -n - (1/n) sum (2i - 1) [ln u_(i) + ln(1 - u_(n+1-i))]; p = 1 - AD(n, A^2)
//    with the Marsaglia & Marsaglia (2004), "Evaluating the Anderson-Darling distribution", J. Stat.
//    Software 9(2): `adinf` (asymptotic cdf, max abs error 2e-6) plus their finite-n correction `errfix`.
//  * Cramer-von Mises: W^2 = 1 / (12 n) + sum (u_(i) - (2i - 1) / (2n))^2; Stephens' modification
//    W*^2 = (W^2 - 0.4 / n + 0.6 / n^2) (1 + 1 / n) (D'Agostino & Stephens 1986, "Goodness-of-Fit
//    Techniques", Table 4.2, case 0) is referred to the exact asymptotic distribution of W^2 given by
//    the Smirnov / Anderson & Darling (1952) Bessel-function series.
//  * Exceedances: the number of u < 0.01 (lower) and u > 0.99 (upper) against Binomial(n, 0.01), with
//    an exact two-sided p-value (R's binom.test rule: add every outcome no more likely than the
//    observed one).
#include <cstddef>
#include <vector>

namespace ccr::backtest {

struct TestResult {
    double statistic{};
    double p_value{};
    std::size_t n{};
};

// Asymptotic distributions (n -> infinity).
[[nodiscard]] double kolmogorov_sf(double lambda);       // P(sqrt(n) D > lambda)
[[nodiscard]] double ad_cdf_asymptotic(double z);        // P(A^2 <= z), Marsaglia & Marsaglia adinf
[[nodiscard]] double ad_cdf(std::size_t n, double z);    // adinf + errfix
[[nodiscard]] double cvm_cdf_asymptotic(double x);       // P(W^2 <= x), Smirnov series

// Statistics and p-values. u need not be sorted; throws std::invalid_argument on an empty sample or a
// value that is not finite or outside [0, 1]. For AD, u is clamped to [1e-15, 1 - 1e-15] as a guard so
// that a PIT of exactly 0 or 1 gives a large (finite) statistic instead of infinity; the backtest's own
// PITs are mid-rank and never reach 0 or 1.
[[nodiscard]] TestResult ks_test(const std::vector<double>& u);
[[nodiscard]] TestResult anderson_darling_test(const std::vector<double>& u);
[[nodiscard]] TestResult cramer_von_mises_test(const std::vector<double>& u);

struct ExceedanceTest {
    std::size_t n{};
    std::size_t count{};   // observed exceedances
    double expected{};     // n * level
    double p_value{};      // exact two-sided binomial
};

// Exact two-sided binomial p-value for k successes in n trials with success probability p0 in (0, 1).
[[nodiscard]] double binomial_two_sided_p(std::size_t k, std::size_t n, double p0);

// Count of u < level (lower) or u > 1 - level (upper), level in (0, 0.5), vs Binomial(n, level).
[[nodiscard]] ExceedanceTest lower_exceedance_test(const std::vector<double>& u, double level = 0.01);
[[nodiscard]] ExceedanceTest upper_exceedance_test(const std::vector<double>& u, double level = 0.01);

enum class Light { Green, Amber, Red, NotTested };

// Green p >= 0.05, amber 0.01 <= p < 0.05, red p < 0.01 (NaN -> NotTested).
[[nodiscard]] Light traffic_light(double p_value);
[[nodiscard]] const char* to_string(Light l) noexcept;

} // namespace ccr::backtest
