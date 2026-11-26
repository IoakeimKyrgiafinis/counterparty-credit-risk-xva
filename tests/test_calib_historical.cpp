#include "ccr/calib/g2pp_historical.hpp"
#include "ccr/curve/discount_curve.hpp"
#include "ccr/market/treasury_history.hpp"
#include "ccr/math/normal.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ccr;

namespace {
const std::vector<double> kTenors{1, 2, 5, 10, 30};
constexpr double kDt = 1.0 / 252.0;
const model::G2ppParams kTruth{0.8, 0.03, 0.012, 0.009, -0.8};

// Simulates N daily steps of the exact (x, y) OU transition and returns the zero-yield history at
// kTenors (factor part only: the deterministic part of z is not random and drops out of covariances).
market::ZeroYieldHistory simulate_history(const model::G2ppParams& p, int n_steps, std::uint64_t seed) {
    std::mt19937_64 g(seed);
    std::uniform_real_distribution<double> u(1e-12, 1.0 - 1e-12);
    const double ea = std::exp(-p.a * kDt), eb = std::exp(-p.b * kDt);
    const double vx = p.sigma * p.sigma * (1 - ea * ea) / (2 * p.a);
    const double vy = p.eta * p.eta * (1 - eb * eb) / (2 * p.b);
    const double c = p.rho * p.sigma * p.eta * (1 - ea * eb) / (p.a + p.b) / std::sqrt(vx * vy);
    market::ZeroYieldHistory h;
    h.tenors = kTenors;
    double x = 0.0, y = 0.0;
    for (int t = 0; t <= n_steps; ++t) {
        std::vector<double> z;
        for (double tau : kTenors)
            z.push_back((1 - std::exp(-p.a * tau)) / (p.a * tau) * x + (1 - std::exp(-p.b * tau)) / (p.b * tau) * y);
        h.yields.push_back(std::move(z));
        const double z1 = math::inv_norm_cdf(u(g)), z2 = math::inv_norm_cdf(u(g));
        x = ea * x + std::sqrt(vx) * z1;
        y = eb * y + std::sqrt(vy) * (c * z1 + std::sqrt(1 - c * c) * z2);
    }
    return h;
}

// Composite Simpson on [0, dt] (independent of the closed-form OU covariances).
template <class F>
double simpson(F f, double lo, double hi, int n = 200) {
    const double h = (hi - lo) / n;
    double s = f(lo) + f(hi);
    for (int i = 1; i < n; ++i) s += f(lo + i * h) * (i % 2 ? 4.0 : 2.0);
    return s * h / 3.0;
}
} // namespace

// The model covariance against an independent construction: loadings dz/dx, dz/dy by central finite
// differences of the G2++ closed-form bond price, factor covariances by numerical integration.
TEST(HistoricalFit, ModelCovarianceMatchesIndependentConstruction) {
    const auto curve = test::sample_curve();
    const auto p = test::typical_params();
    const model::G2pp m(curve, p);
    const double dt = 5.0 / 252.0; // a longer step so that mean reversion inside the step matters
    const double vxx = simpson([&](double s) { return p.sigma * p.sigma * std::exp(-2 * p.a * s); }, 0, dt);
    const double vyy = simpson([&](double s) { return p.eta * p.eta * std::exp(-2 * p.b * s); }, 0, dt);
    const double vxy = simpson([&](double s) { return p.rho * p.sigma * p.eta * std::exp(-(p.a + p.b) * s); }, 0, dt);
    const double h = 1e-5;
    std::vector<double> la, lb;
    for (double tau : kTenors) {
        auto z = [&](double x, double y) { return -std::log(m.zcb(0.0, tau, x, y)) / tau; };
        la.push_back((z(h, 0) - z(-h, 0)) / (2 * h));
        lb.push_back((z(0, h) - z(0, -h)) / (2 * h));
    }
    const auto c = calib::g2pp_yield_change_cov(p, kTenors, dt);
    for (std::size_t i = 0; i < kTenors.size(); ++i)
        for (std::size_t j = 0; j < kTenors.size(); ++j) {
            const double ref = la[i] * la[j] * vxx + lb[i] * lb[j] * vyy + (la[i] * lb[j] + lb[i] * la[j]) * vxy;
            // FD error O(h^2) on z (affine, so ~ rounding 1e-16/h ~ 1e-11 relative); Simpson O(dt^4).
            EXPECT_NEAR(c[i][j], ref, 1e-8 * std::abs(ref)) << i << "," << j;
        }
}

TEST(HistoricalFit, RecoversParametersFromExactCovariance) {
    const auto s = calib::g2pp_yield_change_cov(kTruth, kTenors, kDt);
    const auto f = calib::fit_g2pp_yield_covariance(kTenors, s, 1000);
    std::printf("[exact] a=%.6g b=%.6g sigma=%.6g eta=%.6g rho=%.6f rmse_corr=%.2e status=%s\n", f.params.a, f.params.b,
                f.params.sigma, f.params.eta, f.params.rho, f.rmse_corr, calib::to_string(f.status));
    EXPECT_NEAR(f.params.a, kTruth.a, 1e-5 * kTruth.a);
    EXPECT_NEAR(f.params.b, kTruth.b, 1e-5 * kTruth.b);
    EXPECT_NEAR(f.params.sigma, kTruth.sigma, 1e-5 * kTruth.sigma);
    EXPECT_NEAR(f.params.eta, kTruth.eta, 1e-5 * kTruth.eta);
    EXPECT_NEAR(f.params.rho, kTruth.rho, 1e-5);
    EXPECT_LT(f.rmse_corr, 1e-8);
    EXPECT_TRUE(f.at_bound.empty());
}

// Three years of simulated daily changes. Tolerances are 4 standard deviations measured over 40 seeds
// (sd: rho 0.011, sigma 2.7%, eta 2.7%; a and b are recovered to ~1e-8 because simulated two-factor
// changes have an exactly rank-2 covariance whose eigenvectors fix the loadings).
TEST(HistoricalFit, RecoversParametersFromSimulatedHistory) {
    const auto h = simulate_history(kTruth, 750, 2026);
    const auto f = calib::fit_g2pp_history(h);
    std::printf("[simulated] a=%.6g b=%.6g sigma=%.6g eta=%.6g rho=%.5f rmse_corr=%.2e n_obs=%zu\n", f.params.a,
                f.params.b, f.params.sigma, f.params.eta, f.params.rho, f.rmse_corr, f.n_obs);
    EXPECT_EQ(f.n_obs, 750u);
    EXPECT_NEAR(f.params.a, kTruth.a, 1e-3 * kTruth.a);
    EXPECT_NEAR(f.params.b, kTruth.b, 1e-3 * kTruth.b);
    EXPECT_NEAR(f.params.sigma, kTruth.sigma, 4 * 0.027 * kTruth.sigma);
    EXPECT_NEAR(f.params.eta, kTruth.eta, 4 * 0.027 * kTruth.eta);
    EXPECT_NEAR(f.params.rho, kTruth.rho, 4 * 0.011);
    // the sample covariance it reports is the unbiased one of the changes
    double m0 = 0, v0 = 0;
    for (std::size_t t = 0; t + 1 < h.yields.size(); ++t) m0 += h.yields[t + 1][0] - h.yields[t][0];
    m0 /= 750.0;
    for (std::size_t t = 0; t + 1 < h.yields.size(); ++t) v0 += std::pow(h.yields[t + 1][0] - h.yields[t][0] - m0, 2);
    EXPECT_NEAR(f.sample_cov[0][0], v0 / 749.0, 1e-15);
}

// Extra starts only add candidates: an empty list is the default fit bit for bit, and a non-empty list never ends worse.
TEST(HistoricalFit, ExtraStartsNeverMakeTheFitWorse) {
    const auto h = simulate_history(kTruth, 750, 2026);
    const calib::HistoricalFitOptions plain;
    ASSERT_TRUE(plain.extra_starts.empty());
    calib::HistoricalFitOptions empty_list = plain;
    empty_list.extra_starts.clear();
    const auto f0 = calib::fit_g2pp_history(h, plain);
    const auto f1 = calib::fit_g2pp_history(h, empty_list);
    EXPECT_EQ(f0.params.a, f1.params.a);
    EXPECT_EQ(f0.params.sigma, f1.params.sigma);
    EXPECT_EQ(f0.params.rho, f1.params.rho);
    EXPECT_EQ(f0.rmse_corr, f1.rmse_corr);
    calib::HistoricalFitOptions more = plain;
    more.extra_starts = {{0.3, 0.03, 0.01, 0.008, -0.6}, {0.8, 0.08, 0.01, 0.01, -0.8}};
    const auto f2 = calib::fit_g2pp_history(h, more);
    EXPECT_LE(f2.rmse_corr, f0.rmse_corr);
    more.extra_starts = {{9.0, 0.03, 0.01, 0.008, -0.6}}; // outside the bounds: rejected like any start
    EXPECT_THROW((void)calib::fit_g2pp_history(h, more), std::invalid_argument);
}

TEST(HistoricalFit, InputsAreValidated) {
    const auto s = calib::g2pp_yield_change_cov(kTruth, kTenors, kDt);
    EXPECT_THROW((void)calib::fit_g2pp_yield_covariance({1, 2}, {{1, 0}, {0, 1}}, 10), std::invalid_argument);
    EXPECT_THROW((void)calib::fit_g2pp_yield_covariance({1, 2, 5}, s, 10), std::invalid_argument); // size mismatch
    auto bad = s;
    bad[2][2] = 0.0;
    EXPECT_THROW((void)calib::fit_g2pp_yield_covariance(kTenors, bad, 10), std::invalid_argument);
    calib::HistoricalFitOptions o;
    o.dt = 0.0;
    EXPECT_THROW((void)calib::fit_g2pp_yield_covariance(kTenors, s, 10, o), std::invalid_argument);
    auto h = simulate_history(kTruth, 20, 1);
    EXPECT_THROW((void)calib::fit_g2pp_history(h), std::invalid_argument); // < 30 changes
}

TEST(TreasuryHistory, LoadsZeroYieldsInWindowAndSkipsShortRows) {
    const std::string path = (std::filesystem::temp_directory_path() / "ccr_tmp_treasury.csv").string();
    {
        std::ofstream out(path);
        // same header as data/treasury_par.csv (python/treasury_history.py); synthetic numbers
        out << "date,1M,2M,3M,4M,6M,1Y,2Y,3Y,5Y,7Y,10Y,20Y,30Y\n"
            << "2024-01-02,5.55,5.54,5.46,5.41,5.24,4.80,4.33,4.09,3.93,3.95,3.95,4.25,4.08\n" // before window
            << "2024-01-03,5.54,5.52,5.44,5.40,5.23,4.79,4.33,4.08,3.91,3.93,3.91,4.20,4.05\n"
            << "2024-01-04,5.56,,5.48,,5.26,4.84,4.38,4.14,3.99,4.02,3.99,4.28,4.13\n"      // 2M / 4M missing
            << "2024-01-05,5.55,5.53,5.46,5.41,5.25,4.85,4.40,4.18,4.03,4.05,4.05,4.35,\n"  // no 30Y -> skipped
            << "2024-01-08,5.54,5.52,5.44,5.39,5.21,4.80,4.36,4.13,3.97,4.00,4.01,4.31,4.17\n";
    }
    const std::vector<double> tenors{1, 5, 30};
    const auto h = market::load_treasury_zero_history(path, tenors, {2024, 1, 3}, {2024, 12, 31});
    EXPECT_EQ(h.rows_in_window, 4u);
    EXPECT_EQ(h.rows_skipped, 1u);
    ASSERT_EQ(h.dates.size(), 3u);
    EXPECT_EQ(market::to_iso(h.dates[1]), "2024-01-04");
    EXPECT_EQ(market::to_iso(h.dates[2]), "2024-01-08");
    // Row 2024-01-04 rebuilt by hand: only the quoted tenors enter the bootstrap.
    const std::vector<double> ts{1.0 / 12, 3.0 / 12, 6.0 / 12, 1, 2, 3, 5, 7, 10, 20, 30};
    const std::vector<double> ys{.0556, .0548, .0526, .0484, .0438, .0414, .0399, .0402, .0399, .0428, .0413};
    const auto c = curve::bootstrap_par_curve(ts, ys, 2);
    for (std::size_t k = 0; k < tenors.size(); ++k)
        EXPECT_NEAR(h.yields[1][k], -std::log(c.df(tenors[k])) / tenors[k], 1e-15) << tenors[k];
    // a flat-ish 1y par yield of 4.84% semi-annual is a continuous zero yield of about 2 ln(1 + c/2)
    EXPECT_NEAR(h.yields[1][0], 2 * std::log(1 + 0.0484 / 2), 2e-4); // bills feed the 6m DF: ~bp agreement
    std::remove(path.c_str());
}

TEST(TreasuryHistory, MalformedInputThrows) {
    const std::string path = (std::filesystem::temp_directory_path() / "ccr_tmp_treasury_bad.csv").string();
    {
        std::ofstream out(path);
        out << "date,1Y,10Y\n2024-01-03,4.79,x.9\n";
    }
    EXPECT_THROW((void)market::load_treasury_zero_history(path, {1}, {2024, 1, 1}, {2024, 12, 31}),
                 std::invalid_argument);
    {
        std::ofstream out(path);
        out << "day,1Y,10Y\n2024-01-03,4.79,3.9\n";
    }
    EXPECT_THROW((void)market::load_treasury_zero_history(path, {1}, {2024, 1, 1}, {2024, 12, 31}),
                 std::invalid_argument);
    std::remove(path.c_str());
    EXPECT_THROW((void)market::load_treasury_zero_history(path, {1}, {2024, 1, 1}, {2024, 12, 31}),
                 std::invalid_argument); // missing file
    EXPECT_THROW((void)market::load_treasury_zero_history(path, {}, {2024, 1, 1}, {2024, 12, 31}),
                 std::invalid_argument);
}
