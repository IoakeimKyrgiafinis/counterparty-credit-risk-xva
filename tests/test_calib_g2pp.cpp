#include "ccr/calib/g2pp_calibrator.hpp"
#include "ccr/market/market_data.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <stdexcept>

using namespace ccr;

namespace {
const double kExp[] = {1, 2, 3, 5, 7, 10};
const double kTen[] = {1, 2, 5, 10};

template <class F>
std::vector<market::SwaptionVolQuote> surface(F vol) {
    std::vector<market::SwaptionVolQuote> q;
    for (double e : kExp)
        for (double t : kTen) q.push_back({e, t, vol(e, t)});
    return q;
}

// Box position on the calibrator's mapped scale (log for positive parameters), in [0, 1].
double frac_log(double v, double lo, double hi) { return std::log(v / lo) / std::log(hi / lo); }

// Checks shared by every calibration result: parameters inside the box, the at_bound list agrees
// with the actual positions (0.1% of the mapped box width), a Converged status really has a small
// gradient measure, and the calibrated model reproduces the curve and passes the MC martingale test.
void check_honest_result(const curve::DiscountCurve& curve, const calib::CalibrationResult& r,
                         const calib::CalibrationOptions& opt = {}) {
    const auto& bd = opt.bounds;
    const auto& p = r.params;
    EXPECT_GE(p.a, bd.mr_min);
    EXPECT_LE(p.a, bd.mr_max);
    EXPECT_GE(p.b, bd.mr_min);
    EXPECT_LE(p.b, bd.mr_max);
    EXPECT_GE(p.sigma, bd.vol_min);
    EXPECT_LE(p.sigma, bd.vol_max);
    EXPECT_GE(p.eta, bd.vol_min);
    EXPECT_LE(p.eta, bd.vol_max);
    EXPECT_LE(std::abs(p.rho), bd.rho_max);
    auto listed = [&](const char* n) { return std::find(r.at_bound.begin(), r.at_bound.end(), n) != r.at_bound.end(); };
    auto near_edge = [](double f) { return f < 1e-3 || f > 1.0 - 1e-3; };
    EXPECT_EQ(listed("a"), near_edge(frac_log(p.a, bd.mr_min, bd.mr_max)));
    EXPECT_EQ(listed("b"), near_edge(frac_log(p.b, bd.mr_min, bd.mr_max)));
    EXPECT_EQ(listed("sigma"), near_edge(frac_log(p.sigma, bd.vol_min, bd.vol_max)));
    EXPECT_EQ(listed("eta"), near_edge(frac_log(p.eta, bd.vol_min, bd.vol_max)));
    EXPECT_EQ(listed("rho"), near_edge(0.5 * (p.rho / bd.rho_max + 1.0)));
    EXPECT_EQ(r.converged, r.status == calib::CalibrationStatus::Converged);
    // Converged means the LM gradient test held, or a zero-residual fit (cost down by 1e-20).
    if (r.converged) EXPECT_TRUE(r.gradient_measure <= opt.gtol || r.rmse_bp < 1e-8) << r.gradient_measure;

    const model::G2pp m(curve, p);
    for (double T : {1.0, 7.5, 30.0}) EXPECT_NEAR(m.zcb(0.0, T, 0.0, 0.0), curve.df(T), 1e-14); // spec 2
    std::vector<double> grid{0.0};
    for (int k = 1; k <= 30; ++k) grid.push_back(k);
    const sim::G2ppSimulator simr(m, grid);
    sim::SimConfig cfg;
    cfg.n_paths = 20000;
    cfg.seed = 77;
    const auto sc = simr.simulate(cfg);
    for (std::size_t k = 5; k < sc.n_dates(); k += 5) {
        test::Stats st;
        for (std::size_t q = 0; q < sc.n_paths; ++q) st.add(sc.disc_at(k, q));
        EXPECT_NEAR(st.mean(), curve.df(sc.grid[k]), 4.0 * st.se()) << sc.grid[k]; // 4 s.e.
    }
}

void print(const char* tag, const calib::CalibrationResult& r) {
    std::printf("[%s] rmse %.4f bp, status %s (gm %.1e), a=%.5g b=%.5g sigma=%.5g eta=%.5g rho=%.5f, at bound:", tag,
                r.rmse_bp, calib::to_string(r.status), r.gradient_measure, r.params.a, r.params.b, r.params.sigma,
                r.params.eta, r.params.rho);
    for (const auto& n : r.at_bound) std::printf(" %s", n.c_str());
    std::printf("\n");
}
} // namespace

TEST(Calibration, RecoversSyntheticVolsFromKnownParameters) {
    const auto curve = test::sample_curve();
    const model::G2ppParams truth{0.3, 0.02, 0.016, 0.010, -0.5};
    const model::G2pp m(curve, truth);
    const auto quotes = surface([&](double e, double t) { return calib::g2pp_atm_normal_vol_bp(m, e, t, 1, 1e-12); });
    const auto res = calib::calibrate_g2pp(curve, quotes);
    print("recovery", res);
    // Spec 8: < 0.05 bp RMSE on noise-free synthetic data.
    EXPECT_LT(res.rmse_bp, 0.05);
    ASSERT_EQ(res.errors_bp.size(), quotes.size());
    EXPECT_TRUE(res.converged);
    EXPECT_TRUE(res.at_bound.empty());
    check_honest_result(curve, res);
}

TEST(Calibration, FitsFixtureSurface) {
    const auto curve = test::sample_curve();
    const auto quotes = market::load_swaption_vols_csv(CCR_MARKET_DIR "/sample_swaption_normal_vols.csv");
    ASSERT_EQ(quotes.size(), 24u);
    const auto t0 = std::chrono::steady_clock::now();
    const auto res = calib::calibrate_g2pp(curve, quotes);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("[fixture] %.3f s, iters %d\n", secs, res.iterations);
    print("fixture", res);
    EXPECT_LT(res.rmse_bp, 5.0); // spec 8
    EXPECT_TRUE(res.converged);
    EXPECT_TRUE(res.at_bound.empty()); // interior fit
    EXPECT_GT(res.params.a, res.params.b); // labelling convention
    double ss = 0.0;
    for (std::size_t i = 0; i < quotes.size(); ++i) {
        EXPECT_NEAR(res.errors_bp[i], res.model_vols_bp[i] - quotes[i].normal_vol_bp, 1e-12);
        ss += res.errors_bp[i] * res.errors_bp[i];
    }
    EXPECT_NEAR(res.rmse_bp, std::sqrt(ss / 24.0), 1e-12);
    check_honest_result(curve, res);
#ifdef NDEBUG
    EXPECT_LT(secs, 2.0); // spec budget (Release only)
#endif
}

TEST(Calibration, FlatSurfaceStaysInBoxWithHonestStatus) {
    // Reviewer repro: a flat 90 bp surface drove b to 3.2e-96 under the old unbounded map.
    const auto curve = test::sample_curve();
    const auto res = calib::calibrate_g2pp(curve, surface([](double, double) { return 90.0; }));
    print("flat90", res);
    check_honest_result(curve, res);
    EXPECT_LT(res.rmse_bp, 5.0);
}

TEST(Calibration, HumpedSurfaceStaysInBoxWithHonestStatus) {
    // Reviewer repro: a humped surface gave b = 1.17e-13 with converged = 1.
    const auto curve = test::sample_curve();
    const auto res = calib::calibrate_g2pp(
        curve, surface([](double e, double t) { return 80.0 + 25.0 * std::exp(-std::pow(std::log(e / 3.0), 2)) - t; }));
    print("hump", res);
    check_honest_result(curve, res);
}

TEST(Calibration, RhoToOneSurfaceIsFlaggedNotSilent) {
    // The first hand-made fixture (downward sloping in expiry and tenor) pushed rho to +1 with the
    // unbounded map. Now rho must stay inside the box and, if it sits at the edge, be flagged.
    static const double v[6][4] = {{118, 115, 108, 101}, {114, 112, 106, 99}, {111, 109, 104, 97},
                                   {105, 104, 99, 93},   {99, 98, 95, 89},    {92, 91, 88, 83}};
    std::vector<market::SwaptionVolQuote> q;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 4; ++j) q.push_back({kExp[i], kTen[j], v[i][j]});
    const auto curve = test::sample_curve();
    const auto res = calib::calibrate_g2pp(curve, q);
    print("rho->1 surface", res);
    check_honest_result(curve, res); // includes: |rho| <= 0.999 and at_bound matches positions
}

TEST(Calibration, BadSingleStartsAreNotSilentlyConverged) {
    // Reviewer repros, run as single starts on the fixture. Invariant: a poor fit (> 5 bp RMSE) is
    // never reported as a clean interior convergence; it is Stalled / MaxIter or bound-flagged.
    const auto curve = test::sample_curve();
    const auto quotes = market::load_swaption_vols_csv(CCR_MARKET_DIR "/sample_swaption_normal_vols.csv");
    const model::G2ppParams starts[] = {
        {0.01, 0.011, 0.001, 0.001, 0.0}, {4.99, 4.9, 0.1, 0.1, 0.99}, {3.0, 0.001, 0.05, 0.002, 0.95}};
    for (std::size_t i = 0; i < 3; ++i) {
        calib::CalibrationOptions opt;
        opt.starts = {starts[i]};
        const auto res = calib::calibrate_g2pp(curve, quotes, opt);
        print("bad start", res);
        check_honest_result(curve, res, opt);
        EXPECT_FALSE(res.converged && res.at_bound.empty() && res.rmse_bp > 5.0) << i;
        if (i == 0) EXPECT_FALSE(res.converged); // old code: RMSE 61 bp with converged = 1
    }
    // A run cut short by the iteration limit reports MaxIter, not convergence.
    calib::CalibrationOptions opt;
    opt.starts = {{0.5, 0.05, 0.01, 0.008, -0.7}};
    opt.max_iter = 1;
    const auto res = calib::calibrate_g2pp(curve, quotes, opt);
    EXPECT_EQ(res.status, calib::CalibrationStatus::MaxIter);
    EXPECT_FALSE(res.converged);
}

TEST(Calibration, BoundsAndStartsAreValidated) {
    const auto curve = test::sample_curve();
    const auto quotes = market::load_swaption_vols_csv(CCR_MARKET_DIR "/sample_swaption_normal_vols.csv");
    calib::CalibrationOptions opt;
    opt.starts = {{6.0, 0.05, 0.01, 0.008, -0.7}}; // a above mr_max = 5
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, quotes, opt), std::invalid_argument);
    opt.starts = {{0.5, 0.05, 0.01, 0.008, 0.9995}}; // |rho| above rho_max
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, quotes, opt), std::invalid_argument);
    opt.starts.clear();
    opt.bounds.mr_min = 1.0;
    opt.bounds.mr_max = 0.5;
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, quotes, opt), std::invalid_argument);
    opt.bounds = {};
    opt.bounds.rho_max = 1.0;
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, quotes, opt), std::invalid_argument);
}

TEST(Calibration, InvalidQuotesThrow) {
    const auto curve = test::sample_curve();
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, {}), std::invalid_argument);
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, {{1.0, 2.0, -80.0}}), std::invalid_argument);
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, {{0.0, 2.0, 80.0}}), std::invalid_argument);
}

TEST(Calibration, FewerThanFiveQuotesThrow) {
    const auto curve = test::sample_curve();
    const model::G2pp m(curve, {0.3, 0.02, 0.016, 0.010, -0.5});
    auto q = surface([&](double e, double t) { return calib::g2pp_atm_normal_vol_bp(m, e, t, 1, 1e-12); });
    q.resize(4); // 5 parameters need at least 5 quotes
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, q), std::invalid_argument);
}

TEST(Calibration, AcceptsGridWithMissingCellsFromCsv) {
    const auto curve = test::sample_curve();
    const model::G2ppParams truth{0.3, 0.02, 0.016, 0.010, -0.5};
    const model::G2pp m(curve, truth);
    // 15 of the 24 grid cells are quoted (a typical sparse DTCC grid); the rest are empty / NA.
    const auto full = surface([&](double e, double t) { return calib::g2pp_atm_normal_vol_bp(m, e, t, 1, 1e-12); });
    const std::string path = (std::filesystem::temp_directory_path() / "ccr_tmp_calib_missing.csv").string();
    {
        std::ofstream out(path);
        out.precision(17);
        out << "expiry_years,tenor_years,normal_vol_bp,count\n";
        for (std::size_t i = 0; i < full.size(); ++i) {
            out << full[i].expiry << ',' << full[i].tenor << ',';
            if (i % 8 < 5) out << full[i].normal_vol_bp << ',' << 3 + i << '\n'; // 5 of every 8 cells: 15 in all
            else out << (i % 2 ? "NA" : "") << ",0\n";
        }
    }
    const auto quotes = market::load_swaption_vols_csv(path);
    std::remove(path.c_str());
    ASSERT_EQ(quotes.size(), 15u);
    const auto res = calib::calibrate_g2pp(curve, quotes);
    print("missing-cells", res);
    EXPECT_LT(res.rmse_bp, 0.1); // noise-free data generated by the model itself
    EXPECT_EQ(res.errors_bp.size(), 15u);
}

namespace {
// Model surface from known parameters with deterministic +-3 bp "trade noise", so that the fit has
// non-zero residuals and the weighting changes the answer.
std::vector<market::SwaptionVolQuote> noisy_surface(const curve::DiscountCurve& curve) {
    const model::G2pp m(curve, {0.3, 0.02, 0.016, 0.010, -0.5});
    auto q = surface([&](double e, double t) { return calib::g2pp_atm_normal_vol_bp(m, e, t, 1, 1e-12); });
    for (std::size_t i = 0; i < q.size(); ++i) q[i].normal_vol_bp += 3.0 * std::sin(1.7 * static_cast<double>(i) + 0.3);
    q.resize(12); // a sparse grid like the real one
    return q;
}
} // namespace

// Integer weight w on a quote is the same least-squares problem as repeating the quote w times with
// equal weights (identical cost function, hence identical J'J and J'r at every LM step).
TEST(Calibration, IntegerWeightsEqualDuplicatedQuotes) {
    const auto curve = test::sample_curve();
    const auto q = noisy_surface(curve);
    calib::CalibrationOptions wopt;
    std::vector<market::SwaptionVolQuote> dup;
    for (std::size_t i = 0; i < q.size(); ++i) {
        const int w = 1 + static_cast<int>(i % 4);
        wopt.weights.push_back(w);
        for (int k = 0; k < w; ++k) dup.push_back(q[i]);
    }
    const auto rw = calib::calibrate_g2pp(curve, q, wopt);
    const auto rd = calib::calibrate_g2pp(curve, dup);
    print("weighted", rw);
    print("duplicated", rd);
    // Same minimiser: parameters agree to the LM tolerance (rounding differs in the sums only).
    EXPECT_NEAR(rw.params.a, rd.params.a, 1e-6 * rd.params.a);
    EXPECT_NEAR(rw.params.b, rd.params.b, 1e-6 * rd.params.b);
    EXPECT_NEAR(rw.params.sigma, rd.params.sigma, 1e-6 * rd.params.sigma);
    EXPECT_NEAR(rw.params.eta, rd.params.eta, 1e-6 * rd.params.eta);
    EXPECT_NEAR(rw.params.rho, rd.params.rho, 1e-6);
    // Weighted RMSE of the weighted fit = plain RMSE of the duplicated fit (same residual multiset).
    EXPECT_NEAR(rw.weighted_rmse_bp, rd.rmse_bp, 1e-6);
    // ... and it is the definition sqrt(sum w e^2 / sum w) recomputed from the per-quote errors.
    double wss = 0.0, ws = 0.0;
    for (std::size_t i = 0; i < q.size(); ++i) {
        wss += wopt.weights[i] * rw.errors_bp[i] * rw.errors_bp[i];
        ws += wopt.weights[i];
    }
    EXPECT_NEAR(rw.weighted_rmse_bp, std::sqrt(wss / ws), 1e-12);
    // Without weights the two RMSEs coincide.
    EXPECT_DOUBLE_EQ(rd.weighted_rmse_bp, rd.rmse_bp);
    check_honest_result(curve, rw, wopt);
}

TEST(Calibration, WeightsAreValidated) {
    const auto curve = test::sample_curve();
    const auto q = noisy_surface(curve);
    calib::CalibrationOptions opt;
    opt.weights.assign(q.size() - 1, 1.0); // wrong size
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, q, opt), std::invalid_argument);
    opt.weights.assign(q.size(), 1.0);
    opt.weights[3] = 0.0; // a zero weight would silently drop the quote
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, q, opt), std::invalid_argument);
    opt.weights[3] = std::nan("");
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, q, opt), std::invalid_argument);
}

// A tighter rho cap (the demo's regularisation option) is honoured and reported honestly.
TEST(Calibration, RhoCapIsHonoured) {
    const auto curve = test::sample_curve();
    const auto q = noisy_surface(curve);
    calib::CalibrationOptions opt;
    opt.bounds.rho_max = 0.4; // truth is -0.5: the fit must stop at the cap and say so
    const auto r = calib::calibrate_g2pp(curve, q, opt);
    print("rho-cap", r);
    EXPECT_LE(std::abs(r.params.rho), 0.4);
    check_honest_result(curve, r, opt);
}

// Industry-style split: a, b, rho held fixed (e.g. from history), only sigma, eta calibrated.
TEST(Calibration, FixedShapeParametersRecoverVolLevels) {
    const auto curve = test::sample_curve();
    const model::G2ppParams truth{0.3, 0.02, 0.016, 0.010, -0.5};
    const model::G2pp m(curve, truth);
    auto q = surface([&](double e, double t) { return calib::g2pp_atm_normal_vol_bp(m, e, t, 1, 1e-12); });
    q.resize(3); // 3 quotes are enough for 2 free parameters
    calib::CalibrationOptions opt;
    opt.fixed.a = truth.a;
    opt.fixed.b = truth.b;
    opt.fixed.rho = truth.rho;
    const auto r = calib::calibrate_g2pp(curve, q, opt);
    print("fixed-a-b-rho", r);
    EXPECT_EQ(r.params.a, truth.a); // fixed values come back exactly, in place (no relabelling)
    EXPECT_EQ(r.params.b, truth.b);
    EXPECT_EQ(r.params.rho, truth.rho);
    EXPECT_NEAR(r.params.sigma, truth.sigma, 1e-5 * truth.sigma); // noise-free: exact recovery
    EXPECT_NEAR(r.params.eta, truth.eta, 1e-5 * truth.eta);
    EXPECT_LT(r.rmse_bp, 1e-3);
    EXPECT_EQ(r.fixed, (std::vector<std::string>{"a", "b", "rho"}));
    check_honest_result(curve, r, opt);
}

// Fixed values that are not the truth: the free vols absorb what they can; the fixed ones never move
// and are never reported as "at bound".
TEST(Calibration, FixedParametersStayPutAndAreValidated) {
    const auto curve = test::sample_curve();
    const auto q = noisy_surface(curve);
    calib::CalibrationOptions opt;
    opt.fixed.a = 0.9;
    opt.fixed.b = 0.0002; // close to mr_min, but strictly inside
    opt.fixed.rho = -0.7;
    const auto r = calib::calibrate_g2pp(curve, q, opt);
    print("fixed-off-truth", r);
    EXPECT_EQ(r.params.a, 0.9);
    EXPECT_EQ(r.params.b, 0.0002);
    EXPECT_EQ(r.params.rho, -0.7);
    for (const auto& n : r.at_bound) EXPECT_TRUE(n == "sigma" || n == "eta") << n;
    // bounds / count validation
    calib::CalibrationOptions bad = opt;
    bad.fixed.b = 1e-4; // equal to mr_min: not strictly inside
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, q, bad), std::invalid_argument);
    bad = opt;
    bad.fixed.rho = 0.9995; // |rho| >= rho_max
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, q, bad), std::invalid_argument);
    bad = opt;
    bad.fixed.sigma = 0.01;
    bad.fixed.eta = 0.01; // all five fixed
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, q, bad), std::invalid_argument);
    auto two = q;
    two.resize(1); // 1 quote for 2 free parameters
    EXPECT_THROW((void)calib::calibrate_g2pp(curve, two, opt), std::invalid_argument);
}
