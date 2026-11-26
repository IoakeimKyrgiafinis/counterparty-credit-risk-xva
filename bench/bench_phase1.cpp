// Phase 1 performance checks against the spec budgets:
//   - calibration of the 24-instrument fixture < 2 s
//   - 10,000 paths x 120 steps exact simulation < 0.5 s
// plus throughput numbers for zcb() and swaption pricing (informational).
// Phase 2 (bench_phase2.cpp, called at the end of main): 100-swap MtM cube, 5,000 paths, ~140 dates < 5 s.
#include "ccr/calib/g2pp_calibrator.hpp"
#include "ccr/curve/discount_curve.hpp"
#include "ccr/market/market_data.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"

#include <chrono>
#include <cstdio>

using namespace ccr;
using Clock = std::chrono::steady_clock;

static double secs(Clock::time_point a, Clock::time_point b) { return std::chrono::duration<double>(b - a).count(); }

void bench_phase2(const model::G2pp& m); // bench_phase2.cpp

int main() {
    const auto pq = market::load_par_curve_csv(CCR_MARKET_DIR "/sample_par_curve.csv");
    const auto curve = curve::bootstrap_par_curve(pq.tenors, pq.par_yields);
    const auto quotes = market::load_swaption_vols_csv(CCR_MARKET_DIR "/sample_swaption_normal_vols.csv");

    auto t0 = Clock::now();
    const auto res = calib::calibrate_g2pp(curve, quotes);
    auto t1 = Clock::now();
    const double t_cal = secs(t0, t1);
    std::printf("calibration: %.3f s (budget 2 s) rmse %.4f bp, iters best %d total %d, status %s (gradient %.1e), start %d\n",
                t_cal, res.rmse_bp, res.iterations, res.total_iterations, calib::to_string(res.status),
                res.gradient_measure, res.best_start);
    std::printf("  parameters at a bound:%s", res.at_bound.empty() ? " none" : "");
    for (const auto& n : res.at_bound) std::printf(" %s", n.c_str());
    std::printf("\n");
    std::printf("  a=%.6f b=%.6f sigma=%.6f eta=%.6f rho=%.6f\n", res.params.a, res.params.b, res.params.sigma,
                res.params.eta, res.params.rho);
    for (std::size_t i = 0; i < quotes.size(); ++i)
        std::printf("  %4.0fy x %4.0fy  mkt %7.2f  model %7.2f  err %+6.2f bp\n", quotes[i].expiry, quotes[i].tenor,
                    res.market_vols_bp[i], res.model_vols_bp[i], res.errors_bp[i]);

    const model::G2pp m(curve, res.params);
    std::vector<double> grid{0.0};
    for (int k = 1; k <= 120; ++k) grid.push_back(k / 12.0);
    const sim::G2ppSimulator simr(m, grid);
    sim::SimConfig cfg;
    cfg.n_paths = 10000;
    (void)simr.simulate(cfg); // warm-up (thread pool, page faults)
    double best = 1e9;
    for (int r = 0; r < 5; ++r) {
        t0 = Clock::now();
        const auto sc = simr.simulate(cfg);
        t1 = Clock::now();
        best = std::min(best, secs(t0, t1));
        if (sc.n_paths != cfg.n_paths) return 1;
    }
    std::printf("simulation 10k paths x 120 steps (pseudo): best of 5 %.4f s (budget 0.5 s)\n", best);
    cfg.rng = sim::RngKind::Sobol;
    best = 1e9;
    for (int r = 0; r < 3; ++r) {
        t0 = Clock::now();
        const auto sc = simr.simulate(cfg);
        t1 = Clock::now();
        best = std::min(best, secs(t0, t1));
        if (sc.n_paths != cfg.n_paths) return 1;
    }
    std::printf("simulation 10k paths x 120 steps (Sobol+bridge): best of 3 %.4f s\n", best);

    const auto zc = m.zcb_coeffs(2.0, 7.0);
    double acc = 0.0;
    const int n_zcb = 100000000;
    t0 = Clock::now();
    for (int i = 0; i < n_zcb; ++i) acc += zc(1e-9 * i, -1e-9 * i);
    t1 = Clock::now();
    std::printf("zcb(coeffs, x, y): %.2f ns per call (checksum %.3f)\n", 1e9 * secs(t0, t1) / n_zcb, acc);

    t0 = Clock::now();
    double lsum = 0.0;
    const int n_coef = 200000;
    for (int i = 0; i < n_coef; ++i) lsum += m.zcb_coeffs(0.1 + 1e-4 * (i % 1000), 0.5 + 1e-4 * i).log_A;
    t1 = Clock::now();
    std::printf("zcb_coeffs(t, T) precompute: %.0f ns per pair (checksum %.3f)\n", 1e9 * secs(t0, t1) / n_coef, lsum);

    const auto spec = model::SwaptionSpec::regular(5.0, 10.0, 0.045, true, 2);
    t0 = Clock::now();
    double sp = 0.0;
    for (int i = 0; i < 1000; ++i) sp += m.swaption(spec);
    t1 = Clock::now();
    std::printf("swaption 5y x 10y semi-annual (tol 1e-11): %.1f us per price (%.8f)\n", 1e6 * secs(t0, t1) / 1000, sp / 1000);

    bench_phase2(m);
    return 0;
}
