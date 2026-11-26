// Phase 2 performance check against the spec budget: 100 swaps (mixed 2y-30y, fixed 1/y, float
// 4/y, some seasoned, some forward-starting, 5 netting sets) x 5,000 paths x ~150 grid dates
// MtM cube in < 5 s (Release). Reports the simulation, the ZCB-coefficient precompute and the
// pricing time separately.
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/trade/european_swaption.hpp"
#include "ccr/trade/interest_rate_swap.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <memory>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace ccr;
using Clock = std::chrono::steady_clock;

static double secs(Clock::time_point a, Clock::time_point b) { return std::chrono::duration<double>(b - a).count(); }

void bench_phase2(const model::G2pp& m) {
    exposure::Portfolio pf;
    for (int s = 0; s < 5; ++s) pf.add_netting_set({"NS" + std::to_string(s), "CP" + std::to_string(s)});
    trade::FixingHistory hist;
    int n_seasoned = 0, n_forward = 0;
    for (int i = 0; i < 100; ++i) {
        trade::SwapSpec sp;
        sp.trade_id = "T" + std::to_string(i);
        sp.netting_set_id = "NS" + std::to_string(i % 5);
        sp.notional = 1e6 * (1 + i % 5);
        sp.payer_fixed = (i % 2) == 0;
        sp.fixed_rate = 0.03 + 0.0005 * (i % 9);
        sp.maturity = 2.0 + (i * 7) % 29; // 2 .. 30
        sp.float_spread = (i % 6 == 0) ? 0.0005 : 0.0;
        if (i % 10 == 3) { // seasoned, with a short front stub
            sp.start = -0.55 - 0.5 * (i % 3);
            ++n_seasoned;
        } else if (i % 7 == 0) { // forward-starting
            sp.start = 0.5 + 0.25 * (i % 4);
            ++n_forward;
        }
        auto swap = std::make_shared<trade::InterestRateSwap>(sp);
        for (const auto& p : swap->float_periods())
            if (p.reset < 0.0) hist.add(sp.trade_id, p.reset, 0.035);
        pf.add_trade(swap);
    }

    const auto grid = exposure::portfolio_grid(pf);
    const sim::G2ppSimulator simr(m, grid.times);
    sim::SimConfig cfg;
    cfg.n_paths = 5000;
    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    std::printf("\nphase 2 cube: 100 swaps (%d seasoned, %d forward-starting) in 5 netting sets, %zu paths, %zu grid points "
                "(%zu exposure dates), %d threads\n",
                n_seasoned, n_forward, cfg.n_paths, grid.size(), grid.n_exposure(), threads);
    (void)simr.simulate(cfg); // warm-up
    auto t0 = Clock::now();
    const auto sc = simr.simulate(cfg);
    auto t1 = Clock::now();
    const double t_sim = secs(t0, t1);

    (void)exposure::compute_mtm_cube(pf, m, sc, grid, hist); // warm-up
    double best = 1e9, best_c = 0, best_p = 0;
    for (int r = 0; r < 3; ++r) {
        t0 = Clock::now();
        const auto cube = exposure::compute_mtm_cube(pf, m, sc, grid, hist);
        t1 = Clock::now();
        if (secs(t0, t1) < best) {
            best = secs(t0, t1);
            best_c = cube.seconds_coeffs;
            best_p = cube.seconds_pricing;
        }
    }
    std::printf("  simulation %.3f s; cube best of 3 %.3f s (ZCB coefficients %.3f s, pricing %.3f s); simulation + cube %.3f s (budget 5 s)\n",
                t_sim, best, best_c, best_p, t_sim + best);
    exposure::CubeOptions one;
    one.n_threads = 1;
    t0 = Clock::now();
    (void)exposure::compute_mtm_cube(pf, m, sc, grid, hist, one);
    t1 = Clock::now();
    std::printf("  cube on 1 thread %.3f s\n", secs(t0, t1));

    // Add 10 European swaptions (expiries 0.75y .. 7.5y on 5y-10y underlyings, payer/receiver, long/short,
    // struck near the forward rate) to the 100 swaps: no budget, reported for information.
    for (int i = 0; i < 10; ++i) {
        const double expiry = 0.75 * (i + 1);
        const double mat = expiry + 5.0 + (i % 2) * 5.0;
        const double K = m.forward_swap_rate(model::SwaptionSpec::regular(expiry, mat - expiry, 0.0, true, 1));
        trade::SwapSpec sp;
        sp.trade_id = "U" + std::to_string(i);
        sp.netting_set_id = "NS" + std::to_string(i % 5);
        sp.notional = 1e6 * (1 + i % 5);
        sp.payer_fixed = (i % 2) == 0;
        sp.fixed_rate = K + 0.0005 * (i % 3 - 1);
        sp.start = expiry;
        sp.maturity = mat;
        pf.add_trade(std::make_shared<trade::EuropeanSwaption>("SW" + std::to_string(i), sp.netting_set_id,
                                                                trade::InterestRateSwap(sp), expiry, (i % 4) < 2));
    }
    const auto grid2 = exposure::portfolio_grid(pf);
    const sim::G2ppSimulator simr2(m, grid2.times);
    const auto sc2 = simr2.simulate(cfg);
    (void)exposure::compute_mtm_cube(pf, m, sc2, grid2, hist); // warm-up
    best = 1e9;
    double best_prep = 0;
    for (int r = 0; r < 3; ++r) {
        t0 = Clock::now();
        const auto cube = exposure::compute_mtm_cube(pf, m, sc2, grid2, hist);
        t1 = Clock::now();
        if (secs(t0, t1) < best) {
            best = secs(t0, t1);
            best_c = cube.seconds_coeffs;
            best_prep = cube.seconds_prepare;
            best_p = cube.seconds_pricing;
        }
    }
    std::printf("  + 10 swaptions (%zu grid points, %zu exposure dates): cube best of 3 %.3f s (ZCB coefficients %.3f s, "
                "swaption tables %.3f s, pricing %.3f s)\n",
                grid2.size(), grid2.n_exposure(), best, best_c, best_prep, best_p);
    t0 = Clock::now();
    const auto cube1 = exposure::compute_mtm_cube(pf, m, sc2, grid2, hist, one);
    t1 = Clock::now();
    std::printf("  + 10 swaptions on 1 thread %.3f s (tables %.3f s)\n", secs(t0, t1), cube1.seconds_prepare);
}
