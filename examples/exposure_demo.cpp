// Phase 3 demo: exposure profiles and regulatory metrics of a small book on the sample fixtures.
//
//   ccr_exposure_demo [out_dir] [n_paths]
//
// 1. Calibrates G2++ on market/sample_par_curve.csv (bootstrapped discount curve) and
//    market/sample_swaption_normal_vols.csv (ATM normal vols).
// 2. Builds 10 swaps and 2 European swaptions in 3 netting sets (notionals in the 40-200 million range,
//    strikes around the curve's par rates).
// 3. Simulates n_paths (default 10,000) antithetic pseudo-random paths, prices the MtM cube and writes
//    out_dir/exposure_<netting set>.csv (default results/), see exposure/report.hpp for the layout.
// 4. Prints EPE, EEPE, EAD (alpha = 1.4) and the peak PFE per netting set, and the Euler allocation of EE
//    to the trades of each set at one year.
// python/plot_exposure.py then draws results/exposure_<netting set>.svg from the CSVs.
#include "ccr/calib/g2pp_calibrator.hpp"
#include "ccr/curve/discount_curve.hpp"
#include "ccr/exposure/allocation.hpp"
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/exposure/profiles.hpp"
#include "ccr/exposure/report.hpp"
#include "ccr/market/market_data.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/trade/european_swaption.hpp"
#include "ccr/trade/interest_rate_swap.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <memory>
#include <string>

using namespace ccr;

namespace {

// Annual-fixed par rate of a swap from `start` to `mat` (single curve).
double par_rate(const curve::DiscountCurve& c, double start, double mat) {
    double ann = 0.0;
    for (int i = 1; i <= static_cast<int>(std::lround(mat - start)); ++i) ann += c.df(start + i);
    return (c.df(start) - c.df(mat)) / ann;
}

struct Builder {
    const curve::DiscountCurve& curve;
    exposure::Portfolio& pf;

    // offset: strike minus the par rate of the swap, in rate units.
    void swap(const std::string& id, const std::string& ns, double notional_mm, bool payer, double start, double mat,
              double offset, int float_freq = 4) const {
        trade::SwapSpec s;
        s.trade_id = id;
        s.netting_set_id = ns;
        s.notional = notional_mm * 1e6;
        s.payer_fixed = payer;
        s.fixed_rate = par_rate(curve, start, mat) + offset;
        s.start = start;
        s.maturity = mat;
        s.fixed_freq = 1;
        s.float_freq = float_freq;
        pf.add_trade(std::make_shared<trade::InterestRateSwap>(s));
    }
    void swaption(const std::string& id, const std::string& ns, double notional_mm, bool payer, bool long_pos,
                  double expiry, double mat, double offset) const {
        trade::SwapSpec s;
        s.trade_id = id;
        s.netting_set_id = ns;
        s.notional = notional_mm * 1e6;
        s.payer_fixed = payer;
        s.fixed_rate = par_rate(curve, expiry, mat) + offset;
        s.start = expiry;
        s.maturity = mat;
        s.fixed_freq = 1;
        s.float_freq = 4;
        pf.add_trade(std::make_shared<trade::EuropeanSwaption>(id, ns, trade::InterestRateSwap(s), expiry, long_pos));
    }
};

} // namespace

int main(int argc, char** argv) {
    try {
        const std::string out_dir = argc > 1 ? argv[1] : CCR_RESULTS_DIR;
        const std::size_t n_paths = argc > 2 ? static_cast<std::size_t>(std::atol(argv[2])) : 10000;

        // ---- model ---------------------------------------------------------------------------------
        const auto par = market::load_par_curve_csv(CCR_MARKET_DIR "/sample_par_curve.csv");
        const auto curve = curve::bootstrap_par_curve(par.tenors, par.par_yields);
        const auto quotes = market::load_swaption_vols_csv(CCR_MARKET_DIR "/sample_swaption_normal_vols.csv");
        const auto cal = calib::calibrate_g2pp(curve, quotes);
        const model::G2pp model(curve, cal.params);
        std::printf("G2++ calibrated on %zu quotes: a=%.4f b=%.4f sigma=%.5f eta=%.5f rho=%.3f  rmse=%.2f bp\n",
                    quotes.size(), cal.params.a, cal.params.b, cal.params.sigma, cal.params.eta, cal.params.rho,
                    cal.rmse_bp);

        // ---- book: 10 swaps + 2 swaptions in 3 netting sets ----------------------------------------------
        exposure::Portfolio pf;
        pf.add_netting_set({"BANK_A", "Bank A"});
        pf.add_netting_set({"FUND_B", "Fund B"});
        pf.add_netting_set({"CORP_C", "Corporate C"});
        const Builder b{curve, pf};
        // Bank A: a payer-heavy book of vanilla swaps plus a long payer swaption.
        b.swap("A1", "BANK_A", 150, true, 0.0, 10.0, 0.004);
        b.swap("A2", "BANK_A", 100, true, 0.0, 5.0, 0.002);
        b.swap("A3", "BANK_A", 80, false, 0.0, 3.0, -0.001, 2);
        b.swap("A4", "BANK_A", 60, true, 1.0, 7.0, 0.0);
        b.swaption("A5", "BANK_A", 100, true, true, 1.0, 6.0, 0.003);
        // Fund B: receiver swaps, one forward-starting, and a short receiver swaption.
        b.swap("B1", "FUND_B", 200, false, 0.0, 7.0, 0.003);
        b.swap("B2", "FUND_B", 120, false, 0.0, 4.0, 0.0);
        b.swap("B3", "FUND_B", 90, true, 2.0, 5.0, -0.002);
        b.swaption("B4", "FUND_B", 100, false, false, 2.0, 7.0, -0.002);
        // Corporate C: long-dated hedges, almost one-directional (little netting).
        b.swap("C1", "CORP_C", 50, false, 0.0, 15.0, 0.002);
        b.swap("C2", "CORP_C", 40, false, 0.0, 10.0, 0.0);
        b.swap("C3", "CORP_C", 60, true, 0.0, 2.0, 0.001);

        // ---- simulation and cube ---------------------------------------------------------------------------
        const auto grid = exposure::portfolio_grid(pf);
        sim::SimConfig cfg;
        cfg.n_paths = n_paths;
        cfg.seed = 2026;
        cfg.antithetic = true;
        const auto sc = sim::G2ppSimulator(model, grid.times).simulate(cfg);
        exposure::CubeOptions co;
        co.per_trade = true;
        const auto cube = exposure::compute_mtm_cube(pf, model, sc, grid, {}, co);
        std::printf("%zu paths (pseudo, antithetic), %zu exposure dates, cube priced in %.2f s\n", n_paths, cube.n_dates,
                    cube.seconds_pricing);

        // ---- reports ---------------------------------------------------------------------------------------
        const auto reports = exposure::make_exposure_reports(pf, cube, sc);
        const auto files = exposure::write_exposure_csvs(reports, out_dir);
        std::printf("\n%-8s %5s %12s %12s %12s %14s %8s %14s\n", "set", "mat", "EPE", "EEPE", "EAD(1.4)", "peakPFE95",
                    "at t", "peakPFE99");
        for (const auto& r : reports) {
            const auto& g = r.regulatory;
            std::printf("%-8s %5.1f %12.0f %12.0f %12.0f %14.0f %8.3f %14.0f\n", r.netting_set_id.c_str(), r.maturity,
                        g.epe, g.eepe, g.ead, g.peak_pfe[0], g.peak_pfe_date[0], g.peak_pfe[1]);
        }
        for (const auto& f : files) std::printf("wrote %s\n", f.c_str());

        // ---- Euler allocation of EE at the date nearest one year -----------------------------------------------
        std::size_t d1 = 0;
        for (std::size_t d = 0; d < cube.n_dates; ++d)
            if (std::abs(cube.dates[d] - 1.0) < std::abs(cube.dates[d1] - 1.0)) d1 = d;
        std::printf("\nEuler allocation of EE at t = %.3f\n", cube.dates[d1]);
        for (std::size_t s = 0; s < pf.netting_sets().size(); ++s) {
            const auto al = exposure::euler_allocation(pf, cube, sc, s);
            std::printf("  %s: EE = %.0f  =", pf.netting_sets()[s].id.c_str(), al.ee_total[d1]);
            for (std::size_t j = 0; j < al.trade_id.size(); ++j) std::printf("  %s %.0f", al.trade_id[j].c_str(), al.ee[j][d1]);
            std::printf("\n");
        }
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
