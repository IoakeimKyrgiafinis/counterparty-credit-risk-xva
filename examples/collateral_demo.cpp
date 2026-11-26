// Phase 4 demo: the Bank A book of ccr_exposure_demo under three CSAs.
//
//   ccr_collateral_demo [out_dir] [n_paths]
//
// 1. Calibrates G2++ exactly as ccr_exposure_demo (sample par curve and ATM normal vols).
// 2. Copies the Bank A trades (4 swaps and a payer swaption) into three netting sets:
//      NOCSA     no CSA;
//      VM_MPOR10 variation margin, zero threshold, MTA 0, no rounding, MPoR 10 business days;
//      THR10M    threshold 10 million each way, MTA 0.5 million, rounding 10,000, MPoR 10 business days.
// 3. Simulates n_paths (default 10,000) antithetic paths with the Phase 3 seed on a grid that holds the
//    reporting dates (default dates bracketed by payment date -/+ MPoR, collateral::collateral_report_dates)
//    and the margin dates t - MPoR (collateral::collateral_cube_dates), prices the cube,
//    collateralises each set and writes out_dir/collateral_<set>.csv (default results/).
// 4. Prints EPE, EEPE, EAD (alpha = 1.4) and the PFE 95% peak per set.
// python/plot_exposure.py --compare then draws results/collateral_compare.svg (EE and PFE 95%).
#include "ccr/calib/g2pp_calibrator.hpp"
#include "ccr/collateral/collateral.hpp"
#include "ccr/curve/discount_curve.hpp"
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/exposure/profiles.hpp"
#include "ccr/exposure/report.hpp"
#include "ccr/market/market_data.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/sim/grid.hpp"
#include "ccr/trade/european_swaption.hpp"
#include "ccr/trade/interest_rate_swap.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <memory>
#include <optional>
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
    std::string ns;

    // offset: strike minus the par rate of the swap, in rate units.
    void swap(const std::string& id, double notional_mm, bool payer, double start, double mat, double offset,
              int float_freq = 4) const {
        trade::SwapSpec s;
        s.trade_id = ns + "_" + id;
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
    void swaption(const std::string& id, double notional_mm, bool payer, bool long_pos, double expiry, double mat,
                  double offset) const {
        trade::SwapSpec s;
        s.trade_id = ns + "_" + id;
        s.netting_set_id = ns;
        s.notional = notional_mm * 1e6;
        s.payer_fixed = payer;
        s.fixed_rate = par_rate(curve, expiry, mat) + offset;
        s.start = expiry;
        s.maturity = mat;
        s.fixed_freq = 1;
        s.float_freq = 4;
        pf.add_trade(std::make_shared<trade::EuropeanSwaption>(s.trade_id, ns, trade::InterestRateSwap(s), expiry, long_pos));
    }
    // The BANK_A book of ccr_exposure_demo.
    void bank_a_book() const {
        swap("A1", 150, true, 0.0, 10.0, 0.004);
        swap("A2", 100, true, 0.0, 5.0, 0.002);
        swap("A3", 80, false, 0.0, 3.0, -0.001, 2);
        swap("A4", 60, true, 1.0, 7.0, 0.0);
        swaption("A5", 100, true, true, 1.0, 6.0, 0.003);
    }
};

} // namespace

int main(int argc, char** argv) {
    try {
        const std::string out_dir = argc > 1 ? argv[1] : CCR_RESULTS_DIR;
        const std::size_t n_paths = argc > 2 ? static_cast<std::size_t>(std::atol(argv[2])) : 10000;

        // ---- model (as in ccr_exposure_demo) -------------------------------------------------------------
        const auto par = market::load_par_curve_csv(CCR_MARKET_DIR "/sample_par_curve.csv");
        const auto curve = curve::bootstrap_par_curve(par.tenors, par.par_yields);
        const auto quotes = market::load_swaption_vols_csv(CCR_MARKET_DIR "/sample_swaption_normal_vols.csv");
        const auto cal = calib::calibrate_g2pp(curve, quotes);
        const model::G2pp model(curve, cal.params);
        std::printf("G2++ calibrated on %zu quotes: a=%.4f b=%.4f sigma=%.5f eta=%.5f rho=%.3f  rmse=%.2f bp\n",
                    quotes.size(), cal.params.a, cal.params.b, cal.params.sigma, cal.params.eta, cal.params.rho,
                    cal.rmse_bp);

        // ---- one book, three CSAs ------------------------------------------------------------------------
        collateral::Csa vm;  // zero threshold, MTA 0, rounding 0, two-way, MPoR 10 business days (default)
        collateral::Csa thr;
        thr.threshold_cpty = thr.threshold_own = 10e6;
        thr.mta = 0.5e6;
        thr.rounding = 10e3;

        exposure::Portfolio pf;
        pf.add_netting_set({"NOCSA", "Bank A", std::nullopt});
        pf.add_netting_set({"VM_MPOR10", "Bank A", vm});
        pf.add_netting_set({"THR10M", "Bank A", thr});
        for (const char* ns : {"NOCSA", "VM_MPOR10", "THR10M"}) Builder{curve, pf, ns}.bank_a_book();

        // ---- simulation, cube, collateral ------------------------------------------------------------------
        // Reporting dates: the Phase 3 defaults bracketed by p - L and p + L around every payment date p, so the
        // coupon spikes of the classical model (see collateral.hpp) are weighted by their true width L.
        const auto base = sim::default_exposure_dates(pf.last_date());
        const auto reporting = collateral::collateral_report_dates(pf, base);
        const auto grid = exposure::portfolio_grid(pf, collateral::collateral_cube_dates(pf, reporting));
        sim::SimConfig cfg;
        cfg.n_paths = n_paths;
        cfg.seed = 2026;
        cfg.antithetic = true;
        const auto sc = sim::G2ppSimulator(model, grid.times).simulate(cfg);
        const auto cube = exposure::compute_mtm_cube(pf, model, sc, grid);
        std::printf("%zu paths (pseudo, antithetic), %zu reporting dates, %zu cube dates, cube priced in %.2f s\n", n_paths,
                    reporting.size(), cube.n_dates, cube.seconds_pricing);

        exposure::ReportOptions ro;
        ro.report_dates = reporting;
        const auto reports = exposure::make_exposure_reports(pf, cube, sc, ro);
        std::filesystem::create_directories(out_dir);
        std::printf("\n%-10s %5s %12s %12s %12s %14s %8s\n", "set", "mat", "EPE", "EEPE", "EAD(1.4)", "peakPFE95", "at t");
        for (const auto& r : reports) {
            const auto& g = r.regulatory;
            std::printf("%-10s %5.1f %12.0f %12.0f %12.0f %14.0f %8.3f\n", r.netting_set_id.c_str(), r.maturity, g.epe,
                        g.eepe, g.ead, g.peak_pfe[0], g.peak_pfe_date[0]);
            const std::string path = (std::filesystem::path(out_dir) / ("collateral_" + r.netting_set_id + ".csv")).string();
            exposure::write_exposure_csv(r, path);
            std::printf("wrote %s\n", path.c_str());
        }
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
