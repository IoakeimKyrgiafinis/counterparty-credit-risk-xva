// Real-data G2++ calibration: Eris SOFR discount curve + DTCC-derived ATM normal vol grid.
//
//   ccr_calibrate_real <eris_csv> <vols_csv> <out_csv> [--weights count|equal] [--rho-max X]
//                      [--historical <treasury_par_csv> [--lookback-years Y]]
//
//   --weights count (default): LM weight w_i = trade count of each quote (inverse-variance weighting
//             of cell medians); falls back to equal weights when the grid has no count column.
//   --rho-max X: cap |rho| <= X (default 0.999, the library default). A grid that barely separates
//             the two factors drives rho to -1 with large offsetting sigma / eta; a cap such as 0.95
//             regularises that degenerate direction. Both choices are written to the CSV header.
//   --historical P: industry-style split. Estimate (a, b, rho) from the covariance of daily changes in
//             Treasury zero yields at 2, 5, 10, 20, 30y over the Y years (default 3) up to the Eris
//             valuation date (calib/g2pp_historical.hpp, data from python/treasury_history.py), hold
//             them fixed, and calibrate only sigma, eta to the swaption grid. The historical sigma,
//             eta (real-world daily vols) are reported but not used.
//
// Typical run (after the Python pipeline, see python/dtcc_swaptions.py and python/eris_curve.py):
//   python python/eris_curve.py --date 2026-11-20
//   python python/dtcc_swaptions.py --date 2026-11-20 --days 20
//   build/ccr_calibrate_real data/eris/Eris_20261120_EOD_DiscountFactors_SOFR.csv \
//       data/derived/swaption_normal_vols_2026-11-20.csv results/calibration_real_2026-11-20.csv \
//       --weights count --historical data/treasury_par.csv
//
// The vol grid may have missing cells (empty / NA) and an optional count column. Fixed leg annual
// (fixed_freq = 1), single curve. Writes expiry,tenor,market_bp,model_bp,error_bp,count per quote,
// preceded by '#' comment lines (inputs, n_quotes, parameters, rmse_bp, status, gradient, at_bound and a
// WARNING line when a parameter is at a bound or fewer than 8 quotes are available).
#include "ccr/calib/g2pp_calibrator.hpp"
#include "ccr/calib/g2pp_historical.hpp"
#include "ccr/market/eris_curve.hpp"
#include "ccr/market/market_data.hpp"
#include "ccr/market/treasury_history.hpp"

#include <algorithm>
#include <cstdio>
#include <exception>
#include <cstdlib>
#include <fstream>
#include <string>

using namespace ccr;

namespace {
// Fewer quotes than free parameters + 3: the free parameters are barely identified (8 for all five).
constexpr std::size_t kSpareQuotes = 3;
// 2y and longer: the 1y Treasury is dominated by policy expectations / bill supply and pulls in a
// very fast factor (a >> 1, corr-scale RMSE ~0.13 vs ~0.05); 2..30y fits are stable across 3/5/10y
// lookbacks (a ~0.12-0.14, b ~0.05, rho ~ -0.93).
const std::vector<double> kHistTenors{2, 5, 10, 20, 30};
}

int main(int argc, char** argv) {
    const char* usage = "usage: %s <eris_csv> <vols_csv> <out_csv> [--weights count|equal] [--rho-max X]\n"
                        "          [--historical <treasury_par_csv> [--lookback-years Y]]\n";
    if (argc < 4) {
        std::fprintf(stderr, usage, argv[0]);
        return 2;
    }
    bool weight_by_count = true;
    double rho_max = 0.999;
    std::string historical;
    int lookback_years = 3;
    for (int k = 4; k < argc; ++k) {
        const std::string arg = argv[k];
        if (arg == "--weights" && k + 1 < argc && (std::string(argv[k + 1]) == "count" ||
                                                   std::string(argv[k + 1]) == "equal")) {
            weight_by_count = std::string(argv[++k]) == "count";
        } else if (arg == "--rho-max" && k + 1 < argc) {
            char* end = nullptr;
            rho_max = std::strtod(argv[++k], &end);
            if (end == argv[k] || *end != '\0') {
                std::fprintf(stderr, usage, argv[0]);
                return 2;
            }
        } else if (arg == "--historical" && k + 1 < argc) {
            historical = argv[++k];
        } else if (arg == "--lookback-years" && k + 1 < argc) {
            lookback_years = std::atoi(argv[++k]);
            if (lookback_years < 1) {
                std::fprintf(stderr, usage, argv[0]);
                return 2;
            }
        } else {
            std::fprintf(stderr, usage, argv[0]);
            return 2;
        }
    }
    try {
        const auto eris = market::load_eris_discount_factors(argv[1]);
        const auto quotes = market::load_swaption_vols_csv(argv[2]);
        const auto& vd = eris.valuation_date;
        std::printf("Eris valuation date %04d-%02d-%02d, %zu curve points; %zu vol quotes\n", vd.year, vd.month,
                    vd.day, eris.times.size(), quotes.size());

        calib::CalibrationOptions opt;
        opt.fixed_freq = 1;
        opt.bounds.rho_max = rho_max; // validated by calibrate_g2pp (0 < rho_max < 1)
        bool have_counts = true;
        for (const auto& q : quotes) have_counts = have_counts && q.count > 0;
        const bool weighted = weight_by_count && have_counts;
        if (weighted)
            for (const auto& q : quotes) opt.weights.push_back(static_cast<double>(q.count));
        const char* weighting = weighted ? "trade count" : "equal";
        std::printf("weights: %s, |rho| <= %g\n", weighting, rho_max);

        calib::HistoricalFitResult hist;
        market::ZeroYieldHistory zh;
        const bool use_hist = !historical.empty();
        if (use_hist) {
            const market::CivilDate from{vd.year - lookback_years, vd.month, std::min(vd.day, 28)};
            zh = market::load_treasury_zero_history(historical, kHistTenors, from, vd);
            calib::HistoricalFitOptions hopt;
            hopt.bounds.rho_max = rho_max;
            hist = calib::fit_g2pp_history(zh, hopt);
            const auto& hp = hist.params;
            std::printf("historical fit (%s .. %s, %zu daily changes, %zu rows skipped): a=%.6f b=%.6f rho=%.6f "
                        "(P-measure sigma=%.6f eta=%.6f), corr-scale RMSE %.4f, status %s, at bound:",
                        market::to_iso(zh.dates.front()).c_str(), market::to_iso(zh.dates.back()).c_str(), hist.n_obs,
                        zh.rows_skipped, hp.a, hp.b, hp.rho, hp.sigma, hp.eta, hist.rmse_corr,
                        calib::to_string(hist.status));
            if (hist.at_bound.empty()) std::printf(" none");
            for (const auto& n : hist.at_bound) std::printf(" %s", n.c_str());
            std::printf("\n");
            opt.fixed.a = hp.a;
            opt.fixed.b = hp.b;
            opt.fixed.rho = hp.rho;
        }
        const auto res = calib::calibrate_g2pp(eris.curve(), quotes, opt);

        std::printf("a=%.6f b=%.6f sigma=%.6f eta=%.6f rho=%.6f\n", res.params.a, res.params.b, res.params.sigma,
                    res.params.eta, res.params.rho);
        std::printf("status %s (gradient %.1e), iterations %d (total %d, best start %d), RMSE %.4f bp\n",
                    calib::to_string(res.status), res.gradient_measure, res.iterations, res.total_iterations,
                    res.best_start, res.rmse_bp);
        std::printf("weighted RMSE %.4f bp\n", res.weighted_rmse_bp);
        std::printf("parameters at a bound:");
        if (res.at_bound.empty()) std::printf(" none");
        for (const auto& n : res.at_bound) std::printf(" %s", n.c_str());
        const std::size_t n_free = 5 - res.fixed.size();
        const bool poorly_constrained = !res.at_bound.empty() || quotes.size() < n_free + kSpareQuotes;
        if (poorly_constrained)
            std::printf("\nWARNING: the fit is poorly constrained (%zu quotes, parameters at a bound: %s)",
                        quotes.size(), res.at_bound.empty() ? "none" : "yes");
        std::printf("\n\n expiry  tenor  market_bp  model_bp  error_bp  count\n");

        std::ofstream out(argv[3]);
        if (!out) throw std::runtime_error(std::string("cannot write ") + argv[3]);
        char buf[256];
        // Leading '#' lines: inputs, parameters, RMSE and fit status; the data header and rows follow unchanged.
        std::snprintf(buf, sizeof buf, "# eris_curve: %s (valuation date %04d-%02d-%02d)\n", argv[1], vd.year,
                      vd.month, vd.day);
        out << buf;
        out << "# vol_grid: " << argv[2] << "\n";
        out << "# n_quotes: " << quotes.size() << "\n";
        out << "# weights: " << weighting << "\n";
        std::snprintf(buf, sizeof buf, "# rho_max: %g\n", rho_max);
        out << buf;
        if (use_hist) {
            const auto& hp = hist.params;
            out << "# historical: " << historical << ", " << market::to_iso(zh.dates.front()) << " .. "
                << market::to_iso(zh.dates.back()) << ", " << hist.n_obs << " daily changes of zero yields 2/5/10/20/30y\n";
            std::snprintf(buf, sizeof buf, "# historical fit: corr-scale RMSE %.4f, status %s; P-measure sigma=%.6f "
                          "eta=%.6f (not used)\n", hist.rmse_corr, calib::to_string(hist.status), hp.sigma, hp.eta);
            out << buf;
        }
        out << "# fixed:";
        if (res.fixed.empty()) out << " none";
        for (const auto& n : res.fixed) out << ' ' << n;
        out << "\n";
        std::snprintf(buf, sizeof buf, "# a=%.6f b=%.6f sigma=%.6f eta=%.6f rho=%.6f\n", res.params.a, res.params.b,
                      res.params.sigma, res.params.eta, res.params.rho);
        out << buf;
        std::snprintf(buf, sizeof buf, "# rmse_bp: %.4f\n# weighted_rmse_bp: %.4f\n# status: %s\n# gradient_measure: %.3e\n",
                      res.rmse_bp, res.weighted_rmse_bp, calib::to_string(res.status), res.gradient_measure);
        out << buf;
        out << "# at_bound:";
        if (res.at_bound.empty()) out << " none";
        for (const auto& n : res.at_bound) out << ' ' << n;
        out << "\n";
        if (poorly_constrained)
            out << "# WARNING: the fit is poorly constrained (" << quotes.size()
                << " quotes, parameters at a bound: " << (res.at_bound.empty() ? "none" : "yes") << ")\n";
        out << "expiry,tenor,market_bp,model_bp,error_bp,count\n";
        for (std::size_t i = 0; i < quotes.size(); ++i) {
            const auto& q = quotes[i];
            std::printf("%7.1f %6.1f %10.2f %9.2f %9.2f %6d\n", q.expiry, q.tenor, res.market_vols_bp[i],
                        res.model_vols_bp[i], res.errors_bp[i], q.count);
            std::snprintf(buf, sizeof buf, "%g,%g,%.4f,%.4f,%.4f,%d\n", q.expiry, q.tenor, res.market_vols_bp[i],
                          res.model_vols_bp[i], res.errors_bp[i], q.count);
            out << buf;
        }
        std::printf("\nwrote %s\n", argv[3]);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
    return 0;
}
