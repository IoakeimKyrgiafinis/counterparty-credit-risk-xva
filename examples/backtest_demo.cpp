// Phase 6 demo: point-in-time backtest of the real-world G2++ forecasts on the US Treasury history.
//
//   ccr_backtest_demo [--data <treasury_par.csv>] [--out-dir <dir>] [--paths N] [--first YYYY-MM-DD]
//
// 1. Loads data/treasury_par.csv (US Treasury par yields, public domain) as one bootstrapped curve per trading day.
// 2. Every 28 days from the first forecast date (default 1993-01-01), fits (a, b, sigma, eta, rho) to the daily changes
//    of the 2, 3, 5, 7, 10y zero yields over the previous 3 years (point in time), builds G2++ on that day's curve and
//    forecasts, for horizons 1w .. 1y, the 2y / 5y / 10y zero yields and the MtM of 5y / 10y ATM payer swaps, under
//    the two drift variants (rn_drift, no_drift; see include/ccr/backtest/pit.hpp).
// 3. Writes out_dir/backtest_pits.csv, backtest_stats.csv, backtest_fits.csv (default out_dir: results/), each with
//    '# key: value' metadata lines first, and prints a summary. python/run_backtest.py turns them into SVGs and
//    results/backtest_report.md.
//
// The run is deterministic: the swap forecasts use seeded draws per forecast date and the result does not depend on the
// number of OpenMP threads.
#include "ccr/backtest/pit.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace ccr;

namespace {

struct Args {
    std::string data = std::string(CCR_DATA_DIR) + "/treasury_par.csv";
    std::string out_dir = CCR_RESULTS_DIR;
    std::size_t paths = 2000;
    market::CivilDate first{1993, 1, 1};
};

bool parse_args(int argc, char** argv, Args& a) {
    for (int k = 1; k < argc; ++k) {
        const std::string s = argv[k];
        if (s == "--data" && k + 1 < argc) {
            a.data = argv[++k];
        } else if (s == "--out-dir" && k + 1 < argc) {
            a.out_dir = argv[++k];
        } else if (s == "--paths" && k + 1 < argc) {
            const long v = std::strtol(argv[++k], nullptr, 10);
            if (v <= 0) return false;
            a.paths = static_cast<std::size_t>(v);
        } else if (s == "--first" && k + 1 < argc) {
            int y = 0, m = 0, d = 0;
            if (std::sscanf(argv[++k], "%d-%d-%d", &y, &m, &d) != 3) return false;
            a.first = market::CivilDate{y, m, d};
        } else {
            return false;
        }
    }
    return true;
}

using Meta = std::vector<std::pair<std::string, std::string>>;

std::FILE* open_with_meta(const std::string& path, const Meta& meta) {
    std::FILE* f = std::fopen(path.c_str(), "wb"); // binary: LF line endings on every platform
    if (!f) throw std::runtime_error("cannot write " + path);
    for (const auto& [k, v] : meta) std::fprintf(f, "# %s: %s\n", k.c_str(), v.c_str());
    return f;
}

// NaN statistics (too few observations) are written as an empty cell.
void put(std::FILE* f, double v) {
    if (std::isnan(v)) std::fprintf(f, ",");
    else std::fprintf(f, ",%.10g", v);
}

} // namespace

int main(int argc, char** argv) {
    Args args;
    if (!parse_args(argc, argv, args)) {
        std::fprintf(stderr, "usage: %s [--data <treasury_par.csv>] [--out-dir <dir>] [--paths N] [--first YYYY-MM-DD]\n", argv[0]);
        return 2;
    }
    try {
        const auto history = backtest::load_curve_history(args.data, {1990, 1, 1}, {2100, 12, 31});
        backtest::BacktestOptions opt;
        opt.n_paths = args.paths;
        opt.first_forecast_date = args.first;
        const auto res = backtest::run_backtest(history, opt);

        const auto join = [](const auto& v, const char* sep) {
            std::string s;
            for (std::size_t i = 0; i < v.size(); ++i) {
                char b[32];
                std::snprintf(b, sizeof b, "%g", static_cast<double>(v[i]));
                s += (i ? sep : "");
                s += b;
            }
            return s;
        };
        std::string horizons;
        for (std::size_t i = 0; i < opt.horizons_days.size(); ++i)
            horizons += (i ? "," : "") + backtest::horizon_label(opt.horizons_days[i]);
        Meta meta{
            {"generator", "ccr_backtest_demo (Phase 6)"},
            {"data", "US Treasury par yields (public domain), " + std::to_string(history.size()) + " trading days " +
                         market::to_iso(history.dates.front()) + " .. " + market::to_iso(history.dates.back())},
            {"forecast_dates", std::to_string(res.forecast_dates.size()) + " from " + market::to_iso(res.forecast_dates.front()) +
                                   " to " + market::to_iso(res.forecast_dates.back()) + ", every " +
                                   std::to_string(opt.spacing_days) + " days"},
            {"horizons", horizons},
            {"lookback_days", std::to_string(opt.lookback_days)},
            {"fit_tenors", join(opt.fit_tenors, ",")},
            {"n_paths", std::to_string(opt.n_paths)},
            {"seed", std::to_string(opt.seed)},
            {"variants", "rn_drift,no_drift"},
            {"note", "pit = forecast cdf at the realised value; receiver pit = 1 - payer pit; in_test = non-overlapping subsample"}};

        // PITs.
        {
            std::FILE* f = open_with_meta(args.out_dir + "/backtest_pits.csv", meta);
            std::fprintf(f, "variant,subject,horizon_label,horizon_days,forecast_date,horizon_date,horizon_years,realised,pit,in_test\n");
            for (const auto& r : res.pits)
                std::fprintf(f, "%s,%s,%s,%d,%s,%s,%.6f,%.10g,%.10g,%d\n", backtest::to_string(r.variant), r.subject.c_str(),
                             backtest::horizon_label(r.horizon_days).c_str(), r.horizon_days,
                             market::to_iso(r.forecast_date).c_str(), market::to_iso(r.horizon_date).c_str(), r.horizon_years,
                             r.realised, r.pit, r.in_test ? 1 : 0);
            std::fclose(f);
        }
        // Statistics.
        {
            std::FILE* f = open_with_meta(args.out_dir + "/backtest_stats.csv", meta);
            std::fprintf(f, "variant,subject,horizon_label,horizon_days,n_all,stride,n,n_saturated,ad_stat,ad_p,ks_stat,ks_p,cvm_stat,cvm_p,"
                            "lower_count,lower_p,upper_count,upper_p,light\n");
            for (const auto& s : res.stats) {
                std::fprintf(f, "%s,%s,%s,%d,%zu,%zu,%zu,%zu", backtest::to_string(s.variant), s.subject.c_str(),
                             backtest::horizon_label(s.horizon_days).c_str(), s.horizon_days, s.n_all, s.stride, s.n,
                             s.n_saturated);
                put(f, s.ad.statistic);
                put(f, s.ad.p_value);
                put(f, s.ks.statistic);
                put(f, s.ks.p_value);
                put(f, s.cvm.statistic);
                put(f, s.cvm.p_value);
                std::fprintf(f, ",%zu", s.lower.count);
                put(f, s.lower.p_value);
                std::fprintf(f, ",%zu", s.upper.count);
                put(f, s.upper.p_value);
                std::fprintf(f, ",%s\n", backtest::to_string(s.light));
            }
            std::fclose(f);
        }
        // Fits.
        {
            std::FILE* f = open_with_meta(args.out_dir + "/backtest_fits.csv", meta);
            std::fprintf(f, "date,ok,a,b,sigma,eta,rho,rmse_corr,status\n");
            for (const auto& r : res.fits) {
                std::fprintf(f, "%s,%d", market::to_iso(r.date).c_str(), r.ok ? 1 : 0);
                if (r.ok) {
                    std::fprintf(f, ",%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%s\n", r.params.a, r.params.b, r.params.sigma,
                                 r.params.eta, r.params.rho, r.rmse_corr, calib::to_string(r.status));
                } else {
                    std::fprintf(f, ",,,,,,,failed\n");
                }
            }
            std::fclose(f);
        }

        // Summary.
        std::size_t failed = 0, conv = 0, stalled = 0, maxit = 0;
        for (const auto& r : res.fits) {
            if (!r.ok) ++failed;
            else if (r.status == calib::CalibrationStatus::Converged) ++conv;
            else if (r.status == calib::CalibrationStatus::Stalled) ++stalled;
            else ++maxit;
        }
        std::printf("history: %zu trading days; forecast dates %zu; PIT rows %zu; stat rows %zu\n", history.size(),
                    res.forecast_dates.size(), res.pits.size(), res.stats.size());
        std::printf("fits: %zu converged, %zu stalled, %zu max_iter, %zu failed\n", conv, stalled, maxit, failed);
        for (auto v : {backtest::DriftVariant::RnDrift, backtest::DriftVariant::NoDrift}) {
            const auto all = backtest::score(res.stats, v);
            const auto zero = backtest::score(res.stats, v, "zero");
            const auto payer = backtest::score(res.stats, v, "payer");
            std::printf("%-8s green %d amber %d red %d not_tested %d, score %d (zero yields %d, payers %d)\n",
                        backtest::to_string(v), all.green, all.amber, all.red, all.not_tested, all.value(), zero.value(),
                        payer.value());
        }
        std::printf("wrote %s/backtest_{pits,stats,fits}.csv\n", args.out_dir.c_str());
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
    return 0;
}
