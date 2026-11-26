// Phase 5 demo: CVA, DVA, bilateral CVA / DVA, funding adjustments and credit sensitivities of a small book.
//
//   ccr_xva_demo [--paths N] [--cds <csv> --out-dir <dir>]
//
// 1. Bootstraps the discount curve (market/sample_par_curve.csv) and calibrates G2++ on the sample ATM normal vols,
//    exactly as ccr_exposure_demo.
// 2. Book: the Phase 3 netting sets BANK_A, FUND_B, CORP_C (no CSA) and the BANK_A trades again under the Phase 4
//    zero-threshold VM CSA with a 10 business day MPoR as BANK_A_VM.
// 3. Credit: CDS par spreads from market/sample_cds_spreads.csv (name, tenor_years, par_spread_bp). A set uses the curve
//    named like itself if the file has one, else `counterparty`; the bank's own curve is `own`. Recovery 40%.
//    Hazard curves are bootstrapped off the Phase 1 discount curve.
// 4. Simulates N (default 10,000) antithetic paths with the Phase 3 seed on the collateral-bracketed reporting dates,
//    prices the cube, collateralises BANK_A_VM and computes CVA, DVA, BCVA, BDVA, FCA, FBA per set and in total, each
//    with its Monte Carlo s.e., with a flat symmetric 100 bp funding spread, plus the CS01 ladder and the parallel
//    CS01 by re-bootstrapping on the same exposures, and the rates delta of the CVA (+1 bp, common random numbers).
// 5. Writes out_dir/xva_summary.csv and out_dir/xva_cs01.csv (default results/); python/run_xva_report.py turns them into
//    xva_report.md.
//
// --cds <csv> --out-dir <dir> runs the same on other quotes (for example the Phase 1b proxy curves under data/derived).
// Licensed ICE-derived numbers must never reach results/: --cds requires --out-dir and an --out-dir inside results/
// is refused.
#include "ccr/calib/g2pp_calibrator.hpp"
#include "ccr/collateral/collateral.hpp"
#include "ccr/credit/hazard_curve.hpp"
#include "ccr/curve/discount_curve.hpp"
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/market/market_data.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/sim/grid.hpp"
#include "ccr/trade/european_swaption.hpp"
#include "ccr/trade/interest_rate_swap.hpp"
#include "ccr/xva/xva.hpp"

#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ccr;
namespace fs = std::filesystem;

namespace {

constexpr double kFundingSpread = 0.01; // flat symmetric funding spread (borrow = lend), 100 bp
constexpr double kRecovery = 0.4;
constexpr std::uint64_t kSeed = 2026;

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
    std::string prefix; // trade id prefix, to keep ids unique across the sets that share a book

    // offset: strike minus the par rate of the swap, in rate units.
    void swap(const std::string& id, double notional_mm, bool payer, double start, double mat, double offset,
              int float_freq = 4) const {
        trade::SwapSpec s;
        s.trade_id = prefix + id;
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
        s.trade_id = prefix + id;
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

struct Args {
    std::optional<std::string> cds, out_dir;
    std::size_t n_paths{10000};
};

Args parse_args(int argc, char** argv) {
    Args a;
    for (int i = 1; i < argc; ++i) {
        const std::string k = argv[i];
        const auto value = [&]() -> std::string {
            if (i + 1 >= argc) throw std::invalid_argument("missing value after " + k);
            return argv[++i];
        };
        if (k == "--cds") a.cds = value();
        else if (k == "--out-dir") a.out_dir = value();
        else if (k == "--paths") {
            const std::string v = value();
            char* end = nullptr;
            const long long n = std::strtoll(v.c_str(), &end, 10);
            if (end == v.c_str() || *end != '\0' || n <= 0)
                throw std::invalid_argument("--paths must be a positive even number, got '" + v + "'");
            a.n_paths = static_cast<std::size_t>(n);
        }
        else throw std::invalid_argument("unknown argument '" + k + "' (usage: ccr_xva_demo [--paths N] [--cds <csv> --out-dir <dir>])");
    }
    if (a.n_paths == 0 || a.n_paths % 2 != 0) throw std::invalid_argument("--paths must be a positive even number");
    if (a.cds && !a.out_dir)
        throw std::invalid_argument("--cds requires --out-dir (derived CDS numbers must never be written to results/)");
    if (a.cds) {
        // Walk from out-dir up through every existing ancestor and refuse if any of them IS results/
        // (fs::equivalent compares file identity, so case variants, 8.3 short names, \\?\ prefixes and
        // symlinks are caught; a string comparison is not enough on case-insensitive NTFS).
        std::error_code ec;
        const fs::path res(CCR_RESULTS_DIR);
        // Strip a Win32 device/long-path prefix (\\?\ or \\.\, either slash) before any path arithmetic:
        // MinGW's fs::absolute treats it as a relative component.
        std::string raw = *a.out_dir;
        for (auto& c : raw)
            if (c == '\\') c = '/';
        if (raw.rfind("//?/", 0) == 0 || raw.rfind("//./", 0) == 0) raw.erase(0, 4);
        fs::path p = fs::absolute(fs::path(raw), ec);
        if (ec) throw std::invalid_argument("--out-dir: cannot resolve " + *a.out_dir);
        p = p.lexically_normal();
        p.make_preferred(); // "//?/C:/..." -> "\\?\C:\..." so the Win32 calls below understand it
        // Second line of defence: case-insensitive string match with any \\?\ prefix stripped.
        const auto key = [](const fs::path& q) {
            std::string s = fs::absolute(q).lexically_normal().generic_string();
            for (const char* pre : {"//?/", "//./"})
                if (s.rfind(pre, 0) == 0) s.erase(0, 4);
            for (auto& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            while (s.size() > 3 && s.back() == '/') s.pop_back();
            return s;
        };
        const std::string res_key = key(res);
        if (const std::string out_key = key(p);
            out_key == res_key || out_key.rfind(res_key + "/", 0) == 0)
            throw std::invalid_argument("--out-dir must not be inside results/ when --cds is given: " + *a.out_dir);
        for (;;) {
            std::error_code e2;
            if (fs::exists(p, e2) && fs::equivalent(p, res, e2))
                throw std::invalid_argument("--out-dir must not be inside results/ when --cds is given: " + *a.out_dir);
            if (!p.has_relative_path()) break; // reached the root
            const auto parent = p.parent_path();
            if (parent == p) break;
            p = parent;
        }
    }
    return a;
}

void write_summary(const std::string& path, const exposure::Portfolio& pf, const std::vector<std::string>& curve_names,
                   const xva::PortfolioXva& res, const std::vector<std::pair<std::string, std::string>>& meta) {
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) throw std::runtime_error("cannot write " + path);
    for (const auto& [k, v] : meta) std::fprintf(f, "# %s: %s\n", k.c_str(), v.c_str());
    std::fprintf(f, "netting_set,counterparty_curve,collateralised");
    for (const char* m : {"cva", "dva", "bcva", "bdva", "fca", "fba", "total"}) std::fprintf(f, ",%s,%s_se", m, m);
    std::fprintf(f, "\n");
    const auto row = [&](const xva::SetXva& s, const std::string& curve, int coll) {
        std::fprintf(f, "%s,%s,%d", s.netting_set_id.c_str(), curve.c_str(), coll);
        for (std::size_t k = 0; k < xva::kNumMeasures; ++k) std::fprintf(f, ",%.17g,%.17g", s.est[k].value, s.est[k].se);
        std::fprintf(f, "\n");
    };
    for (std::size_t s = 0; s < res.sets.size(); ++s)
        row(res.sets[s], curve_names[s], pf.netting_sets()[s].csa ? 1 : 0);
    row(res.total, "-", 0);
    std::fclose(f);
}

void write_cs01(const std::string& path, const std::vector<xva::SetCs01>& cs, const std::vector<std::string>& curve_names,
                const std::vector<std::pair<std::string, std::string>>& meta) {
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) throw std::runtime_error("cannot write " + path);
    for (const auto& [k, v] : meta) std::fprintf(f, "# %s: %s\n", k.c_str(), v.c_str());
    std::fprintf(f, "netting_set,counterparty_curve,tenor_years,cva_cs01,bcva_cs01,bdva_cs01\n");
    for (std::size_t s = 0; s < cs.size(); ++s) {
        const auto& c = cs[s];
        if (c.cpty_tenors != c.own_tenors)
            throw std::runtime_error("the counterparty and own curves must share their tenors for the CS01 table");
        for (std::size_t j = 0; j < c.cpty_tenors.size(); ++j)
            std::fprintf(f, "%s,%s,%g,%.17g,%.17g,%.17g\n", c.netting_set_id.c_str(), curve_names[s].c_str(), c.cpty_tenors[j],
                         c.cva[j], c.bcva[j], c.bdva[j]);
        std::fprintf(f, "%s,%s,parallel,%.17g,%.17g,%.17g\n", c.netting_set_id.c_str(), curve_names[s].c_str(), c.parallel_cva,
                     c.parallel_bcva, c.parallel_bdva);
    }
    std::fclose(f);
}

} // namespace

int main(int argc, char** argv) {
    try {
        const Args args = parse_args(argc, argv);
        const std::string out_dir = args.out_dir ? *args.out_dir : std::string(CCR_RESULTS_DIR);
        const std::string cds_path = args.cds ? *args.cds : std::string(CCR_MARKET_DIR "/sample_cds_spreads.csv");

        // ---- model ---------------------------------------------------------------------------------
        const auto par = market::load_par_curve_csv(CCR_MARKET_DIR "/sample_par_curve.csv");
        const auto curve = curve::bootstrap_par_curve(par.tenors, par.par_yields);
        const auto quotes = market::load_swaption_vols_csv(CCR_MARKET_DIR "/sample_swaption_normal_vols.csv");
        const auto cal = calib::calibrate_g2pp(curve, quotes);
        const model::G2pp model(curve, cal.params);
        std::printf("G2++ calibrated on %zu quotes: a=%.4f b=%.4f sigma=%.5f eta=%.5f rho=%.3f  rmse=%.2f bp\n", quotes.size(),
                    cal.params.a, cal.params.b, cal.params.sigma, cal.params.eta, cal.params.rho, cal.rmse_bp);

        // ---- book ----------------------------------------------------------------------------------
        collateral::Csa vm; // zero threshold, MTA 0, no rounding, two-way, MPoR 10 business days
        exposure::Portfolio pf;
        pf.add_netting_set({"BANK_A", "Bank A"});
        pf.add_netting_set({"FUND_B", "Fund B"});
        pf.add_netting_set({"CORP_C", "Corporate C"});
        pf.add_netting_set({"BANK_A_VM", "Bank A", vm});
        {
            const Builder a{curve, pf, "BANK_A", ""};
            a.bank_a_book();
            const Builder v{curve, pf, "BANK_A_VM", "VM_"};
            v.bank_a_book();
            const Builder b{curve, pf, "FUND_B", ""};
            b.swap("B1", 200, false, 0.0, 7.0, 0.003);
            b.swap("B2", 120, false, 0.0, 4.0, 0.0);
            b.swap("B3", 90, true, 2.0, 5.0, -0.002);
            b.swaption("B4", 100, false, false, 2.0, 7.0, -0.002);
            const Builder c{curve, pf, "CORP_C", ""};
            c.swap("C1", 50, false, 0.0, 15.0, 0.002);
            c.swap("C2", 40, false, 0.0, 10.0, 0.0);
            c.swap("C3", 60, true, 0.0, 2.0, 0.001);
        }

        // ---- credit --------------------------------------------------------------------------------
        const auto cds = credit::load_cds_spreads_csv(cds_path);
        if (!cds.count("own")) throw std::invalid_argument("the CDS file has no curve named 'own'");
        if (!cds.count("counterparty")) throw std::invalid_argument("the CDS file has no curve named 'counterparty'");
        std::vector<std::string> curve_names;
        std::vector<xva::CreditName> names;
        std::vector<credit::HazardCurve> hazards;
        for (const auto& ns : pf.netting_sets()) {
            const std::string name = cds.count(ns.id) ? ns.id : "counterparty";
            curve_names.push_back(name);
            names.push_back({cds.at(name), kRecovery});
            hazards.push_back(credit::bootstrap_hazard_curve(curve, names.back().quotes, kRecovery));
        }
        const xva::CreditName own{cds.at("own"), kRecovery};
        const auto own_curve = credit::bootstrap_hazard_curve(curve, own.quotes, kRecovery);
        std::printf("\nCDS curves (recovery %.0f%%), bootstrapped hazard rate of the first and the last interval:\n",
                    100.0 * kRecovery);
        std::printf("  %-14s %9.5f %9.5f   (own)\n", "own", own_curve.hazards().front(), own_curve.hazards().back());
        for (std::size_t s = 0; s < hazards.size(); ++s)
            std::printf("  %-14s %9.5f %9.5f   (%s)\n", curve_names[s].c_str(), hazards[s].hazards().front(),
                        hazards[s].hazards().back(), pf.netting_sets()[s].id.c_str());

        // ---- simulation and exposures --------------------------------------------------------------
        const auto reporting = collateral::collateral_report_dates(pf, sim::default_exposure_dates(pf.last_date()));
        const auto grid = exposure::portfolio_grid(pf, collateral::collateral_cube_dates(pf, reporting));
        sim::SimConfig cfg;
        cfg.n_paths = args.n_paths;
        cfg.seed = kSeed;
        cfg.antithetic = true;
        const auto exposures = xva::simulate_exposures(pf, model, grid, cfg, reporting);
        std::printf("\n%zu paths (pseudo, antithetic), %zu reporting dates, %zu grid points\n", args.n_paths, reporting.size(),
                    grid.size());

        // ---- XVA -------------------------------------------------------------------------------------
        xva::XvaOptions opts;
        opts.borrow = xva::FundingCurve::flat(kFundingSpread);
        const auto res = xva::compute_xva(exposures, hazards, own_curve, opts);
        const auto line = [](const char* name, const xva::Estimate& e) { std::printf("  %-6s %14.0f +- %-8.0f", name, e.value, e.se); };
        std::printf("\nXVA (positive amounts; total = -BCVA + BDVA - FCA, FBA excluded), funding spread %.0f bp flat\n",
                    1e4 * kFundingSpread);
        std::vector<const xva::SetXva*> all;
        for (const auto& s : res.sets) all.push_back(&s);
        all.push_back(&res.total);
        for (const auto* s : all) {
            std::printf("%s\n", s->netting_set_id.c_str());
            line("CVA", s->cva());
            line("DVA", s->dva());
            std::printf("\n");
            line("BCVA", s->bcva());
            line("BDVA", s->bdva());
            std::printf("\n");
            line("FCA", s->fca());
            line("FBA", s->fba());
            line("total", s->total());
            std::printf("\n");
        }

        // ---- CS01 --------------------------------------------------------------------------------------
        const auto cs = xva::cs01(curve, exposures, names, own, opts);
        std::printf("\nCS01 (change per +1 bp on the par CDS spreads, same exposures); parallel:\n");
        std::printf("  %-10s %12s %12s %12s\n", "set", "CVA", "BCVA", "BDVA(own)");
        for (const auto& c : cs)
            std::printf("  %-10s %12.2f %12.2f %12.2f\n", c.netting_set_id.c_str(), c.parallel_cva, c.parallel_bcva, c.parallel_bdva);

        // ---- rates delta of the CVA (+1 bp parallel shift, common random numbers) -----------------------
        const model::G2pp bumped(xva::shifted_curve(curve, 1e-4), cal.params);
        const auto ex_up = xva::simulate_exposures(pf, bumped, grid, cfg, reporting);
        const auto res_up = xva::compute_xva(ex_up, hazards, own_curve, opts);
        const auto delta = xva::xva_change(res, res_up, 1.0);
        std::printf("\nRates delta of the CVA per +1 bp parallel curve shift (same random numbers, hazard curves held fixed):\n");
        for (std::size_t s = 0; s < delta.sets.size(); ++s)
            std::printf("  %-10s %10.2f +- %.2f\n", delta.sets[s].netting_set_id.c_str(), delta.sets[s].get(xva::Measure::Cva).value,
                        delta.sets[s].get(xva::Measure::Cva).se);
        std::printf("  %-10s %10.2f +- %.2f\n", "TOTAL", delta.total.get(xva::Measure::Cva).value, delta.total.get(xva::Measure::Cva).se);

        // ---- CSV -----------------------------------------------------------------------------------------
        fs::create_directories(out_dir);
        const std::vector<std::pair<std::string, std::string>> meta{
            {"n_paths", std::to_string(args.n_paths)},
            {"rng", "pseudo"},
            {"antithetic", "1"},
            {"seed", std::to_string(kSeed)},
            {"rule", "midpoint"},
            {"recovery", std::to_string(kRecovery)},
            {"funding_spread_bp", std::to_string(1e4 * kFundingSpread)},
            {"include_fba", "0"},
            {"cds_file", fs::path(cds_path).filename().string()},
        };
        const std::string sum_path = (fs::path(out_dir) / "xva_summary.csv").string();
        const std::string cs_path = (fs::path(out_dir) / "xva_cs01.csv").string();
        write_summary(sum_path, pf, curve_names, res, meta);
        write_cs01(cs_path, cs, curve_names, meta);
        std::printf("\nwrote %s\nwrote %s\n", sum_path.c_str(), cs_path.c_str());
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
