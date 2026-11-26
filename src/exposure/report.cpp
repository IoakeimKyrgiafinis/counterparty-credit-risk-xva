#include "ccr/exposure/report.hpp"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>

namespace ccr::exposure {

namespace {

std::string fmt(double v) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.17g", v);
    return buf;
}

std::string level_name(double q) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%g", 100.0 * q);
    return buf;
}

} // namespace

ExposureReport make_exposure_report(const Portfolio& pf, const MtmCube& cube, const sim::ScenarioSet& sc,
                                    std::size_t set, const ReportOptions& opts) {
    if (set >= pf.netting_sets().size() || set >= cube.n_sets)
        throw std::invalid_argument("make_exposure_report: netting set index out of range.");
    ExposureReport r;
    r.netting_set_id = pf.netting_sets()[set].id;
    r.counterparty = pf.netting_sets()[set].counterparty;
    r.maturity = 0.0;
    for (std::size_t i = 0; i < pf.trades().size(); ++i)
        if (pf.netting_set_of(i) == set) r.maturity = std::max(r.maturity, pf.trades()[i]->last_date());
    const auto& ns = pf.netting_sets()[set];
    if (!ns.csa && opts.report_dates.empty()) {
        r.profiles = compute_profiles(cube, sc, set, opts.profiles);
    } else {
        // CSA and/or a chosen set of reporting dates: all values come from apply_csa (X = V without CSA).
        if (ns.csa && opts.report_dates.empty())
            throw std::invalid_argument("make_exposure_report: netting set '" + ns.id +
                                        "' has a CSA, set ReportOptions::report_dates (the cube also holds margin dates).");
        const auto cs = collateral::apply_csa(pf, cube, set, opts.report_dates, opts.collateral);
        r.profiles = compute_profiles(cs, cube, sc, opts.profiles);
        r.collateralised = ns.csa.has_value();
        r.csa = ns.csa;
        r.collateral_model = opts.collateral.model;
    }
    r.regulatory = regulatory_metrics(r.profiles, r.maturity, opts.regulatory);
    return r;
}

std::vector<ExposureReport> make_exposure_reports(const Portfolio& pf, const MtmCube& cube,
                                                  const sim::ScenarioSet& sc, const ReportOptions& opts) {
    std::vector<ExposureReport> out;
    for (std::size_t s = 0; s < pf.netting_sets().size(); ++s) out.push_back(make_exposure_report(pf, cube, sc, s, opts));
    return out;
}

void write_exposure_csv(const ExposureReport& r, const std::string& path) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("write_exposure_csv: cannot open " + path);
    const auto& p = r.profiles;
    const auto& g = r.regulatory;
    f << "# netting_set: " << r.netting_set_id << "\n";
    f << "# counterparty: " << r.counterparty << "\n";
    if (r.collateralised && r.csa) {
        const auto& c = *r.csa;
        f << "# collateralised: 1\n";
        f << "# csa_model: " << (r.collateral_model == collateral::CollateralModel::Instantaneous ? "instantaneous" : "classical")
          << "\n";
        f << "# csa_lag: " << fmt(collateral::effective_lag(c, r.collateral_model)) << "\n";
        f << "# csa_threshold_cpty: " << fmt(c.threshold_cpty) << "\n";
        f << "# csa_threshold_own: " << fmt(c.threshold_own) << "\n";
        f << "# csa_mta: " << fmt(c.mta) << "\n";
        f << "# csa_independent_amount: " << fmt(c.independent_amount) << "\n";
        f << "# csa_rounding: " << fmt(c.rounding) << "\n";
        f << "# csa_mpor_years: " << fmt(c.mpor_years) << "\n";
        f << "# csa_margin_frequency_years: " << fmt(c.margin_frequency_years) << "\n";
        f << "# csa_two_way: " << (c.two_way ? 1 : 0) << "\n";
    }
    f << "# n_paths: " << p.n_paths << "\n";
    f << "# rng: " << (p.sampling.rng == sim::RngKind::Sobol ? "sobol" : "pseudo") << "\n";
    f << "# antithetic: " << (p.sampling.antithetic ? 1 : 0) << "\n";
    f << "# n_replicates: " << p.sampling.n_replicates << "\n";
    f << "# se_available: " << (p.se_available ? 1 : 0) << "\n";
    f << "# maturity: " << fmt(g.maturity) << "\n";
    f << "# horizon: " << fmt(g.horizon) << "\n";
    f << "# alpha: " << fmt(g.alpha) << "\n";
    f << "# EPE: " << fmt(g.epe) << "\n";
    f << "# EEPE: " << fmt(g.eepe) << "\n";
    f << "# EAD: " << fmt(g.ead) << "\n";
    for (std::size_t j = 0; j < g.quantiles.size(); ++j) {
        f << "# peak_pfe_" << level_name(g.quantiles[j]) << ": " << fmt(g.peak_pfe[j]) << "\n";
        f << "# peak_pfe_date_" << level_name(g.quantiles[j]) << ": " << fmt(g.peak_pfe_date[j]) << "\n";
    }
    f << "# pfe_ci: order-statistic interval (normal approximation to Binomial(n, q)), indicative only for antithetic / RQMC samples\n";
    f << "time,ee,ene,dee,dene,mtm,eff_ee,ee_se,ene_se,dee_se,dene_se,mtm_se";
    for (const double q : p.quantiles) {
        const std::string n = level_name(q);
        f << ",pfe_" << n << ",pfe_" << n << "_lo,pfe_" << n << "_hi";
    }
    f << "\n";
    for (std::size_t d = 0; d < p.n_dates(); ++d) {
        f << fmt(p.dates[d]) << "," << fmt(p.ee[d]) << "," << fmt(p.ene[d]) << "," << fmt(p.dee[d]) << ","
          << fmt(p.dene[d]) << "," << fmt(p.mtm[d]) << "," << fmt(g.eff_ee[d]) << "," << fmt(p.ee_se[d]) << ","
          << fmt(p.ene_se[d]) << "," << fmt(p.dee_se[d]) << "," << fmt(p.dene_se[d]) << "," << fmt(p.mtm_se[d]);
        for (std::size_t j = 0; j < p.quantiles.size(); ++j)
            f << "," << fmt(p.pfe[j][d]) << "," << fmt(p.pfe_lo[j][d]) << "," << fmt(p.pfe_hi[j][d]);
        f << "\n";
    }
    f.flush();
    if (!f) throw std::runtime_error("write_exposure_csv: write failed for " + path);
}

std::string exposure_csv_name(const std::string& id) {
    std::string s = "exposure_";
    for (const char c : id) {
        const bool ok = (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' ||
                        c == '.' || c == '-';
        s.push_back(ok ? c : '_');
    }
    return s + ".csv";
}

std::vector<std::string> write_exposure_csvs(const std::vector<ExposureReport>& reports, const std::string& dir) {
    std::filesystem::create_directories(dir);
    std::vector<std::string> paths;
    for (const auto& r : reports) {
        const std::string path = (std::filesystem::path(dir) / exposure_csv_name(r.netting_set_id)).string();
        write_exposure_csv(r, path);
        paths.push_back(path);
    }
    return paths;
}

} // namespace ccr::exposure
