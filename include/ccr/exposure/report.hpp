#pragma once
#include "ccr/collateral/collateral.hpp"
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/exposure/profiles.hpp"
#include "ccr/sim/g2pp_simulator.hpp"

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace ccr::exposure {

struct ReportOptions {
    ProfileOptions profiles;
    RegulatoryOptions regulatory;
    // Dates the report is written on (sorted, strictly increasing, starting at 0 for the regulatory metrics).
    // Empty (default): every cube date, which is the Phase 3 behaviour. Required when a netting set has a CSA,
    // because the cube then also holds margin dates (see collateral::collateral_cube_dates); every date
    // must be a cube date. Uncollateralised sets in the same run report on the same dates.
    // For CSA sets build these with collateral::collateral_report_dates: on plain dates a payment that
    // falls on a reporting date gets the weight of the whole preceding gap and EPE / EEPE are silently
    // overstated (demo VM_MPOR10 on the default dates: 1.68m instead of 1.16m).
    std::vector<double> report_dates;
    // Model and threads of the CSA application (netting sets with a CSA only).
    collateral::CollateralOptions collateral;
};

// Everything Phase 3 says about one netting set.
struct ExposureReport {
    std::string netting_set_id;
    std::string counterparty;
    double maturity{}; // last date with a live trade in the set (0 if the set has no trades)
    ExposureProfiles profiles;
    RegulatoryMetrics regulatory;
    // Phase 4: true if the profiles are collateralised exposure (the set has a CSA); `csa` and
    // `collateral_model` then describe it.
    bool collateralised{false};
    std::optional<collateral::Csa> csa;
    collateral::CollateralModel collateral_model{collateral::CollateralModel::Classical};
};

// Report of netting set `set` of an uncollateralised cube (a set with a CSA is collateralised on
// opts.report_dates, see collateral::apply_csa). maturity = max Trade::last_date() over the set's
// trades. Throws std::invalid_argument for an index out of range (and whatever compute_profiles /
// regulatory_metrics / apply_csa throw).
[[nodiscard]] ExposureReport make_exposure_report(const Portfolio& pf, const MtmCube& cube, const sim::ScenarioSet& sc,
                                                  std::size_t set, const ReportOptions& opts = {});

// One report per netting set, in portfolio order.
[[nodiscard]] std::vector<ExposureReport> make_exposure_reports(const Portfolio& pf, const MtmCube& cube,
                                                                const sim::ScenarioSet& sc,
                                                                const ReportOptions& opts = {});

// CSV of one report. Layout:
//   '#' comment lines "# key: value": netting_set, counterparty, n_paths, rng (pseudo | sobol),
//     antithetic (0/1), n_replicates, se_available (0/1), maturity, horizon, alpha, EPE, EEPE, EAD,
//     then per PFE level q: peak_pfe_<q%> and peak_pfe_date_<q%>, and a note on the PFE CI;
//     only for a collateralised report, right after counterparty: "# collateralised: 1" and "# csa_model"
//     (classical | instantaneous), "# csa_lag" (effective lag, years), csa_threshold_cpty, csa_threshold_own,
//     csa_mta, csa_independent_amount, csa_rounding, csa_mpor_years, csa_margin_frequency_years,
//     csa_two_way (0/1). Uncollateralised reports carry none of these lines (the Phase 3 layout);
//   header row:  time,ee,ene,dee,dene,mtm,eff_ee,ee_se,ene_se,dee_se,dene_se,mtm_se, then for each PFE
//     level: pfe_<q%>,pfe_<q%>_lo,pfe_<q%>_hi (q% = 100 q in %g format, e.g. pfe_95, pfe_99.5);
//   one row per exposure date. Values use 17 significant digits; unavailable s.e. are written "nan".
//   ee/ene/mtm/pfe are undiscounted (time-t money), dee/dene discounted to 0, eff_ee the Basel
//   effective EE. The PFE CI is the order-statistic interval of ccr::exposure::sample_quantiles, only
//   indicative for antithetic / RQMC samples.
// Throws std::runtime_error if the file cannot be written.
void write_exposure_csv(const ExposureReport& report, const std::string& path);

// File name used by write_exposure_csvs: "exposure_<id>.csv" with every character of the netting set
// id outside [A-Za-z0-9_.-] replaced by '_'.
[[nodiscard]] std::string exposure_csv_name(const std::string& netting_set_id);

// Writes dir / exposure_<netting_set_id>.csv for every report (creating dir if needed); returns the paths.
std::vector<std::string> write_exposure_csvs(const std::vector<ExposureReport>& reports, const std::string& dir);

} // namespace ccr::exposure
