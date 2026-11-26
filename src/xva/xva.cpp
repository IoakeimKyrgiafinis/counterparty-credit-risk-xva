#include "ccr/xva/xva.hpp"

#include "ccr/math/compensated_sum.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace ccr::xva {

namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr std::size_t kM = kNumMeasures;
constexpr std::size_t iCva = 0, iDva = 1, iBcva = 2, iBdva = 3, iFca = 4, iFba = 5, iTot = 6;
} // namespace

// ---- funding curve -----------------------------------------------------------------------------------

void FundingCurve::validate(const char* what) const {
    if (tenors.empty() || tenors.size() != spreads.size())
        throw std::invalid_argument(std::string(what) + ": tenors and spreads must be non-empty and of the same size.");
    double prev = 0.0;
    for (std::size_t k = 0; k < tenors.size(); ++k) {
        if (!(std::isfinite(tenors[k]) && tenors[k] > prev))
            throw std::invalid_argument(std::string(what) + ": tenors must be finite, > 0 and strictly increasing.");
        if (!(std::isfinite(spreads[k]) && spreads[k] >= 0.0))
            throw std::invalid_argument(std::string(what) + ": spreads must be finite and >= 0.");
        prev = tenors[k];
    }
}

double FundingCurve::spread(double t) const {
    const std::size_t k = static_cast<std::size_t>(std::lower_bound(tenors.begin(), tenors.end(), t) - tenors.begin());
    return k == tenors.size() ? spreads.back() : spreads[k];
}

// ---- discounted exposure -------------------------------------------------------------------------------

namespace {

using RowFn = std::function<std::span<const double>(std::size_t)>;
using DiscFn = std::function<std::span<const double>(std::size_t, std::vector<double>&)>;

DiscountedExposure make_impl(std::string id, std::span<const double> dates, std::size_t n, const RowFn& v_of,
                             const DiscFn& d_of, const exposure::SamplingInfo& sampling, int n_threads) {
    const std::size_t nd = dates.size();
    if (nd == 0) throw std::invalid_argument("discounted exposure: no exposure dates.");
    for (std::size_t d = 0; d < nd; ++d) {
        if (!std::isfinite(dates[d])) throw std::invalid_argument("discounted exposure: non-finite date.");
        if (d > 0 && !(dates[d] > dates[d - 1]))
            throw std::invalid_argument("discounted exposure: dates must be strictly increasing.");
    }
    if (n == 0) throw std::invalid_argument("discounted exposure: no paths.");
    if (n_threads < 0) throw std::invalid_argument("discounted exposure: n_threads must be >= 0.");

    // Units of iid means: as exposure::compute_profiles.
    std::size_t m = 1;
    bool single_sequence = false;
    if (sampling.rng == sim::RngKind::Pseudo) {
        if (sampling.antithetic) {
            if (n % 2 != 0) throw std::invalid_argument("discounted exposure: antithetic sampling needs an even number of paths.");
            m = 2;
        }
    } else {
        const std::size_t r = sampling.n_replicates;
        if (r == 0) throw std::invalid_argument("discounted exposure: n_replicates must be >= 1.");
        if (r == 1) {
            single_sequence = true;
            m = n;
        } else {
            if (n % r != 0) throw std::invalid_argument("discounted exposure: n_paths must be a multiple of n_replicates.");
            m = n / r;
        }
    }
    const std::size_t nu = n / m;

    DiscountedExposure out;
    out.netting_set_id = std::move(id);
    out.dates.assign(dates.begin(), dates.end());
    out.n_paths = n;
    out.n_units = nu;
    out.sampling = sampling;
    out.se_available = !single_sequence && nu >= 2;
    out.dee.assign(nd, 0.0);
    out.dene.assign(nd, 0.0);
    out.dee_units.assign(nd * nu, 0.0);
    out.dene_units.assign(nd * nu, 0.0);
    std::vector<char> bad(nd, 0);
    const double inv_m = 1.0 / static_cast<double>(m);
    const double inv_u = 1.0 / static_cast<double>(nu);

#ifdef _OPENMP
    const int nt = n_threads > 0 ? n_threads : omp_get_max_threads();
#pragma omp parallel num_threads(nt)
#endif
    {
        std::vector<double> dscratch;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (std::ptrdiff_t di = 0; di < static_cast<std::ptrdiff_t>(nd); ++di) {
            const auto d = static_cast<std::size_t>(di);
            const double* V = v_of(d).data();
            const double* D = d_of(d, dscratch).data();
            math::CompensatedSum tot_pos, tot_neg;
            bool finite = true;
            for (std::size_t u = 0; u < nu; ++u) {
                math::CompensatedSum sp, sn;
                for (std::size_t p = u * m; p < (u + 1) * m; ++p) {
                    const double v = V[p], df = D[p];
                    if (!std::isfinite(v) || !std::isfinite(df)) finite = false;
                    sp.add(df * (v > 0.0 ? v : 0.0));
                    sn.add(df * (v < 0.0 ? v : 0.0));
                }
                const double a = sp.value() * inv_m, b = sn.value() * inv_m;
                out.dee_units[d * nu + u] = a;
                out.dene_units[d * nu + u] = b;
                tot_pos.add(a);
                tot_neg.add(b);
            }
            if (!finite) {
                bad[d] = 1;
                continue;
            }
            out.dee[d] = tot_pos.value() * inv_u;
            out.dene[d] = tot_neg.value() * inv_u;
        }
    }
    for (std::size_t d = 0; d < nd; ++d)
        if (bad[d])
            throw std::invalid_argument("discounted exposure: non-finite value or discount factor at date index " +
                                        std::to_string(d) + ".");
    return out;
}

} // namespace

DiscountedExposure make_discounted_exposure(std::string netting_set_id, std::span<const double> dates,
                                            std::span<const std::span<const double>> values,
                                            std::span<const std::span<const double>> discounts,
                                            const exposure::SamplingInfo& sampling, int n_threads) {
    const std::size_t nd = dates.size();
    if (nd == 0) throw std::invalid_argument("discounted exposure: no exposure dates.");
    if (values.size() != nd || discounts.size() != nd)
        throw std::invalid_argument("discounted exposure: values and discounts need one row per date.");
    const std::size_t n = values[0].size();
    for (std::size_t d = 0; d < nd; ++d)
        if (values[d].size() != n || discounts[d].size() != n)
            throw std::invalid_argument("discounted exposure: every row must have the same number of paths (date index " +
                                        std::to_string(d) + ").");
    return make_impl(
        std::move(netting_set_id), dates, n, [&](std::size_t d) { return values[d]; },
        [&](std::size_t d, std::vector<double>&) { return discounts[d]; }, sampling, n_threads);
}

DiscountedExposure discounted_exposure(std::string netting_set_id, const exposure::MtmCube& cube,
                                       const sim::ScenarioSet& sc, std::size_t set, int n_threads) {
    if (set >= cube.n_sets) throw std::invalid_argument("discounted_exposure: netting set index out of range.");
    if (sc.n_paths != cube.n_paths)
        throw std::invalid_argument("discounted_exposure: scenario set and cube have different path counts.");
    for (const std::size_t k : cube.grid_index)
        if (k >= sc.n_dates()) throw std::invalid_argument("discounted_exposure: cube grid index outside the scenario set.");
    const std::size_t n = cube.n_paths;
    return make_impl(
        std::move(netting_set_id), cube.dates, n, [&](std::size_t d) { return cube.set_row(set, d); },
        [&](std::size_t d, std::vector<double>& scratch) {
            scratch.resize(n);
            const double* lr = sc.log_disc_row(cube.grid_index[d]);
            for (std::size_t p = 0; p < n; ++p) scratch[p] = std::exp(lr[p]);
            return std::span<const double>(scratch.data(), n);
        },
        exposure::SamplingInfo::from(sc), n_threads);
}

DiscountedExposure discounted_exposure(std::string netting_set_id, const collateral::CollateralisedSet& cs,
                                       const exposure::MtmCube& cube, const sim::ScenarioSet& sc, int n_threads) {
    if (cs.n_paths != cube.n_paths || sc.n_paths != cube.n_paths)
        throw std::invalid_argument(
            "discounted_exposure: collateralised set, cube and scenario set have different path counts.");
    if (cs.net_values.size() != cs.dates.size() * cs.n_paths)
        throw std::invalid_argument("discounted_exposure: collateralised set is inconsistent (net_values size).");
    std::vector<std::size_t> grid_idx(cs.dates.size());
    for (std::size_t d = 0; d < cs.dates.size(); ++d) {
        grid_idx[d] = cube.grid_index[collateral::cube_date_index(cube, cs.dates[d])];
        if (grid_idx[d] >= sc.n_dates())
            throw std::invalid_argument("discounted_exposure: cube grid index outside the scenario set.");
    }
    const std::size_t n = cs.n_paths;
    return make_impl(
        std::move(netting_set_id), cs.dates, n, [&](std::size_t d) { return cs.net_row(d); },
        [&](std::size_t d, std::vector<double>& scratch) {
            scratch.resize(n);
            const double* lr = sc.log_disc_row(grid_idx[d]);
            for (std::size_t p = 0; p < n; ++p) scratch[p] = std::exp(lr[p]);
            return std::span<const double>(scratch.data(), n);
        },
        exposure::SamplingInfo::from(sc), n_threads);
}

std::vector<DiscountedExposure> discounted_exposures(const exposure::Portfolio& pf, const exposure::MtmCube& cube,
                                                     const sim::ScenarioSet& sc, std::span<const double> reporting_dates,
                                                     const collateral::CollateralOptions& copts, int n_threads) {
    const std::span<const double> dates = reporting_dates.empty() ? std::span<const double>(cube.dates) : reporting_dates;
    std::vector<DiscountedExposure> out;
    for (std::size_t s = 0; s < pf.netting_sets().size(); ++s) {
        const auto cs = collateral::apply_csa(pf, cube, s, dates, copts);
        out.push_back(discounted_exposure(pf.netting_sets()[s].id, cs, cube, sc, n_threads));
    }
    return out;
}

std::vector<DiscountedExposure> simulate_exposures(const exposure::Portfolio& pf, const model::G2pp& model,
                                                   const sim::SimGrid& grid, const sim::SimConfig& cfg,
                                                   std::span<const double> reporting_dates,
                                                   const trade::FixingHistory& fixings,
                                                   const collateral::CollateralOptions& copts) {
    const auto sc = sim::G2ppSimulator(model, grid.times).simulate(cfg);
    exposure::CubeOptions co;
    co.n_threads = cfg.n_threads;
    const auto cube = exposure::compute_mtm_cube(pf, model, sc, grid, fixings, co);
    collateral::CollateralOptions c = copts;
    c.n_threads = cfg.n_threads;
    return discounted_exposures(pf, cube, sc, reporting_dates, c, cfg.n_threads);
}

curve::DiscountCurve shifted_curve(const curve::DiscountCurve& curve, double shift) {
    if (!std::isfinite(shift)) throw std::invalid_argument("shifted_curve: shift must be finite.");
    if (curve.empty()) throw std::invalid_argument("shifted_curve: empty curve.");
    std::vector<double> t = curve.times(), df = curve.dfs();
    for (std::size_t k = 0; k < t.size(); ++k) df[k] *= std::exp(-shift * t[k]);
    return curve::DiscountCurve(std::move(t), std::move(df));
}

// ---- XVA ------------------------------------------------------------------------------------------------

namespace {

// Coefficients c_m[d] with measure_m = sum_d c_m[d] x[d], x = dEE (Cva, Bcva, Fca) or -dENE (Dva, Bdva, Fba).
struct Coeffs {
    std::array<std::vector<double>, 6> c; // indexed by iCva .. iFba
};

void check_exposure(const DiscountedExposure& e) {
    const std::size_t nd = e.dates.size();
    if (nd < 2) throw std::invalid_argument("compute_xva: exposure needs at least 2 dates.");
    if (std::abs(e.dates.front()) > sim::kTimeTol) throw std::invalid_argument("compute_xva: the first exposure date must be 0.");
    for (std::size_t d = 1; d < nd; ++d)
        if (!(e.dates[d] > e.dates[d - 1])) throw std::invalid_argument("compute_xva: exposure dates must be strictly increasing.");
    if (e.dee.size() != nd || e.dene.size() != nd || e.n_units == 0 || e.dee_units.size() != nd * e.n_units ||
        e.dene_units.size() != nd * e.n_units)
        throw std::invalid_argument("compute_xva: inconsistent exposure sizes.");
}

Coeffs make_coeffs(std::span<const double> dates, const credit::HazardCurve& cpty, const credit::HazardCurve& own,
                   const XvaOptions& opts) {
    const std::size_t nd = dates.size();
    const double lgd_c = 1.0 - cpty.recovery(), lgd_b = 1.0 - own.recovery();
    const FundingCurve& sf = opts.borrow;
    const FundingCurve& sl = opts.lend ? *opts.lend : opts.borrow;
    std::array<std::vector<double>, 6> w;
    for (auto& v : w) v.assign(nd + 1, 0.0); // w[k][i]: weight of interval i (1..nd-1); w[k][0] = w[k][nd] = 0
    double sc0 = 1.0, sb0 = 1.0; // S(dates[0]) = S(0) = 1 since dates[0] == 0
    for (std::size_t i = 1; i < nd; ++i) {
        const double t0 = dates[i - 1], t1 = dates[i], tm = 0.5 * (t0 + t1), dt = t1 - t0;
        const double sc1 = cpty.survival(t1), sb1 = own.survival(t1);
        const double scm = cpty.survival(tm), sbm = own.survival(tm);
        const double dpc = sc0 - sc1, dpb = sb0 - sb1;
        w[iCva][i] = lgd_c * dpc;
        w[iBcva][i] = lgd_c * dpc * sbm;
        w[iDva][i] = lgd_b * dpb;
        w[iBdva][i] = lgd_b * dpb * scm;
        const double joint = scm * sbm * dt;
        w[iFca][i] = sf.spread(tm) * joint;
        w[iFba][i] = sl.spread(tm) * joint;
        sc0 = sc1;
        sb0 = sb1;
    }
    Coeffs out;
    for (std::size_t k = 0; k < 6; ++k) {
        out.c[k].assign(nd, 0.0);
        for (std::size_t d = 0; d < nd; ++d)
            out.c[k][d] = opts.rule == Rule::Midpoint ? 0.5 * (w[k][d] + w[k][d + 1]) : w[k][d];
    }
    return out;
}

void check_options(const XvaOptions& opts) {
    opts.borrow.validate("XvaOptions::borrow");
    if (opts.lend) opts.lend->validate("XvaOptions::lend");
}

double total_of(const std::array<double, kM>& v, bool include_fba) {
    return -v[iBcva] + v[iBdva] - v[iFca] + (include_fba ? v[iFba] : 0.0);
}

// Mean, s.e. of a vector of unit values.
Estimate mean_se(const std::vector<double>& u, bool se_ok) {
    const double n = static_cast<double>(u.size());
    math::CompensatedSum s;
    for (const double v : u) s.add(v);
    const double mean = s.value() / n;
    if (!se_ok) return {mean, kNaN};
    math::CompensatedSum q;
    for (const double v : u) q.add((v - mean) * (v - mean));
    return {mean, std::sqrt(q.value() / ((n - 1.0) * n))};
}

SetXva from_means(const DiscountedExposure& e, const Coeffs& cf, const XvaOptions& opts) {
    SetXva r;
    r.netting_set_id = e.netting_set_id;
    r.n_units = e.n_units;
    r.se_available = false;
    std::array<double, kM> v{};
    for (std::size_t d = 0; d < e.dates.size(); ++d)
        for (std::size_t k = 0; k < 6; ++k) {
            const bool neg = k == iDva || k == iBdva || k == iFba;
            v[k] += cf.c[k][d] * (neg ? -e.dene[d] : e.dee[d]);
        }
    v[iTot] = total_of(v, opts.include_fba);
    for (std::size_t k = 0; k < kM; ++k) r.est[k] = {v[k], kNaN};
    return r;
}

SetXva from_units(const DiscountedExposure& e, const Coeffs& cf, const XvaOptions& opts) {
    SetXva r;
    r.netting_set_id = e.netting_set_id;
    r.n_units = e.n_units;
    r.se_available = e.se_available;
    const std::size_t nu = e.n_units, nd = e.dates.size();
    for (std::size_t k = 0; k < 6; ++k) r.units[k].assign(nu, 0.0);
    r.units[iTot].assign(nu, 0.0);
    for (std::size_t d = 0; d < nd; ++d) {
        const double* a = e.dee_units.data() + d * nu;
        const double* b = e.dene_units.data() + d * nu;
        for (std::size_t u = 0; u < nu; ++u) {
            r.units[iCva][u] += cf.c[iCva][d] * a[u];
            r.units[iBcva][u] += cf.c[iBcva][d] * a[u];
            r.units[iFca][u] += cf.c[iFca][d] * a[u];
            r.units[iDva][u] -= cf.c[iDva][d] * b[u];
            r.units[iBdva][u] -= cf.c[iBdva][d] * b[u];
            r.units[iFba][u] -= cf.c[iFba][d] * b[u];
        }
    }
    for (std::size_t u = 0; u < nu; ++u)
        r.units[iTot][u] = -r.units[iBcva][u] + r.units[iBdva][u] - r.units[iFca][u] +
                           (opts.include_fba ? r.units[iFba][u] : 0.0);
    for (std::size_t k = 0; k < kM; ++k) r.est[k] = mean_se(r.units[k], e.se_available);
    return r;
}

} // namespace

SetXva compute_xva(const DiscountedExposure& exposure, const credit::HazardCurve& cpty, const credit::HazardCurve& own,
                   const XvaOptions& opts) {
    check_options(opts);
    check_exposure(exposure);
    const Coeffs cf = make_coeffs(exposure.dates, cpty, own, opts);
    return opts.standard_errors ? from_units(exposure, cf, opts) : from_means(exposure, cf, opts);
}

PortfolioXva compute_xva(std::span<const DiscountedExposure> exposures, std::span<const credit::HazardCurve> cpty,
                         const credit::HazardCurve& own, const XvaOptions& opts) {
    if (exposures.size() != cpty.size())
        throw std::invalid_argument("compute_xva: one counterparty curve per netting set is required.");
    PortfolioXva out;
    for (std::size_t k = 0; k < exposures.size(); ++k) out.sets.push_back(compute_xva(exposures[k], cpty[k], own, opts));
    out.total.netting_set_id = "TOTAL";
    if (out.sets.empty()) return out;
    for (std::size_t k = 1; k < exposures.size(); ++k) {
        const auto& a = exposures[0];
        const auto& b = exposures[k];
        if (b.n_units != a.n_units || b.se_available != a.se_available || b.sampling.rng != a.sampling.rng ||
            b.sampling.antithetic != a.sampling.antithetic || b.sampling.n_replicates != a.sampling.n_replicates)
            throw std::invalid_argument("compute_xva: all netting sets must come from the same simulation (n_units, sampling).");
    }
    out.total.n_units = out.sets[0].n_units;
    out.total.se_available = out.sets[0].se_available;
    if (opts.standard_errors) {
        for (std::size_t k = 0; k < kM; ++k) {
            out.total.units[k].assign(out.total.n_units, 0.0);
            for (const auto& s : out.sets)
                for (std::size_t u = 0; u < out.total.n_units; ++u) out.total.units[k][u] += s.units[k][u];
            out.total.est[k] = mean_se(out.total.units[k], out.total.se_available);
        }
    } else {
        for (std::size_t k = 0; k < kM; ++k) {
            double v = 0.0;
            for (const auto& s : out.sets) v += s.est[k].value;
            out.total.est[k] = {v, kNaN};
        }
    }
    return out;
}

PortfolioXvaChange xva_change(const PortfolioXva& base, const PortfolioXva& bumped, double scale) {
    if (!std::isfinite(scale)) throw std::invalid_argument("xva_change: scale must be finite.");
    if (base.sets.size() != bumped.sets.size())
        throw std::invalid_argument("xva_change: the runs have different numbers of netting sets.");
    const auto diff = [&](const SetXva& a, const SetXva& b) {
        if (a.n_units != b.n_units) throw std::invalid_argument("xva_change: the runs have different numbers of units.");
        for (std::size_t k = 0; k < kM; ++k)
            if (a.units[k].size() != a.n_units || b.units[k].size() != b.n_units)
                throw std::invalid_argument("xva_change: both runs need per-unit contributions (XvaOptions::standard_errors).");
        XvaChange c;
        c.netting_set_id = a.netting_set_id;
        for (std::size_t k = 0; k < kM; ++k) {
            std::vector<double> d(a.n_units);
            for (std::size_t u = 0; u < d.size(); ++u) d[u] = scale * (b.units[k][u] - a.units[k][u]);
            c.est[k] = mean_se(d, a.se_available && b.se_available);
        }
        return c;
    };
    PortfolioXvaChange out;
    for (std::size_t s = 0; s < base.sets.size(); ++s) out.sets.push_back(diff(base.sets[s], bumped.sets[s]));
    out.total = diff(base.total, bumped.total);
    return out;
}

// ---- CS01 --------------------------------------------------------------------------------------------------

std::vector<SetCs01> cs01(const curve::DiscountCurve& disc, std::span<const DiscountedExposure> exposures,
                          std::span<const CreditName> cpty, const CreditName& own, const XvaOptions& opts,
                          const Cs01Options& copts) {
    if (exposures.size() != cpty.size())
        throw std::invalid_argument("cs01: one counterparty name per netting set is required.");
    if (!(std::isfinite(copts.bump_bp) && copts.bump_bp != 0.0))
        throw std::invalid_argument("cs01: bump_bp must be finite and non-zero.");
    check_options(opts);
    XvaOptions mo = opts;
    mo.standard_errors = false;
    const double scale = 1.0 / copts.bump_bp;
    const auto boot = [&](const CreditName& n, std::size_t index = static_cast<std::size_t>(-1), double bump = 0.0) {
        const auto q = bump == 0.0 ? n.quotes : credit::bump_quotes(n.quotes, index, bump);
        return credit::bootstrap_hazard_curve(disc, q, n.recovery);
    };

    const credit::HazardCurve own_base = boot(own);
    std::vector<credit::HazardCurve> own_bumped; // one per own tenor, then the parallel one
    for (std::size_t j = 0; j <= own.quotes.size(); ++j) own_bumped.push_back(boot(own, j, copts.bump_bp));

    std::vector<SetCs01> out;
    for (std::size_t s = 0; s < exposures.size(); ++s) {
        const DiscountedExposure& e = exposures[s];
        check_exposure(e);
        const credit::HazardCurve c_base = boot(cpty[s]);
        const auto base = compute_xva(e, c_base, own_base, mo);
        SetCs01 r;
        r.netting_set_id = e.netting_set_id;
        const std::size_t nq = cpty[s].quotes.size();
        for (std::size_t j = 0; j <= nq; ++j) {
            const auto b = compute_xva(e, boot(cpty[s], j, copts.bump_bp), own_base, mo);
            const double dc = scale * (b.cva().value - base.cva().value);
            const double dbc = scale * (b.bcva().value - base.bcva().value);
            if (j < nq) {
                r.cpty_tenors.push_back(cpty[s].quotes[j].tenor);
                r.cva.push_back(dc);
                r.bcva.push_back(dbc);
            } else {
                r.parallel_cva = dc;
                r.parallel_bcva = dbc;
            }
        }
        for (std::size_t j = 0; j <= own.quotes.size(); ++j) {
            const auto b = compute_xva(e, c_base, own_bumped[j], mo);
            const double d = scale * (b.bdva().value - base.bdva().value);
            if (j < own.quotes.size()) {
                r.own_tenors.push_back(own.quotes[j].tenor);
                r.bdva.push_back(d);
            } else {
                r.parallel_bdva = d;
            }
        }
        out.push_back(std::move(r));
    }
    return out;
}

} // namespace ccr::xva
