#include "ccr/exposure/profiles.hpp"

#include "ccr/math/compensated_sum.hpp"
#include "ccr/sim/grid.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace ccr::exposure {

namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
} // namespace

// ---- quantiles ---------------------------------------------------------------------------------

std::vector<QuantileEstimate> sample_quantiles_inplace(std::span<double> x, std::span<const double> qs, double z) {
    const std::size_t n = x.size();
    if (n == 0) throw std::invalid_argument("sample_quantiles: empty sample.");
    if (!(z >= 0.0) || !std::isfinite(z)) throw std::invalid_argument("sample_quantiles: z must be finite and >= 0.");
    struct Plan {
        std::size_t lo;     // 0-based index of x_(floor h)
        double frac;        // h - floor h
        std::size_t rl, ru; // 1-based CI ranks
    };
    std::vector<Plan> plan;
    std::vector<std::size_t> need; // 0-based order-statistic indices to place
    const double nd = static_cast<double>(n);
    for (const double q : qs) {
        if (!(q > 0.0 && q < 1.0))
            throw std::invalid_argument("sample_quantiles: quantile level must be in (0, 1), got " + std::to_string(q) + ".");
        const double h = (nd - 1.0) * q; // 0-based version of (n - 1) q + 1
        std::size_t lo = static_cast<std::size_t>(std::floor(h));
        double frac = h - static_cast<double>(lo);
        if (lo + 1 >= n) { // only n == 1 (q < 1 keeps h < n - 1 otherwise)
            lo = n - 1;
            frac = 0.0;
        }
        const double nq = nd * q;
        const double half = z * std::sqrt(nq * (1.0 - q));
        const double rl = std::clamp(std::floor(nq - half), 1.0, nd);
        const double ru = std::clamp(std::ceil(nq + half), 1.0, nd);
        plan.push_back({lo, frac, static_cast<std::size_t>(rl), static_cast<std::size_t>(ru)});
        need.push_back(lo);
        if (frac > 0.0) need.push_back(lo + 1);
        need.push_back(plan.back().rl - 1);
        need.push_back(plan.back().ru - 1);
    }
    std::sort(need.begin(), need.end(), std::greater<>());
    need.erase(std::unique(need.begin(), need.end()), need.end());
    // After nth_element(first, first + i, first + prev), x[i] is final and everything before it is
    // <= x[i]; the next (smaller) index only needs the prefix [0, i).
    std::size_t prev = n;
    for (const std::size_t i : need) {
        std::nth_element(x.begin(), x.begin() + static_cast<std::ptrdiff_t>(i), x.begin() + static_cast<std::ptrdiff_t>(prev));
        prev = i;
    }
    std::vector<QuantileEstimate> out;
    out.reserve(plan.size());
    for (const Plan& p : plan) {
        QuantileEstimate e;
        e.value = x[p.lo];
        if (p.frac > 0.0) e.value += p.frac * (x[p.lo + 1] - x[p.lo]);
        e.rank_lo = p.rl;
        e.rank_hi = p.ru;
        e.lo = x[p.rl - 1];
        e.hi = x[p.ru - 1];
        out.push_back(e);
    }
    return out;
}

std::vector<QuantileEstimate> sample_quantiles(std::span<const double> x, std::span<const double> qs, double z) {
    std::vector<double> copy(x.begin(), x.end());
    return sample_quantiles_inplace(copy, qs, z);
}

// ---- profiles ----------------------------------------------------------------------------------

namespace {

using RowFn = std::function<std::span<const double>(std::size_t)>;
using DiscFn = std::function<std::span<const double>(std::size_t, std::vector<double>&)>;

// Shared implementation: v_of(d) returns the n values of date d, d_of(d, scratch) the n discount factors
// (it may fill scratch, a per-thread buffer, and return a span over it).
ExposureProfiles compute_profiles_impl(std::span<const double> dates, std::size_t n, const RowFn& v_of,
                                       const DiscFn& d_of, const SamplingInfo& sampling, const ProfileOptions& opts) {
    const std::size_t nd = dates.size();
    if (nd == 0) throw std::invalid_argument("compute_profiles: no exposure dates.");
    for (std::size_t d = 0; d < nd; ++d) {
        if (!std::isfinite(dates[d])) throw std::invalid_argument("compute_profiles: non-finite date.");
        if (d > 0 && !(dates[d] > dates[d - 1]))
            throw std::invalid_argument("compute_profiles: dates must be strictly increasing.");
    }
    if (n == 0) throw std::invalid_argument("compute_profiles: no paths.");
    if (opts.quantiles.empty()) throw std::invalid_argument("compute_profiles: no PFE quantile levels.");
    for (const double q : opts.quantiles)
        if (!(q > 0.0 && q < 1.0)) throw std::invalid_argument("compute_profiles: quantile levels must be in (0, 1).");
    if (!(opts.ci_z >= 0.0) || !std::isfinite(opts.ci_z))
        throw std::invalid_argument("compute_profiles: ci_z must be finite and >= 0.");
    if (opts.n_threads < 0) throw std::invalid_argument("compute_profiles: n_threads must be >= 0.");

    // Standard-error units: groups of m consecutive paths whose means are iid.
    std::size_t m = 1;
    bool single_sequence = false;
    if (sampling.rng == sim::RngKind::Pseudo) {
        if (sampling.antithetic) {
            if (n % 2 != 0) throw std::invalid_argument("compute_profiles: antithetic sampling needs an even number of paths.");
            m = 2;
        }
    } else {
        const std::size_t r = sampling.n_replicates;
        if (r == 0) throw std::invalid_argument("compute_profiles: n_replicates must be >= 1.");
        if (r == 1) {
            single_sequence = true;
        } else {
            if (n % r != 0) throw std::invalid_argument("compute_profiles: n_paths must be a multiple of n_replicates.");
            m = n / r;
        }
    }
    const std::size_t n_units = n / m;
    const bool se_ok = !single_sequence && n_units >= 2;

    ExposureProfiles out;
    out.dates.assign(dates.begin(), dates.end());
    out.n_paths = n;
    out.sampling = sampling;
    out.se_available = se_ok;
    for (auto* v : {&out.ee, &out.ene, &out.dee, &out.dene, &out.mtm, &out.ee_se, &out.ene_se, &out.dee_se,
                    &out.dene_se, &out.mtm_se})
        v->assign(nd, 0.0);
    out.quantiles = opts.quantiles;
    out.pfe.assign(opts.quantiles.size(), std::vector<double>(nd, 0.0));
    out.pfe_lo = out.pfe;
    out.pfe_hi = out.pfe;
    std::vector<char> bad(nd, 0);

    const double inv_n = 1.0 / static_cast<double>(n);
    const double unit_scale = 1.0 / static_cast<double>(m);

#ifdef _OPENMP
    const int n_threads = opts.n_threads > 0 ? opts.n_threads : omp_get_max_threads();
#pragma omp parallel num_threads(n_threads)
#endif
    {
        std::vector<double> buf(n), dscratch;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (std::ptrdiff_t di = 0; di < static_cast<std::ptrdiff_t>(nd); ++di) {
            const auto d = static_cast<std::size_t>(di);
            const double* V = v_of(d).data();
            const double* D = d_of(d, dscratch).data();

            math::CompensatedSum s_ee, s_ene, s_dee, s_dene, s_mtm;
            bool finite = true;
            for (std::size_t p = 0; p < n; ++p) {
                const double v = V[p], df = D[p];
                if (!std::isfinite(v) || !std::isfinite(df)) finite = false;
                const double pos = v > 0.0 ? v : 0.0;
                const double neg = v < 0.0 ? v : 0.0;
                s_ee.add(pos);
                s_ene.add(neg);
                s_dee.add(df * pos);
                s_dene.add(df * neg);
                s_mtm.add(v);
                buf[p] = pos;
            }
            if (!finite) {
                bad[d] = 1;
                continue;
            }
            const double mee = s_ee.value() * inv_n, mene = s_ene.value() * inv_n, mdee = s_dee.value() * inv_n,
                         mdene = s_dene.value() * inv_n, mmtm = s_mtm.value() * inv_n;
            out.ee[d] = mee;
            out.ene[d] = mene;
            out.dee[d] = mdee;
            out.dene[d] = mdene;
            out.mtm[d] = mmtm;

            if (se_ok) {
                double q_ee = 0, q_ene = 0, q_dee = 0, q_dene = 0, q_mtm = 0; // sums of squared unit deviations
                for (std::size_t g = 0; g < n_units; ++g) {
                    double a = 0, b = 0, c = 0, e = 0, f = 0;
                    for (std::size_t p = g * m; p < (g + 1) * m; ++p) {
                        const double v = V[p], df = D[p];
                        const double pos = v > 0.0 ? v : 0.0;
                        const double neg = v < 0.0 ? v : 0.0;
                        a += pos;
                        b += neg;
                        c += df * pos;
                        e += df * neg;
                        f += v;
                    }
                    q_ee += (a * unit_scale - mee) * (a * unit_scale - mee);
                    q_ene += (b * unit_scale - mene) * (b * unit_scale - mene);
                    q_dee += (c * unit_scale - mdee) * (c * unit_scale - mdee);
                    q_dene += (e * unit_scale - mdene) * (e * unit_scale - mdene);
                    q_mtm += (f * unit_scale - mmtm) * (f * unit_scale - mmtm);
                }
                const double k = 1.0 / (static_cast<double>(n_units - 1) * static_cast<double>(n_units));
                out.ee_se[d] = std::sqrt(q_ee * k);
                out.ene_se[d] = std::sqrt(q_ene * k);
                out.dee_se[d] = std::sqrt(q_dee * k);
                out.dene_se[d] = std::sqrt(q_dene * k);
                out.mtm_se[d] = std::sqrt(q_mtm * k);
            } else {
                out.ee_se[d] = out.ene_se[d] = out.dee_se[d] = out.dene_se[d] = out.mtm_se[d] = kNaN;
            }

            const auto qe = sample_quantiles_inplace(buf, opts.quantiles, opts.ci_z);
            for (std::size_t j = 0; j < qe.size(); ++j) {
                out.pfe[j][d] = qe[j].value;
                out.pfe_lo[j][d] = qe[j].lo;
                out.pfe_hi[j][d] = qe[j].hi;
            }
        }
    }
    for (std::size_t d = 0; d < nd; ++d)
        if (bad[d])
            throw std::invalid_argument("compute_profiles: non-finite value or discount factor at date index " +
                                        std::to_string(d) + ".");
    return out;
}

} // namespace

ExposureProfiles compute_profiles(std::span<const double> dates, std::span<const std::span<const double>> values,
                                  std::span<const std::span<const double>> discounts, const SamplingInfo& sampling,
                                  const ProfileOptions& opts) {
    const std::size_t nd = dates.size();
    if (nd == 0) throw std::invalid_argument("compute_profiles: no exposure dates.");
    if (values.size() != nd || discounts.size() != nd)
        throw std::invalid_argument("compute_profiles: values and discounts need one row per date.");
    const std::size_t n = values[0].size();
    for (std::size_t d = 0; d < nd; ++d)
        if (values[d].size() != n || discounts[d].size() != n)
            throw std::invalid_argument("compute_profiles: every row must have the same number of paths (date index " +
                                        std::to_string(d) + ").");
    return compute_profiles_impl(
        dates, n, [&](std::size_t d) { return values[d]; },
        [&](std::size_t d, std::vector<double>&) { return discounts[d]; }, sampling, opts);
}

ExposureProfiles compute_profiles(const MtmCube& cube, const sim::ScenarioSet& sc, std::size_t set,
                                  const ProfileOptions& opts) {
    if (set >= cube.n_sets) throw std::invalid_argument("compute_profiles: netting set index out of range.");
    if (sc.n_paths != cube.n_paths)
        throw std::invalid_argument("compute_profiles: scenario set and cube have different path counts.");
    const std::size_t n = cube.n_paths;
    for (const std::size_t k : cube.grid_index)
        if (k >= sc.n_dates()) throw std::invalid_argument("compute_profiles: cube grid index outside the scenario set.");
    return compute_profiles_impl(
        cube.dates, n, [&](std::size_t d) { return cube.set_row(set, d); },
        [&](std::size_t d, std::vector<double>& scratch) {
            scratch.resize(n);
            const double* lr = sc.log_disc_row(cube.grid_index[d]);
            for (std::size_t p = 0; p < n; ++p) scratch[p] = std::exp(lr[p]);
            return std::span<const double>(scratch.data(), n);
        },
        SamplingInfo::from(sc), opts);
}

ExposureProfiles compute_profiles(const collateral::CollateralisedSet& cs, const MtmCube& cube,
                                  const sim::ScenarioSet& sc, const ProfileOptions& opts) {
    if (cs.n_paths != cube.n_paths || sc.n_paths != cube.n_paths)
        throw std::invalid_argument("compute_profiles: collateralised set, cube and scenario set have different path counts.");
    if (cs.net_values.size() != cs.dates.size() * cs.n_paths)
        throw std::invalid_argument("compute_profiles: collateralised set is inconsistent (net_values size).");
    std::vector<std::size_t> grid_idx(cs.dates.size());
    for (std::size_t d = 0; d < cs.dates.size(); ++d) {
        grid_idx[d] = cube.grid_index[collateral::cube_date_index(cube, cs.dates[d])];
        if (grid_idx[d] >= sc.n_dates())
            throw std::invalid_argument("compute_profiles: cube grid index outside the scenario set.");
    }
    const std::size_t n = cs.n_paths;
    return compute_profiles_impl(
        cs.dates, n, [&](std::size_t d) { return cs.net_row(d); },
        [&](std::size_t d, std::vector<double>& scratch) {
            scratch.resize(n);
            const double* lr = sc.log_disc_row(grid_idx[d]);
            for (std::size_t p = 0; p < n; ++p) scratch[p] = std::exp(lr[p]);
            return std::span<const double>(scratch.data(), n);
        },
        SamplingInfo::from(sc), opts);
}

// ---- regulatory metrics --------------------------------------------------------------------------

std::vector<double> effective_ee(std::span<const double> ee) {
    std::vector<double> out(ee.size());
    double run = 0.0;
    for (std::size_t k = 0; k < ee.size(); ++k) {
        run = k == 0 ? ee[0] : std::max(run, ee[k]);
        out[k] = run;
    }
    return out;
}

double time_weighted_average(std::span<const double> dates, std::span<const double> values, double horizon) {
    if (!(horizon > 0.0) || !std::isfinite(horizon))
        throw std::invalid_argument("time_weighted_average: horizon must be finite and > 0.");
    if (dates.size() != values.size() || dates.empty())
        throw std::invalid_argument("time_weighted_average: dates and values must have the same non-zero size.");
    if (std::abs(dates.front()) > sim::kTimeTol)
        throw std::invalid_argument("time_weighted_average: the first exposure date must be 0.");
    for (std::size_t k = 1; k < dates.size(); ++k)
        if (!(dates[k] > dates[k - 1]))
            throw std::invalid_argument("time_weighted_average: dates must be strictly increasing.");
    if (dates.back() < horizon - sim::kTimeTol)
        throw std::invalid_argument("time_weighted_average: exposure dates end before the horizon.");
    math::CompensatedSum s;
    for (std::size_t k = 1; k < dates.size(); ++k) {
        if (dates[k - 1] >= horizon - sim::kTimeTol) break;
        s.add(values[k] * (std::min(dates[k], horizon) - dates[k - 1]));
    }
    return s.value() / horizon;
}

RegulatoryMetrics regulatory_metrics(const ExposureProfiles& prof, double maturity, const RegulatoryOptions& opts) {
    if (!(maturity >= 0.0) || !std::isfinite(maturity))
        throw std::invalid_argument("regulatory_metrics: maturity must be finite and >= 0.");
    if (!(opts.alpha > 0.0) || !std::isfinite(opts.alpha))
        throw std::invalid_argument("regulatory_metrics: alpha must be finite and > 0.");
    if (!(opts.horizon_cap > 0.0) || !std::isfinite(opts.horizon_cap))
        throw std::invalid_argument("regulatory_metrics: horizon_cap must be finite and > 0.");
    if (prof.dates.empty()) throw std::invalid_argument("regulatory_metrics: empty profiles.");
    RegulatoryMetrics r;
    r.maturity = maturity;
    r.horizon = std::min(opts.horizon_cap, maturity);
    r.alpha = opts.alpha;
    r.eff_ee = effective_ee(prof.ee);
    r.quantiles = prof.quantiles;
    if (r.horizon > 0.0) {
        r.epe = time_weighted_average(prof.dates, prof.ee, r.horizon);
        r.eepe = time_weighted_average(prof.dates, r.eff_ee, r.horizon);
    }
    r.ead = r.alpha * r.eepe;
    for (std::size_t j = 0; j < prof.pfe.size(); ++j) {
        std::size_t best = 0;
        for (std::size_t d = 1; d < prof.pfe[j].size(); ++d)
            if (prof.pfe[j][d] > prof.pfe[j][best]) best = d;
        r.peak_pfe.push_back(prof.pfe[j][best]);
        r.peak_pfe_date.push_back(prof.dates[best]);
    }
    return r;
}

} // namespace ccr::exposure
