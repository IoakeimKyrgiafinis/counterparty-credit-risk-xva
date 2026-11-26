#include "ccr/collateral/collateral.hpp"

#include "ccr/sim/grid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace ccr::collateral {

namespace {

std::string time_str(double t) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.12g", t);
    return buf;
}

void check_reporting_dates(std::span<const double> e, const char* who) {
    if (e.empty()) throw std::invalid_argument(std::string(who) + ": no reporting dates.");
    for (std::size_t k = 0; k < e.size(); ++k) {
        if (!std::isfinite(e[k]) || e[k] < 0.0)
            throw std::invalid_argument(std::string(who) + ": reporting dates must be finite and >= 0.");
        if (k > 0 && !(e[k] > e[k - 1]))
            throw std::invalid_argument(std::string(who) + ": reporting dates must be strictly increasing.");
    }
}

// Sorted, with points within kTimeTol of the last kept point dropped.
std::vector<double> sort_merge(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    std::vector<double> out;
    for (const double t : v)
        if (out.empty() || t - out.back() > sim::kTimeTol) out.push_back(t);
    return out;
}

} // namespace

double effective_lag(const Csa& csa, CollateralModel model) {
    if (model == CollateralModel::Instantaneous) return 0.0;
    return csa.mpor_years + std::max(csa.margin_frequency_years - kBusinessDay, 0.0);
}

double credit_support_target(const Csa& csa, double v) {
    const double up = std::max(v - csa.threshold_cpty, 0.0);
    const double down = csa.two_way ? std::max(-v - csa.threshold_own, 0.0) : 0.0;
    return up - down;
}

double updated_balance(const Csa& csa, double c_prev, double v) {
    const double target = credit_support_target(csa, v);
    const double delta = target - c_prev;
    if (delta == 0.0 || std::abs(delta) < csa.mta) return c_prev;
    if (csa.rounding == 0.0) return target; // exact: no c_prev + (target - c_prev) round-off
    const double units = std::floor(std::abs(delta) / csa.rounding + 0.5); // nearest, ties away from zero
    if (units == 0.0) return c_prev;
    return c_prev + std::copysign(units * csa.rounding, delta);
}

std::vector<double> margin_dates(const Csa& csa, std::span<const double> reporting_dates, CollateralModel model) {
    validate_csa(csa);
    check_reporting_dates(reporting_dates, "margin_dates");
    const double lag = effective_lag(csa, model);
    std::vector<double> all(reporting_dates.begin(), reporting_dates.end());
    for (const double t : reporting_dates) all.push_back(std::max(t - lag, 0.0));
    return sort_merge(std::move(all));
}

std::vector<double> collateral_report_dates(const exposure::Portfolio& pf, std::span<const double> base_dates,
                                            CollateralModel model) {
    check_reporting_dates(base_dates, "collateral_report_dates");
    const double last = base_dates.back();
    std::vector<double> all(base_dates.begin(), base_dates.end());
    std::vector<double> times;
    for (std::size_t s = 0; s < pf.netting_sets().size(); ++s) {
        const auto& csa = pf.netting_sets()[s].csa;
        if (!csa) continue;
        validate_csa(*csa);
        const double lag = effective_lag(*csa, model);
        times.clear();
        for (std::size_t i = 0; i < pf.trades().size(); ++i)
            if (pf.netting_set_of(i) == s) pf.trades()[i]->zcb_times(times);
        for (const double t : times)
            for (const double x : {t - kSpikeBracketEps, t, t + lag - kSpikeBracketEps, t + lag})
                if (x > 0.0 && x <= last + sim::kTimeTol) all.push_back(std::min(x, last));
    }
    return sort_merge(std::move(all));
}

std::vector<double> collateral_cube_dates(const exposure::Portfolio& pf, std::span<const double> reporting_dates,
                                          CollateralModel model) {
    check_reporting_dates(reporting_dates, "collateral_cube_dates");
    std::vector<double> all(reporting_dates.begin(), reporting_dates.end());
    for (const auto& ns : pf.netting_sets()) {
        if (!ns.csa) continue;
        const auto m = margin_dates(*ns.csa, reporting_dates, model);
        all.insert(all.end(), m.begin(), m.end());
    }
    return sort_merge(std::move(all));
}

std::size_t cube_date_index(const exposure::MtmCube& cube, double t) {
    const auto it = std::lower_bound(cube.dates.begin(), cube.dates.end(), t - sim::kTimeTol);
    if (it == cube.dates.end() || *it > t + sim::kTimeTol)
        throw std::invalid_argument("apply_csa: time " + time_str(t) +
                                    " is not a cube date (build the grid with collateral_cube_dates).");
    return static_cast<std::size_t>(it - cube.dates.begin());
}

CollateralisedSet apply_csa(const exposure::MtmCube& cube, std::size_t set, const Csa& csa,
                            std::span<const double> reporting_dates, const CollateralOptions& opts) {
    validate_csa(csa);
    if (set >= cube.n_sets) throw std::invalid_argument("apply_csa: netting set index out of range.");
    if (opts.n_threads < 0) throw std::invalid_argument("apply_csa: n_threads must be >= 0.");
    check_reporting_dates(reporting_dates, "apply_csa");

    const double lag = effective_lag(csa, opts.model);
    const std::vector<double> m = margin_dates(csa, reporting_dates, opts.model);
    const std::size_t nm = m.size(), ne = reporting_dates.size(), n = cube.n_paths;

    std::vector<std::size_t> m_cube(nm), e_cube(ne);
    for (std::size_t j = 0; j < nm; ++j) m_cube[j] = cube_date_index(cube, m[j]);
    for (std::size_t k = 0; k < ne; ++k) e_cube[k] = cube_date_index(cube, reporting_dates[k]);

    // Margin date whose balance protects reporting date k: the last m <= t - L (+ tolerance); the first
    // margin date (time 0) when t - L < 0.
    std::vector<std::vector<std::size_t>> wanted(nm);
    for (std::size_t k = 0; k < ne; ++k) {
        const double s = reporting_dates[k] - lag;
        std::size_t j = 0;
        if (s >= 0.0) {
            const auto it = std::upper_bound(m.begin(), m.end(), s + sim::kTimeTol);
            j = it == m.begin() ? 0 : static_cast<std::size_t>(it - m.begin()) - 1;
        }
        wanted[j].push_back(k);
    }

    CollateralisedSet out;
    out.dates.assign(reporting_dates.begin(), reporting_dates.end());
    out.n_paths = n;
    out.lag = lag;
    out.collateral.assign(ne * n, 0.0);
    out.net_values.assign(ne * n, 0.0);

    constexpr std::size_t kBlock = 1024; // paths per task: contiguous reads of each date row
    const auto n_blocks = static_cast<std::ptrdiff_t>((n + kBlock - 1) / kBlock);
    double* const coll = out.collateral.data();
    double* const net = out.net_values.data();
    const double ia = csa.independent_amount;
#ifdef _OPENMP
    const int n_threads = opts.n_threads > 0 ? opts.n_threads : omp_get_max_threads();
#pragma omp parallel for schedule(static) num_threads(n_threads)
#endif
    for (std::ptrdiff_t b = 0; b < n_blocks; ++b) {
        const std::size_t p0 = static_cast<std::size_t>(b) * kBlock, p1 = std::min(n, p0 + kBlock);
        std::vector<double> c(p1 - p0, 0.0); // C_vm(0-) = 0 (D2)
        for (std::size_t j = 0; j < nm; ++j) {
            const double* v = cube.set_row(set, m_cube[j]).data();
            for (std::size_t p = p0; p < p1; ++p) c[p - p0] = updated_balance(csa, c[p - p0], v[p]);
            for (const std::size_t k : wanted[j])
                for (std::size_t p = p0; p < p1; ++p) coll[k * n + p] = c[p - p0];
        }
        for (std::size_t k = 0; k < ne; ++k) {
            const double* v = cube.set_row(set, e_cube[k]).data();
            for (std::size_t p = p0; p < p1; ++p) net[k * n + p] = v[p] - coll[k * n + p] - ia;
        }
    }
    return out;
}

CollateralisedSet apply_csa(const exposure::Portfolio& pf, const exposure::MtmCube& cube, std::size_t set,
                            std::span<const double> reporting_dates, const CollateralOptions& opts) {
    if (set >= pf.netting_sets().size()) throw std::invalid_argument("apply_csa: netting set index out of range.");
    if (pf.netting_sets()[set].csa) return apply_csa(cube, set, *pf.netting_sets()[set].csa, reporting_dates, opts);
    // No CSA: X = V exactly, no collateral.
    if (set >= cube.n_sets) throw std::invalid_argument("apply_csa: netting set index out of range.");
    check_reporting_dates(reporting_dates, "apply_csa");
    CollateralisedSet out;
    out.dates.assign(reporting_dates.begin(), reporting_dates.end());
    out.n_paths = cube.n_paths;
    out.lag = 0.0;
    out.collateral.assign(reporting_dates.size() * cube.n_paths, 0.0);
    out.net_values.reserve(reporting_dates.size() * cube.n_paths);
    for (const double t : reporting_dates) {
        const auto row = cube.set_row(set, cube_date_index(cube, t));
        out.net_values.insert(out.net_values.end(), row.begin(), row.end());
    }
    return out;
}

} // namespace ccr::collateral
