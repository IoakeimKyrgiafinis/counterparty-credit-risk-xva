#include "ccr/trade/pricing_context.hpp"

#include "ccr/sim/grid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace ccr::trade {

namespace {

constexpr std::size_t kNotFound = static_cast<std::size_t>(-1);

// Index of the element of the sorted vector v within kTimeTol of T (the nearer one), or kNotFound.
std::size_t find_within_tol(const std::vector<double>& v, double T) {
    const auto it = std::lower_bound(v.begin(), v.end(), T);
    const bool up = it != v.end() && *it - T <= sim::kTimeTol;
    const bool down = it != v.begin() && T - *(it - 1) <= sim::kTimeTol;
    if (up && (!down || *it - T <= T - *(it - 1))) return static_cast<std::size_t>(it - v.begin());
    if (down) return static_cast<std::size_t>(it - v.begin()) - 1;
    return kNotFound;
}

} // namespace

PricingContext::PricingContext(const model::G2pp& model, const sim::ScenarioSet& scenarios,
                               const FixingHistory& fixings, std::vector<double> cashflow_times, int n_threads)
    : PricingContext(model, scenarios, fixings, std::move(cashflow_times), std::span<const char>{},
                     std::vector<ZcbRequest>{}, n_threads) {}

PricingContext::PricingContext(const model::G2pp& model, const sim::ScenarioSet& scenarios,
                               const FixingHistory& fixings, std::vector<double> cashflow_times,
                               std::span<const char> is_exposure, const std::vector<ZcbRequest>& requests,
                               int n_threads) {
    auto sh = std::make_shared<Shared>();
    sh->model = &model;
    sh->sc = &scenarios;
    sh->fixings = &fixings;
#ifdef _OPENMP
    sh->n_threads = n_threads > 0 ? n_threads : omp_get_max_threads();
#else
    sh->n_threads = 1;
    (void)n_threads;
#endif
    std::sort(cashflow_times.begin(), cashflow_times.end());
    for (double t : cashflow_times) {
        if (!std::isfinite(t)) throw std::invalid_argument("PricingContext: cash-flow time must be finite.");
        if (sh->times.empty() || t - sh->times.back() > sim::kTimeTol) sh->times.push_back(t);
    }

    const std::size_t nd = scenarios.n_dates(), nt = sh->times.size();
    if (!is_exposure.empty() && is_exposure.size() != nd)
        throw std::invalid_argument("PricingContext: is_exposure must be empty or have one flag per grid point.");
    const int threads = sh->n_threads;
    Shared& w = *sh;

    // Full rows at the exposure dates: time ids [lo, nt) with times[lo] >= t - kTimeTol.
    w.row_off.assign(nd, kNoRow);
    w.row_lo.assign(nd, 0);
    std::size_t total = 0;
    for (std::size_t k = 0; k < nd; ++k) {
        if (!is_exposure.empty() && is_exposure[k] == 0) continue;
        const double t = scenarios.grid[k];
        const auto first = std::partition_point(w.times.begin(), w.times.end(),
                                                [t](double T) { return T < t - sim::kTimeTol; });
        w.row_lo[k] = static_cast<std::size_t>(first - w.times.begin());
        w.row_off[k] = total;
        total += nt - w.row_lo[k];
    }
    w.table.resize(total);
    const long nd_l = static_cast<long>(nd);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (long kk = 0; kk < nd_l; ++kk) {
        const std::size_t k = static_cast<std::size_t>(kk);
        if (w.row_off[k] == kNoRow) continue;
        const double t = scenarios.grid[k];
        model::ZcbCoeffs* row = w.table.data() + w.row_off[k];
        for (std::size_t i = w.row_lo[k]; i < nt; ++i) row[i - w.row_lo[k]] = model.zcb_coeffs(t, std::max(w.times[i], t));
    }

    // Declared pairs at the other dates.
    for (const ZcbRequest& r : requests) {
        if (!std::isfinite(r.t)) continue;
        const std::size_t k = find_within_tol(scenarios.grid, r.t);
        if (k == kNotFound || w.row_off[k] != kNoRow) continue;
        const std::size_t id = find_within_tol(w.times, r.T);
        if (id == kNotFound)
            throw std::logic_error("PricingContext: requested cash-flow time " + std::to_string(r.T) +
                                   " y was not registered (Trade::zcb_times does not cover it).");
        if (w.times[id] < scenarios.grid[k] - sim::kTimeTol) continue;
        w.sparse_keys.push_back(k * nt + id);
    }
    std::sort(w.sparse_keys.begin(), w.sparse_keys.end());
    w.sparse_keys.erase(std::unique(w.sparse_keys.begin(), w.sparse_keys.end()), w.sparse_keys.end());
    w.sparse.resize(w.sparse_keys.size());
    const long ns = static_cast<long>(w.sparse_keys.size());
#pragma omp parallel for schedule(static) num_threads(threads)
    for (long j = 0; j < ns; ++j) {
        const std::size_t key = w.sparse_keys[static_cast<std::size_t>(j)];
        const double t = scenarios.grid[key / nt];
        w.sparse[static_cast<std::size_t>(j)] = model.zcb_coeffs(t, std::max(w.times[key % nt], t));
    }
    s_ = std::move(sh);
    path0_ = 0;
    n_paths_ = scenarios.n_paths;
}

PricingContext PricingContext::window(std::size_t begin, std::size_t end) const {
    if (!(begin < end) || end > n_paths_ + path0_ || begin < path0_)
        throw std::invalid_argument("PricingContext::window: need path0 <= begin < end <= path0 + n_paths.");
    PricingContext w;
    w.s_ = s_;
    w.path0_ = begin;
    w.n_paths_ = end - begin;
    return w;
}

const model::ZcbCoeffs& PricingContext::zcb_slow(std::size_t k, std::size_t id) const {
    const Shared& s = *s_;
    const std::size_t nt = s.times.size();
    if (k < s.row_off.size() && id < nt && s.row_off[k] == kNoRow) {
        const auto it = std::lower_bound(s.sparse_keys.begin(), s.sparse_keys.end(), k * nt + id);
        if (it != s.sparse_keys.end() && *it == k * nt + id) return s.sparse[static_cast<std::size_t>(it - s.sparse_keys.begin())];
    }
    const std::string at = k < s.row_off.size() ? std::to_string(s.sc->grid[k]) : "<out of range>";
    const std::string mat = id < nt ? std::to_string(s.times[id]) : "<out of range>";
    throw std::logic_error("PricingContext: no ZCB coefficients for P(t = " + at + " y, T = " + mat + " y) at grid index " +
                           std::to_string(k) + ": T is before t, or t is not an exposure date and no trade declared the pair "
                           "(Trade::zcb_requests).");
}

std::size_t PricingContext::coefficient_bytes() const noexcept {
    const Shared& s = *s_;
    return s.table.size() * sizeof(model::ZcbCoeffs) + s.sparse.size() * sizeof(model::ZcbCoeffs) +
           (s.sparse_keys.size() + s.row_off.size() + s.row_lo.size()) * sizeof(std::size_t) +
           s.times.size() * sizeof(double);
}

std::size_t PricingContext::time_id(double T) const {
    const auto& times = s_->times;
    auto it = std::lower_bound(times.begin(), times.end(), T);
    if (it != times.end() && *it - T <= sim::kTimeTol) return static_cast<std::size_t>(it - times.begin());
    if (it != times.begin() && T - *(it - 1) <= sim::kTimeTol) return static_cast<std::size_t>(it - times.begin()) - 1;
    throw std::logic_error("PricingContext: cash-flow time " + std::to_string(T) +
                           " y was not registered (Trade::zcb_times does not cover it).");
}

} // namespace ccr::trade
