#pragma once
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/trade/fixing_history.hpp"

#include <algorithm>
#include <cstddef>
#include <memory>
#include <span>
#include <vector>

namespace ccr::trade {

// P(t, T) is read at grid time t for maturity T (see Trade::zcb_requests).
struct ZcbRequest {
    double t;
    double T;
};

// Read-only data shared by every Trade::value / Trade::advance call of one pricing run: the
// model, the scenarios, the fixing history and the ZCB coefficient cache. The context never
// changes after construction and holds no per-trade state (that lives in the state spans handed
// to the trades), so any number of pricing runs may share a model and a scenario set and a
// trade object may be priced by several runs at once.
//
// ZCB coefficient cache: the deterministic part of P(t_k, T | x, y) = exp(log_A - Ba x - Bb y) is
// computed once per (grid date t_k, cash-flow time T >= t_k) (G2pp::zcb_coeffs costs ~370 ns, a
// path evaluation ~10 ns). Cash-flow times are deduplicated portfolio-wide with tolerance
// sim::kTimeTol. A time within kTimeTol *before* t_k is treated as t_k (the coefficients are for
// tau = 0, i.e. P = 1). Which pairs are stored depends on the date:
//  * exposure dates (where Trade::value runs) hold the full row, every distinct cash-flow time
//    T >= t_k;
//  * every other grid date (floating resets, option expiries, caller extras) holds only the pairs
//    the trades declared through Trade::zcb_requests, so memory grows with the number of
//    exposure dates times distinct cash-flow times plus the number of declared pairs, not with
//    grid points times cash-flow times (the grid has a point for every reset of every trade).
// Asking for a pair that is not stored throws std::logic_error.
//
// Path window: the pricer prices blocks of kChunk paths independently (one OpenMP task per block).
// A trade never sees the difference: window(b, e) is a context whose "all paths" are the paths
// [b, e) of the scenario set, so n_paths() == e - b and x(k) / y(k) point at path b of date k.
// Everything a trade reads through the context (n_paths, x, y, time, coefficients, fixings) is
// window-relative; scenarios() is the full set and path_offset() the first path of the window.
class PricingContext {
public:
    // Paths per work block. The pricer parallelises over blocks of this many paths, so the work
    // split (and hence the result) never depends on the thread count.
    static constexpr std::size_t kChunk = 128;

    // Every grid date holds the full coefficient row (dense table: grid points x cash-flow times;
    // fine for small grids and tests). cashflow_times: every time T for which some trade will ask
    // for P(t, T); any order, duplicates allowed. n_threads <= 0 means the OpenMP default. model
    // and scenarios must outlive the context.
    PricingContext(const model::G2pp& model, const sim::ScenarioSet& scenarios, const FixingHistory& fixings,
                   std::vector<double> cashflow_times, int n_threads = 0);

    // Full rows only at the dates with is_exposure[k] != 0 (size n_dates; empty means every date),
    // plus the declared requests at the other dates. A request whose t matches no grid point
    // (within sim::kTimeTol) or whose T is below that grid time is ignored; one whose T is not in
    // cashflow_times throws std::logic_error.
    PricingContext(const model::G2pp& model, const sim::ScenarioSet& scenarios, const FixingHistory& fixings,
                   std::vector<double> cashflow_times, std::span<const char> is_exposure,
                   const std::vector<ZcbRequest>& requests, int n_threads = 0);

    // Context over paths [begin, end) of the scenario set (cheap: shares the coefficient cache).
    // Throws std::invalid_argument unless begin < end <= the parent's n_paths.
    [[nodiscard]] PricingContext window(std::size_t begin, std::size_t end) const;

    [[nodiscard]] const model::G2pp& model() const noexcept { return *s_->model; }
    [[nodiscard]] const sim::ScenarioSet& scenarios() const noexcept { return *s_->sc; }
    [[nodiscard]] const FixingHistory& fixings() const noexcept { return *s_->fixings; }
    [[nodiscard]] int n_threads() const noexcept { return s_->n_threads; }

    [[nodiscard]] std::size_t n_paths() const noexcept { return n_paths_; }
    [[nodiscard]] std::size_t path_offset() const noexcept { return path0_; }
    [[nodiscard]] std::size_t n_dates() const noexcept { return s_->sc->n_dates(); }
    [[nodiscard]] double time(std::size_t k) const { return s_->sc->grid[k]; }
    // Model states of date k across the window's paths (n_paths contiguous values).
    [[nodiscard]] const double* x(std::size_t k) const { return s_->sc->x_row(k) + path0_; }
    [[nodiscard]] const double* y(std::size_t k) const { return s_->sc->y_row(k) + path0_; }
    [[nodiscard]] const double* log_disc(std::size_t k) const { return s_->sc->log_disc_row(k) + path0_; }

    // Index of cash-flow time T in the deduplicated table; throws std::logic_error if T was not
    // registered (a trade's zcb_times() does not cover what its value() asks for).
    [[nodiscard]] std::size_t time_id(double T) const;
    [[nodiscard]] double cashflow_time(std::size_t id) const { return s_->times[id]; }
    [[nodiscard]] std::size_t n_cashflow_times() const noexcept { return s_->times.size(); }

    // Coefficients of P(t_k, T_id | x, y). Throws std::logic_error if the pair is not stored:
    // cashflow_time(id) < time(k) - kTimeTol, or k is not an exposure date and the pair was not
    // declared (Trade::zcb_requests). O(1) at exposure dates, O(log) elsewhere.
    [[nodiscard]] const model::ZcbCoeffs& zcb(std::size_t k, std::size_t id) const {
        const Shared& s = *s_;
        const std::size_t off = s.row_off[k];
        if (off != kNoRow && id >= s.row_lo[k] && id < s.times.size()) return s.table[off + (id - s.row_lo[k])];
        return zcb_slow(k, id);
    }

    // Bytes held by the coefficient cache (rows, declared pairs and the time list).
    [[nodiscard]] std::size_t coefficient_bytes() const noexcept;

    // Run f(begin, end) over [0, n_paths) split into blocks of kChunk paths, in parallel over
    // blocks when there is more than one. f must write only to its own path range and must not
    // throw. (Inside the pricer every window is a single block, so this runs serially there.)
    template <class F>
    void parallel_chunks(F&& f) const {
        const std::size_t n = n_paths_;
        if (n <= kChunk) {
            f(std::size_t{0}, n);
            return;
        }
        const long n_chunks = static_cast<long>((n + kChunk - 1) / kChunk);
#pragma omp parallel for schedule(static) num_threads(s_->n_threads)
        for (long c = 0; c < n_chunks; ++c) {
            const std::size_t b = static_cast<std::size_t>(c) * kChunk;
            f(b, std::min(n, b + kChunk));
        }
    }

private:
    struct Shared {
        const model::G2pp* model;
        const sim::ScenarioSet* sc;
        const FixingHistory* fixings;
        int n_threads;
        std::vector<double> times;           // sorted, unique cash-flow times
        // Full rows (exposure dates): row k covers time ids [row_lo[k], times.size()), starting at
        // table[row_off[k]]; row_off[k] == kNoRow for the other dates.
        std::vector<std::size_t> row_off, row_lo;
        std::vector<model::ZcbCoeffs> table;
        // Declared pairs at the other dates: sorted unique keys k * times.size() + id and their
        // coefficients.
        std::vector<std::size_t> sparse_keys;
        std::vector<model::ZcbCoeffs> sparse;
    };
    static constexpr std::size_t kNoRow = static_cast<std::size_t>(-1);
    const model::ZcbCoeffs& zcb_slow(std::size_t k, std::size_t id) const;
    PricingContext() = default;
    std::shared_ptr<const Shared> s_;
    std::size_t path0_{0};
    std::size_t n_paths_{0};
};

} // namespace ccr::trade
