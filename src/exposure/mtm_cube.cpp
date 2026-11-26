#include "ccr/exposure/mtm_cube.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <exception>
#include <stdexcept>
#include <string>

namespace ccr::exposure {

void Portfolio::add_netting_set(NettingSet ns) {
    if (ns.id.empty()) throw std::invalid_argument("Portfolio: netting set id must not be empty.");
    for (const auto& s : sets_)
        if (s.id == ns.id) throw std::invalid_argument("Portfolio: duplicate netting set id '" + ns.id + "'.");
    if (ns.csa) collateral::validate_csa(*ns.csa);
    sets_.push_back(std::move(ns));
}

void Portfolio::add_trade(std::shared_ptr<const trade::Trade> t) {
    if (!t) throw std::invalid_argument("Portfolio: null trade.");
    for (const auto& o : trades_)
        if (o->trade_id() == t->trade_id()) throw std::invalid_argument("Portfolio: duplicate trade id '" + t->trade_id() + "'.");
    std::size_t s = 0;
    while (s < sets_.size() && sets_[s].id != t->netting_set_id()) ++s;
    if (s == sets_.size())
        throw std::invalid_argument("Portfolio: trade '" + t->trade_id() + "' refers to unknown netting set '" +
                                    t->netting_set_id() + "'.");
    trades_.push_back(std::move(t));
    set_of_trade_.push_back(s);
}

double Portfolio::last_date() const noexcept {
    double m = 0.0;
    for (const auto& t : trades_) m = std::max(m, t->last_date());
    return m;
}

sim::SimGrid portfolio_grid(const Portfolio& pf, std::span<const double> exposure_dates,
                            std::span<const double> extra_times) {
    std::vector<double> dates;
    if (exposure_dates.empty()) {
        if (!(pf.last_date() > 0.0)) throw std::invalid_argument("portfolio_grid: empty portfolio, give exposure dates.");
        dates = sim::default_exposure_dates(pf.last_date());
    } else {
        dates.assign(exposure_dates.begin(), exposure_dates.end());
    }
    double horizon = pf.last_date();
    for (double d : dates) horizon = std::max(horizon, d);
    for (double d : extra_times) horizon = std::max(horizon, d);
    std::vector<double> req;
    for (const auto& t : pf.trades()) t->required_times(horizon, req);
    return sim::build_grid(dates, req, extra_times);
}

MtmCube compute_mtm_cube(const Portfolio& pf, const model::G2pp& model, const sim::ScenarioSet& sc,
                         const sim::SimGrid& grid, const trade::FixingHistory& fixings, const CubeOptions& opts) {
    using Clock = std::chrono::steady_clock;
    if (sc.grid.size() != grid.times.size())
        throw std::invalid_argument("compute_mtm_cube: scenario grid and SimGrid have different sizes.");
    for (std::size_t k = 0; k < grid.times.size(); ++k)
        if (std::abs(sc.grid[k] - grid.times[k]) > sim::kTimeTol)
            throw std::invalid_argument("compute_mtm_cube: scenario grid differs from SimGrid at index " + std::to_string(k) + ".");
    if (grid.is_exposure.size() != grid.times.size())
        throw std::invalid_argument("compute_mtm_cube: SimGrid is inconsistent (is_exposure size).");

    const auto t_start = Clock::now();
    std::vector<double> cf_times;
    std::vector<trade::ZcbRequest> requests;
    for (const auto& t : pf.trades()) {
        t->zcb_times(cf_times);
        t->zcb_requests(requests);
    }
    const trade::PricingContext ctx(model, sc, fixings, std::move(cf_times), grid.is_exposure, requests, opts.n_threads);
    const auto t_ctx = Clock::now();

    const std::size_t n_paths = sc.n_paths, n_dates = grid.n_exposure(), n_sets = pf.netting_sets().size();
    const std::size_t n_trades = pf.trades().size();
    MtmCube cube;
    cube.n_sets = n_sets;
    cube.n_dates = n_dates;
    cube.n_paths = n_paths;
    cube.grid_index = grid.exposure_grid_index;
    cube.dates.reserve(n_dates);
    for (std::size_t d = 0; d < n_dates; ++d) cube.dates.push_back(grid.times[grid.exposure_grid_index[d]]);
    cube.data.assign(n_sets * n_dates * n_paths, 0.0);
    if (opts.per_trade) {
        cube.n_trades = n_trades;
        cube.trade_data.assign(n_trades * n_dates * n_paths, 0.0);
    }

    // Run-wide trade data (e.g. swaption interpolation tables over all paths), built once per trade
    // before the block loop; may throw, and may use OpenMP itself.
    std::vector<std::shared_ptr<const void>> prepared(n_trades);
    for (std::size_t i = 0; i < n_trades; ++i) prepared[i] = pf.trades()[i]->prepare(ctx, grid.is_exposure);
    const auto t_prep = Clock::now();

    // Blocks of paths are independent (state is per path), so the parallel loop is outermost: one
    // fork/join per run instead of one per (date, trade).
    constexpr std::size_t kBlock = trade::PricingContext::kChunk;
    const long n_blocks = static_cast<long>((n_paths + kBlock - 1) / kBlock);
    std::vector<std::exception_ptr> errors(static_cast<std::size_t>(n_blocks));
    const int n_threads = ctx.n_threads();
#pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads)
    for (long blk = 0; blk < n_blocks; ++blk) {
        try {
            const std::size_t b = static_cast<std::size_t>(blk) * kBlock, e = std::min(n_paths, b + kBlock);
            const std::size_t n = e - b;
            const trade::PricingContext wc = ctx.window(b, e);
            std::vector<std::vector<double>> state(n_trades);
            for (std::size_t i = 0; i < n_trades; ++i) state[i].assign(pf.trades()[i]->state_size(n), 0.0);
            std::vector<double> tmp(opts.per_trade ? 0 : n);
            std::size_t d = 0; // cube date index of the next exposure point
            for (std::size_t k = 0; k < grid.times.size(); ++k) {
                const double t = grid.times[k];
                const bool exposure = grid.is_exposure[k] != 0;
                for (std::size_t i = 0; i < n_trades; ++i) {
                    const trade::Trade& tr = *pf.trades()[i];
                    if (t >= tr.last_date() - sim::kTimeTol) continue; // worth 0 (cube is zero-initialised)
                    if (!exposure) {
                        tr.advance(wc, state[i], k, prepared[i].get());
                        continue;
                    }
                    double* row = opts.per_trade ? cube.trade_data.data() + (i * n_dates + d) * n_paths + b : tmp.data();
                    tr.value(wc, state[i], k, prepared[i].get(), std::span<double>(row, n));
                    double* net = cube.data.data() + (pf.netting_set_of(i) * n_dates + d) * n_paths + b;
                    for (std::size_t p = 0; p < n; ++p) net[p] += row[p];
                }
                if (exposure) ++d;
            }
        } catch (...) {
            errors[static_cast<std::size_t>(blk)] = std::current_exception();
        }
    }
    for (const auto& err : errors)
        if (err) std::rethrow_exception(err);
    const auto t_end = Clock::now();
    cube.seconds_coeffs = std::chrono::duration<double>(t_ctx - t_start).count();
    cube.seconds_prepare = std::chrono::duration<double>(t_prep - t_ctx).count();
    cube.seconds_pricing = std::chrono::duration<double>(t_end - t_prep).count();
    return cube;
}

} // namespace ccr::exposure
