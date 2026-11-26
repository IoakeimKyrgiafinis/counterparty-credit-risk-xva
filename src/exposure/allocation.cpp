#include "ccr/exposure/allocation.hpp"

#include "ccr/math/compensated_sum.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace ccr::exposure {

namespace {

void require_trade_cube(const MtmCube& cube) {
    if (cube.n_trades == 0 || cube.trade_data.empty())
        throw std::invalid_argument("allocation: the cube has no per-trade data (use CubeOptions::per_trade).");
}

// E[max(V + sign * W, 0)] over paths for one date, W optional (nullptr: plain EE).
double mean_pos(const double* v, const double* w, double sign, std::size_t n) {
    math::CompensatedSum s;
    for (std::size_t p = 0; p < n; ++p) {
        const double x = w ? v[p] + sign * w[p] : v[p];
        s.add(x > 0.0 ? x : 0.0);
    }
    return s.value() / static_cast<double>(n);
}

} // namespace

EulerAllocation euler_allocation(const Portfolio& pf, const MtmCube& cube, const sim::ScenarioSet& sc,
                                 std::size_t set, int n_threads) {
    if (n_threads < 0) throw std::invalid_argument("euler_allocation: n_threads must be >= 0.");
    require_trade_cube(cube);
    if (set >= cube.n_sets || set >= pf.netting_sets().size())
        throw std::invalid_argument("euler_allocation: netting set index out of range.");
    if (cube.n_trades != pf.trades().size())
        throw std::invalid_argument("euler_allocation: the cube's trade count differs from the portfolio's.");
    if (sc.n_paths != cube.n_paths)
        throw std::invalid_argument("euler_allocation: scenario set and cube have different path counts.");
    for (const std::size_t k : cube.grid_index)
        if (k >= sc.n_dates()) throw std::invalid_argument("euler_allocation: cube grid index outside the scenario set.");

    EulerAllocation out;
    out.set = set;
    out.dates = cube.dates;
    for (std::size_t i = 0; i < pf.trades().size(); ++i) {
        if (pf.netting_set_of(i) != set) continue;
        out.trade_index.push_back(i);
        out.trade_id.push_back(pf.trades()[i]->trade_id());
    }
    const std::size_t nt = out.trade_index.size(), nd = cube.n_dates, n = cube.n_paths;
    out.ee.assign(nt, std::vector<double>(nd, 0.0));
    out.dee = out.ee;
    out.ee_total.assign(nd, 0.0);
    out.dee_total.assign(nd, 0.0);

    // Each date is one thread's work, summed in path order: bit-identical for any thread count.
#ifdef _OPENMP
    const int nthr = n_threads > 0 ? n_threads : omp_get_max_threads();
#pragma omp parallel num_threads(nthr)
#else
    (void)n_threads;
#endif
    {
        std::vector<double> v(n), df(n);
        std::vector<math::CompensatedSum> s_ee(nt), s_dee(nt);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (std::ptrdiff_t di = 0; di < static_cast<std::ptrdiff_t>(nd); ++di) {
            const auto d = static_cast<std::size_t>(di);
            const double* lr = sc.log_disc_row(cube.grid_index[d]);
            // Net value: portfolio-order sum from 0, as in compute_mtm_cube.
            for (std::size_t p = 0; p < n; ++p) {
                v[p] = 0.0;
                df[p] = std::exp(lr[p]);
            }
            for (std::size_t j = 0; j < nt; ++j) {
                const auto row = cube.trade_row(out.trade_index[j], d);
                for (std::size_t p = 0; p < n; ++p) v[p] += row[p];
            }
            for (auto& s : s_ee) s = math::CompensatedSum{};
            for (auto& s : s_dee) s = math::CompensatedSum{};
            math::CompensatedSum t_ee, t_dee;
            for (std::size_t p = 0; p < n; ++p) {
                const bool in = v[p] > 0.0;
                t_ee.add(in ? v[p] : 0.0);
                t_dee.add(in ? df[p] * v[p] : 0.0);
            }
            for (std::size_t j = 0; j < nt; ++j) {
                const auto row = cube.trade_row(out.trade_index[j], d);
                for (std::size_t p = 0; p < n; ++p) {
                    const bool in = v[p] > 0.0;
                    s_ee[j].add(in ? row[p] : 0.0);
                    s_dee[j].add(in ? df[p] * row[p] : 0.0);
                }
            }
            const double inv_n = 1.0 / static_cast<double>(n);
            out.ee_total[d] = t_ee.value() * inv_n;
            out.dee_total[d] = t_dee.value() * inv_n;
            for (std::size_t j = 0; j < nt; ++j) {
                out.ee[j][d] = s_ee[j].value() * inv_n;
                out.dee[j][d] = s_dee[j].value() * inv_n;
            }
        }
    }
    return out;
}

std::vector<double> ee_without_trade(const Portfolio& pf, const MtmCube& cube, std::size_t trade_index) {
    require_trade_cube(cube);
    if (trade_index >= pf.trades().size() || trade_index >= cube.n_trades)
        throw std::invalid_argument("ee_without_trade: trade index out of range.");
    const std::size_t set = pf.netting_set_of(trade_index);
    if (set >= cube.n_sets) throw std::invalid_argument("ee_without_trade: netting set outside the cube.");
    std::vector<double> out(cube.n_dates);
    for (std::size_t d = 0; d < cube.n_dates; ++d)
        out[d] = mean_pos(cube.set_row(set, d).data(), cube.trade_row(trade_index, d).data(), -1.0, cube.n_paths);
    return out;
}

std::vector<double> incremental_ee_of_trade(const Portfolio& pf, const MtmCube& cube, std::size_t trade_index) {
    auto out = ee_without_trade(pf, cube, trade_index);
    const std::size_t set = pf.netting_set_of(trade_index);
    for (std::size_t d = 0; d < cube.n_dates; ++d)
        out[d] = mean_pos(cube.set_row(set, d).data(), nullptr, 0.0, cube.n_paths) - out[d];
    return out;
}

std::vector<double> ee_with_new_trade(const MtmCube& cube, std::size_t set, std::span<const double> new_values) {
    if (set >= cube.n_sets) throw std::invalid_argument("ee_with_new_trade: netting set index out of range.");
    if (new_values.size() != cube.n_dates * cube.n_paths)
        throw std::invalid_argument("ee_with_new_trade: new_values must hold n_dates * n_paths values.");
    std::vector<double> out(cube.n_dates);
    for (std::size_t d = 0; d < cube.n_dates; ++d)
        out[d] = mean_pos(cube.set_row(set, d).data(), new_values.data() + d * cube.n_paths, 1.0, cube.n_paths);
    return out;
}

std::vector<double> incremental_ee_new_trade(const MtmCube& cube, std::size_t set, std::span<const double> new_values) {
    auto out = ee_with_new_trade(cube, set, new_values);
    for (std::size_t d = 0; d < cube.n_dates; ++d)
        out[d] -= mean_pos(cube.set_row(set, d).data(), nullptr, 0.0, cube.n_paths);
    return out;
}

} // namespace ccr::exposure
