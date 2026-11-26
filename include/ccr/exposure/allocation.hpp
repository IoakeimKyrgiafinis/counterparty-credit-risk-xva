#pragma once
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/sim/g2pp_simulator.hpp"

#include <cstddef>
#include <span>
#include <string>
#include <vector>

namespace ccr::exposure {

// Euler (marginal) allocation of the netting-set EE and dEE to its trades:
//   EE_i(t)  = E[V_i(t) 1{V(t) > 0}],     dEE_i(t) = E[D(0,t) V_i(t) 1{V(t) > 0}],
// V = sum_i V_i the netting-set value. Because V 1{V>0} = max(V,0), sum_i EE_i(t) = EE(t) exactly
// (to rounding): the per-path terms are the same numbers summed in the same order, and every sum is
// Neumaier-compensated, so the identity holds to far better than 1e-12 relative. The allocation is
// the derivative of EE with respect to the trade's weight: EE(V + h V_i) = EE(V) + h EE_i + O(h^2).
struct EulerAllocation {
    std::size_t set{};                  // netting set index
    std::vector<double> dates;          // cube dates
    std::vector<std::size_t> trade_index; // portfolio indices of the set's trades (portfolio order)
    std::vector<std::string> trade_id;
    std::vector<std::vector<double>> ee;  // [trade][date]
    std::vector<std::vector<double>> dee; // [trade][date]
    std::vector<double> ee_total;         // E[max(V,0)] of the set, same summation as the allocations
    std::vector<double> dee_total;
};

// Requires the per-trade cube (CubeOptions::per_trade); throws std::invalid_argument otherwise, or
// for an index out of range or a scenario set whose path count differs from the cube's. The netting
// set value V is rebuilt as the portfolio-order sum of the trade rows (exactly the cube's set row).
// OpenMP over dates (n_threads 0 -> default); each date is one thread's work, so the result never
// depends on the thread count.
[[nodiscard]] EulerAllocation euler_allocation(const Portfolio& pf, const MtmCube& cube, const sim::ScenarioSet& sc,
                                               std::size_t set, int n_threads = 0);

// ---- incremental EE utilities (no re-simulation: pure cube-row arithmetic) ---------------------

// EE profile of netting set `set` without its trade `trade_index`: E[max(V - V_i, 0)] per cube date.
// Needs the per-trade cube; the trade must belong to the set.
[[nodiscard]] std::vector<double> ee_without_trade(const Portfolio& pf, const MtmCube& cube, std::size_t trade_index);

// Incremental EE of an existing trade: EE(V) - EE(V - V_i), per cube date.
[[nodiscard]] std::vector<double> incremental_ee_of_trade(const Portfolio& pf, const MtmCube& cube,
                                                          std::size_t trade_index);

// EE profile of the set with a new trade added: E[max(V + V_new, 0)] per cube date. new_values is
// date-major like the cube, n_dates * n_paths values (element (d, p) at d * n_paths + p), the new
// trade's value in time-t money on the same scenarios.
[[nodiscard]] std::vector<double> ee_with_new_trade(const MtmCube& cube, std::size_t set,
                                                    std::span<const double> new_values);

// Incremental EE of a new trade: E[max(V + V_new, 0)] - E[max(V, 0)] per cube date.
[[nodiscard]] std::vector<double> incremental_ee_new_trade(const MtmCube& cube, std::size_t set,
                                                           std::span<const double> new_values);

} // namespace ccr::exposure
