cmake_minimum_required(VERSION 3.20)
project(ccr VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(CCR_BUILD_TESTS "Build the GoogleTest suite" ON)
option(CCR_BUILD_PYTHON "Build the pybind11 module (needs pybind11 + Python dev)" ON)
option(CCR_NATIVE "Optimise for the host CPU (-march=native)" ON)

find_package(Eigen3 REQUIRED NO_MODULE)
find_package(OpenMP)

add_library(ccr STATIC
  src/math/normal.cpp
  src/math/sobol.cpp
  src/math/brownian_bridge.cpp
  src/curve/discount_curve.cpp
  src/market/market_data.cpp
  src/market/dates.cpp
  src/market/treasury_history.cpp
  src/market/eris_curve.cpp
  src/backtest/stats.cpp
  src/backtest/history.cpp
  src/backtest/pit.cpp
  src/model/g2pp.cpp
  src/model/bachelier.cpp
  src/calib/g2pp_calibrator.cpp
  src/calib/g2pp_historical.cpp
  src/sim/g2pp_simulator.cpp
  src/sim/grid.cpp
  src/trade/schedule.cpp
  src/trade/fixing_history.cpp
  src/trade/pricing_context.cpp
  src/trade/interest_rate_swap.cpp
  src/trade/european_swaption.cpp
  src/exposure/mtm_cube.cpp
  src/exposure/profiles.cpp
  src/exposure/allocation.cpp
  src/exposure/report.cpp
  src/collateral/collateral.cpp
  src/credit/hazard_curve.cpp
  src/credit/cds_csv.cpp
  src/xva/xva.cpp
)
target_include_directories(ccr PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(ccr PUBLIC Eigen3::Eigen)
if(OpenMP_CXX_FOUND)
  target_link_libraries(ccr PUBLIC OpenMP::OpenMP_CXX)
endif()

if(MSVC)
  target_compile_options(ccr PRIVATE /W4 /permissive-)
else()
  target_compile_options(ccr PRIVATE -Wall -Wextra -Wpedantic)
  if(CCR_NATIVE)
    target_compile_options(ccr PUBLIC -march=native)
  endif()
endif()

if(CCR_BUILD_TESTS)
  find_package(GTest REQUIRED)
  enable_testing()
  add_executable(ccr_tests
    tests/test_normal.cpp
    tests/test_sobol_bridge.cpp
    tests/test_math_quadrature.cpp
    tests/test_math_optimize.cpp
    tests/test_curve_discount.cpp
    tests/test_model_g2pp.cpp
    tests/test_model_bachelier.cpp
    tests/test_model_swaption.cpp
    tests/test_calib_g2pp.cpp
    tests/test_calib_historical.cpp
    tests/test_backtest_stats.cpp
    tests/test_backtest_history.cpp
    tests/test_backtest_pit.cpp
    tests/test_backtest_selfconsistency.cpp
    tests/test_sim_g2pp.cpp
    tests/test_market_dates.cpp
    tests/test_market_eris.cpp
    tests/test_market_swaption_vols.cpp
    tests/test_trade_schedule.cpp
    tests/test_sim_grid.cpp
    tests/test_exposure_cube.cpp
    tests/test_trade_swaption.cpp
    tests/test_exposure_profiles.cpp
    tests/test_exposure_allocation.cpp
    tests/test_collateral_rules.cpp
    tests/test_collateral_exposure.cpp
    tests/test_credit_hazard.cpp
    tests/test_xva_formulas.cpp
    tests/test_xva_exposure.cpp
  )
  target_link_libraries(ccr_tests PRIVATE ccr GTest::gtest_main)
  target_compile_definitions(ccr_tests PRIVATE CCR_MARKET_DIR="${CMAKE_CURRENT_SOURCE_DIR}/market"
                                               CCR_FIXTURE_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures")
  include(GoogleTest)
  gtest_discover_tests(ccr_tests DISCOVERY_TIMEOUT 60)
endif()

# Performance checks against the phase budgets (not part of the unit suite).
add_executable(ccr_bench bench/bench_phase1.cpp bench/bench_phase2.cpp)
target_link_libraries(ccr_bench PRIVATE ccr)
target_compile_definitions(ccr_bench PRIVATE CCR_MARKET_DIR="${CMAKE_CURRENT_SOURCE_DIR}/market")

# Real-data calibration demo (Eris curve + DTCC vol grid): see the header of the source.
add_executable(ccr_calibrate_real examples/calibrate_real.cpp)
target_link_libraries(ccr_calibrate_real PRIVATE ccr)

# Phase 3 demo: calibrate on the sample fixtures, build a 3-netting-set book, write results/exposure_*.csv.
add_executable(ccr_exposure_demo examples/exposure_demo.cpp)
target_link_libraries(ccr_exposure_demo PRIVATE ccr)
target_compile_definitions(ccr_exposure_demo PRIVATE CCR_MARKET_DIR="${CMAKE_CURRENT_SOURCE_DIR}/market"
                                                     CCR_RESULTS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/results")

# Phase 4 demo: the same book under no CSA, a zero-threshold VM CSA and a threshold + MTA CSA,
# writes results/collateral_<set>.csv (python/plot_exposure.py --compare draws collateral_compare.svg).
add_executable(ccr_collateral_demo examples/collateral_demo.cpp)
target_link_libraries(ccr_collateral_demo PRIVATE ccr)
target_compile_definitions(ccr_collateral_demo PRIVATE CCR_MARKET_DIR="${CMAKE_CURRENT_SOURCE_DIR}/market"
                                                       CCR_RESULTS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/results")

# Phase 5 demo: curve bootstrap -> G2++ -> cube -> CVA / DVA / FVA and CS01 per netting set,
# writes results/xva_summary.csv and results/xva_cs01.csv (python/run_xva_report.py turns them into xva_report.md).
add_executable(ccr_xva_demo examples/xva_demo.cpp)
target_link_libraries(ccr_xva_demo PRIVATE ccr)
target_compile_definitions(ccr_xva_demo PRIVATE CCR_MARKET_DIR="${CMAKE_CURRENT_SOURCE_DIR}/market"
                                                CCR_RESULTS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/results")

# Phase 6 demo: point-in-time backtest of the real-world G2++ forecasts on data/treasury_par.csv,
# writes results/backtest_{pits,stats,fits}.csv (python/run_backtest.py turns them into SVGs and backtest_report.md).
add_executable(ccr_backtest_demo examples/backtest_demo.cpp)
target_link_libraries(ccr_backtest_demo PRIVATE ccr)
target_compile_definitions(ccr_backtest_demo PRIVATE CCR_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data"
                                                     CCR_RESULTS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/results")

if(CCR_BUILD_PYTHON)
  find_package(Python COMPONENTS Interpreter Development.Module)
  find_package(pybind11 CONFIG)
  if(pybind11_FOUND AND Python_FOUND)
    pybind11_add_module(_ccr bindings/py_bindings.cpp)
    target_link_libraries(_ccr PRIVATE ccr)
    message(STATUS "Building Python module _ccr for ${Python_EXECUTABLE}")
  else()
    message(WARNING "pybind11 or Python not found: skipping the Python module.")
  endif()
endif()
