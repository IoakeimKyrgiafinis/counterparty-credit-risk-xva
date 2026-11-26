#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/sim/grid.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>

using namespace ccr;
using sim::build_grid;
using sim::default_exposure_dates;

TEST(Grid, DefaultExposureDatesLayout) {
    const auto d = default_exposure_dates(30.0);
    // 0, 13 weekly dates to 3m, 9 monthly (4m..12m), 116 quarterly (1.25y..30y).
    ASSERT_EQ(d.size(), 139u);
    EXPECT_EQ(d.front(), 0.0);
    EXPECT_NEAR(d[1], 1.0 / 52.0, 1e-15);
    EXPECT_NEAR(d[13], 0.25, 1e-15);
    EXPECT_NEAR(d[14], 4.0 / 12.0, 1e-15);
    EXPECT_NEAR(d[22], 1.0, 1e-15);
    EXPECT_NEAR(d[23], 1.25, 1e-15);
    EXPECT_NEAR(d.back(), 30.0, 1e-15);
    for (std::size_t i = 1; i < d.size(); ++i) EXPECT_GT(d[i], d[i - 1] + 1e-12);

    const auto e = default_exposure_dates(7.3); // last date not on the quarterly grid
    EXPECT_EQ(e.back(), 7.3);
    EXPECT_NEAR(e[e.size() - 2], 7.25, 1e-15);

    const auto s = default_exposure_dates(0.1); // shorter than 3m: weeklies up to the last date
    EXPECT_EQ(s.back(), 0.1);
    EXPECT_EQ(s.size(), 1u + 5u + 1u); // 0, 1..5 weeks (5/52 = 0.096), 0.1
    EXPECT_THROW((void)default_exposure_dates(0.0), std::invalid_argument);
    EXPECT_THROW((void)default_exposure_dates(std::numeric_limits<double>::infinity()), std::invalid_argument);
}

TEST(Grid, MergeSortUniqueWithMapping) {
    const std::vector<double> expo{1.0, 0.5, 1.0 + 5e-11}; // deliberately unsorted, one near-duplicate
    const std::vector<double> trade{0.75, 0.25, 0.5 + 3e-11};
    const std::vector<double> extra{2.0, 0.25};
    const auto g = build_grid(expo, trade, extra);
    ASSERT_EQ(g.times.size(), 6u); // 0, 0.25, 0.5, 0.75, 1.0, 2.0
    const double want[] = {0.0, 0.25, 0.5, 0.75, 1.0, 2.0};
    for (std::size_t k = 0; k < 6; ++k) EXPECT_NEAR(g.times[k], want[k], 1e-12);
    EXPECT_EQ(g.times[0], 0.0);
    // Flags: only 0.5 and 1.0 are exposure dates (0 was not requested).
    const char flags[] = {0, 0, 1, 0, 1, 0};
    for (std::size_t k = 0; k < 6; ++k) EXPECT_EQ(g.is_exposure[k], flags[k]) << k;
    ASSERT_EQ(g.exposure_grid_index.size(), 2u);
    EXPECT_EQ(g.exposure_grid_index[0], 2u);
    EXPECT_EQ(g.exposure_grid_index[1], 4u);
    EXPECT_EQ(g.n_exposure(), 2u);
    EXPECT_EQ(g.exposure_time(1), g.times[4]);
    // Mapping of each requested date, in input order (1.0 and 1.0+5e-11 share a point).
    ASSERT_EQ(g.request_to_grid.size(), 3u);
    EXPECT_EQ(g.request_to_grid[0], 4u);
    EXPECT_EQ(g.request_to_grid[1], 2u);
    EXPECT_EQ(g.request_to_grid[2], 4u);
    // Strictly increasing by more than the tolerance.
    for (std::size_t k = 1; k < g.times.size(); ++k) EXPECT_GT(g.times[k] - g.times[k - 1], sim::kTimeTol);
}

TEST(Grid, ZeroIsAGridPointAndExposureOnlyIfRequested) {
    const std::vector<double> expo{0.0, 1.0};
    const auto g = build_grid(expo, {}, {});
    ASSERT_EQ(g.times.size(), 2u);
    EXPECT_EQ(g.times[0], 0.0);
    EXPECT_EQ(g.is_exposure[0], 1);
    EXPECT_EQ(g.request_to_grid[0], 0u);
    const std::vector<double> only{1.0};
    const auto h = build_grid(only, {}, {});
    EXPECT_EQ(h.times[0], 0.0);
    EXPECT_EQ(h.is_exposure[0], 0);
}

TEST(Grid, ClusterIsAnchoredAtItsFirstMember) {
    // 1, 1+0.9e-10 merge; 1+1.8e-10 is more than the tolerance from the anchor and stays separate.
    const std::vector<double> t{1.0, 1.0 + 0.9e-10, 1.0 + 1.8e-10};
    const auto g = build_grid({}, t, {});
    ASSERT_EQ(g.times.size(), 3u); // 0, 1.0, 1.0 + 1.8e-10
    EXPECT_EQ(g.times[1], 1.0);
}

TEST(Grid, ExposureFlagSurvivesMergeWithTradeTime) {
    const std::vector<double> expo{0.5};
    const std::vector<double> trade{0.5 - 2e-11};
    const auto g = build_grid(expo, trade, {});
    ASSERT_EQ(g.times.size(), 2u);
    EXPECT_EQ(g.is_exposure[1], 1);
    EXPECT_EQ(g.request_to_grid[0], 1u);
}

TEST(Grid, InvalidTimesThrow) {
    const std::vector<double> bad_neg{-0.1};
    const std::vector<double> bad_nan{std::numeric_limits<double>::quiet_NaN()};
    EXPECT_THROW((void)build_grid(bad_neg, {}, {}), std::invalid_argument);
    EXPECT_THROW((void)build_grid({}, bad_neg, {}), std::invalid_argument);
    EXPECT_THROW((void)build_grid({}, {}, bad_nan), std::invalid_argument);
}

TEST(Grid, AcceptedByTheSimulator) {
    const model::G2pp m(test::sample_curve(), test::typical_params());
    const auto d = default_exposure_dates(10.0);
    const std::vector<double> req{0.37, 4.123};
    const auto g = build_grid(d, req, {});
    const sim::G2ppSimulator simr(m, g.times);
    sim::SimConfig cfg;
    cfg.n_paths = 8;
    const auto sc = simr.simulate(cfg);
    EXPECT_EQ(sc.n_dates(), g.times.size());
}
