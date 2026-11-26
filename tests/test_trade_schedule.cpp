#include "ccr/trade/fixing_history.hpp"
#include "ccr/trade/schedule.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

using namespace ccr::trade;

namespace {
void expect_contiguous(const std::vector<Period>& ps, double start, double maturity) {
    ASSERT_FALSE(ps.empty());
    EXPECT_EQ(ps.front().accrual_start, start);
    EXPECT_EQ(ps.back().accrual_end, maturity);
    double total = 0.0;
    for (std::size_t i = 0; i < ps.size(); ++i) {
        EXPECT_EQ(ps[i].pay, ps[i].accrual_end);
        EXPECT_EQ(ps[i].reset, ps[i].accrual_start);
        EXPECT_EQ(ps[i].yf, ps[i].accrual_end - ps[i].accrual_start);
        EXPECT_GT(ps[i].yf, 1e-10);
        if (i > 0) EXPECT_EQ(ps[i - 1].accrual_end, ps[i].accrual_start); // exactly shared boundaries
        total += ps[i].yf;
    }
    EXPECT_NEAR(total, maturity - start, 1e-12);
}
} // namespace

TEST(Schedule, RegularQuarterly) {
    const auto ps = make_schedule(0.0, 5.0, 4);
    ASSERT_EQ(ps.size(), 20u);
    expect_contiguous(ps, 0.0, 5.0);
    for (const auto& p : ps) EXPECT_NEAR(p.yf, 0.25, 1e-14);
}

TEST(Schedule, ShortFrontStub) {
    // 2.3y annual: boundaries 2.3, 1.3, 0.3 and then the start 0 -> a 0.3y front stub.
    const auto ps = make_schedule(0.0, 2.3, 1);
    ASSERT_EQ(ps.size(), 3u);
    expect_contiguous(ps, 0.0, 2.3);
    EXPECT_NEAR(ps[0].yf, 0.3, 1e-12);
    EXPECT_NEAR(ps[1].yf, 1.0, 1e-12);
    EXPECT_NEAR(ps[2].yf, 1.0, 1e-12);
}

TEST(Schedule, StubShorterThanToleranceIsDropped) {
    // The would-be boundary at ~0.3 is 1e-12 after the start: absorbed, so 2 periods, no sliver.
    const double start = 0.3 + 1e-12;
    const auto ps = make_schedule(start, 2.3, 1);
    ASSERT_EQ(ps.size(), 2u);
    expect_contiguous(ps, start, 2.3);
    EXPECT_NEAR(ps[0].yf, 1.0, 1e-11);
    // A stub of 1e-9 (above the 1e-10 tolerance) is kept.
    const auto ps2 = make_schedule(0.3 - 1e-9, 2.3, 1);
    ASSERT_EQ(ps2.size(), 3u);
    EXPECT_NEAR(ps2[0].yf, 1e-9, 1e-12);
}

TEST(Schedule, SeasonedStartBeforeValuation) {
    // Started 0.4y ago, quarterly to 4.6y: boundaries 4.6 - i/4 ... 0.1, -0.15, and
    // -0.15 - 0.25 = -0.4 is the start itself, so the schedule is regular and begins at -0.4.
    const auto ps = make_schedule(-0.4, 4.6, 4);
    expect_contiguous(ps, -0.4, 4.6);
    ASSERT_EQ(ps.size(), 20u);
    EXPECT_LT(ps[0].reset, 0.0);
    EXPECT_LT(ps[1].reset, 0.0); // [-0.15, 0.1] straddles valuation: reset in the past, pay after
    EXPECT_GT(ps[1].pay, 0.0);
    EXPECT_NEAR(ps[1].reset, -0.15, 1e-12);
    // Irregular seasoned start: -0.4 with maturity 4.7 -> boundaries ... 0.2, -0.05, -0.3, then stub [-0.4, -0.3].
    const auto q = make_schedule(-0.4, 4.7, 4);
    expect_contiguous(q, -0.4, 4.7);
    EXPECT_NEAR(q[0].yf, 0.1, 1e-12);
    EXPECT_NEAR(q[1].accrual_start, -0.3, 1e-12);
}

TEST(Schedule, ForwardStarting) {
    const auto ps = make_schedule(1.0, 6.0, 4);
    ASSERT_EQ(ps.size(), 20u);
    expect_contiguous(ps, 1.0, 6.0);
    EXPECT_EQ(ps[0].reset, 1.0);
    // Forward start with a stub: 1.1 .. 6.0 annual -> stub [1.1, 2.0].
    const auto q = make_schedule(1.1, 6.0, 1);
    ASSERT_EQ(q.size(), 5u);
    expect_contiguous(q, 1.1, 6.0);
    EXPECT_NEAR(q[0].yf, 0.9, 1e-12);
}

TEST(Schedule, SinglePeriodAndShortTenor) {
    const auto ps = make_schedule(0.0, 0.1, 4); // shorter than one period: one stub period
    ASSERT_EQ(ps.size(), 1u);
    EXPECT_NEAR(ps[0].yf, 0.1, 1e-15);
}

TEST(Schedule, InvalidInputsThrow) {
    EXPECT_THROW((void)make_schedule(1.0, 1.0, 1), std::invalid_argument);
    EXPECT_THROW((void)make_schedule(2.0, 1.0, 1), std::invalid_argument);
    EXPECT_THROW((void)make_schedule(0.0, 1.0, 0), std::invalid_argument);
    EXPECT_THROW((void)make_schedule(0.0, std::numeric_limits<double>::quiet_NaN(), 1), std::invalid_argument);
    EXPECT_THROW((void)make_schedule(std::numeric_limits<double>::infinity(), 1.0, 1), std::invalid_argument);
}

TEST(FixingHistoryTest, LookupWithToleranceAndMissing) {
    FixingHistory h;
    h.add("T1", -0.15, 0.031);
    EXPECT_DOUBLE_EQ(h.get("T1", -0.15), 0.031);
    EXPECT_DOUBLE_EQ(h.get("T1", -0.15 + 5e-11), 0.031); // inside the 1e-10 time key tolerance
    EXPECT_FALSE(h.find("T1", -0.15 + 5e-10).has_value());
    EXPECT_FALSE(h.find("T2", -0.15).has_value());
    h.add("T1", -0.15 + 2e-11, 0.04); // same key within tolerance: overwritten
    EXPECT_DOUBLE_EQ(h.get("T1", -0.15), 0.04);
    try {
        (void)h.get("T2", -0.4);
        FAIL() << "expected an exception";
    } catch (const std::invalid_argument& e) {
        const std::string msg = e.what();
        EXPECT_NE(msg.find("T2"), std::string::npos);
        EXPECT_NE(msg.find("-0.4"), std::string::npos);
    }
    EXPECT_THROW(h.add("T1", std::numeric_limits<double>::quiet_NaN(), 0.01), std::invalid_argument);
}
