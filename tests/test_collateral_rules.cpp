// Phase 4 rule-level tests on hand-built cubes (no simulation): transfer rule, rounding, margin dates,
// margin-date selection, path-wise acceptance tests 4, 5, 7 and 8 on a synthetic random-walk cube and
// input validation.
#include "ccr/collateral/collateral.hpp"
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/sim/grid.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ccr;
using collateral::CollateralModel;
using collateral::CollateralOptions;
using collateral::Csa;
using exposure::MtmCube;
using exposure::NettingSet;
using exposure::Portfolio;

namespace {

constexpr double kDay = collateral::kBusinessDay;

// One-set cube with values v[date][path] (a hand-built uncollateralised cube).
MtmCube syn_cube(const std::vector<double>& dates, const std::vector<std::vector<double>>& v) {
    MtmCube c;
    c.n_sets = 1;
    c.n_dates = dates.size();
    c.n_paths = v.at(0).size();
    c.dates = dates;
    c.grid_index.resize(dates.size());
    std::iota(c.grid_index.begin(), c.grid_index.end(), std::size_t{0});
    for (const auto& row : v) c.data.insert(c.data.end(), row.begin(), row.end());
    return c;
}

// Gaussian random walk, daily steps (sd 1e6) from V(0) = 0: n_paths paths on dates k / 252.
MtmCube walk_cube(std::size_t n_dates, std::size_t n_paths, unsigned seed = 5) {
    std::mt19937_64 gen(seed);
    std::normal_distribution<double> nd(0.0, 1e6);
    std::vector<double> dates(n_dates);
    for (std::size_t k = 0; k < n_dates; ++k) dates[k] = static_cast<double>(k) * kDay;
    std::vector<std::vector<double>> v(n_dates, std::vector<double>(n_paths, 0.0));
    for (std::size_t k = 1; k < n_dates; ++k)
        for (std::size_t p = 0; p < n_paths; ++p) v[k][p] = v[k - 1][p] + nd(gen);
    return syn_cube(dates, v);
}

Csa zero_csa() {
    Csa c;
    c.mpor_years = 0.0; // margin_frequency_years stays at the one-day default: L = 0
    return c;
}

} // namespace

// ---- transfer rule ---------------------------------------------------------------------------------

TEST(CollateralRules, TargetIsGregoryFormula) {
    Csa c;
    c.threshold_cpty = 3.0;
    c.threshold_own = 2.0;
    EXPECT_DOUBLE_EQ(collateral::credit_support_target(c, 10.0), 7.0);
    EXPECT_DOUBLE_EQ(collateral::credit_support_target(c, 2.5), 0.0);
    EXPECT_DOUBLE_EQ(collateral::credit_support_target(c, -1.0), 0.0);
    EXPECT_DOUBLE_EQ(collateral::credit_support_target(c, -10.0), -8.0);
    c.two_way = false; // one-way: we never post
    EXPECT_DOUBLE_EQ(collateral::credit_support_target(c, -10.0), 0.0);
    EXPECT_DOUBLE_EQ(collateral::credit_support_target(c, 10.0), 7.0);
}

TEST(CollateralRules, MtaBoundaryAndNoRounding) {
    Csa c;
    c.mta = 100.0;
    // |delta| < MTA: no transfer; |delta| == MTA: transfer; without rounding the balance is exactly the target.
    EXPECT_EQ(collateral::updated_balance(c, 0.0, 99.999), 0.0);
    EXPECT_EQ(collateral::updated_balance(c, 0.0, 100.0), 100.0);
    EXPECT_EQ(collateral::updated_balance(c, 100.0, 150.0), 100.0);
    EXPECT_EQ(collateral::updated_balance(c, 100.0, 201.5), 201.5);
    EXPECT_EQ(collateral::updated_balance(c, 100.0, -50.0), -50.0); // delta -150 (two-way)
    c.mta = 0.0;
    EXPECT_EQ(collateral::updated_balance(c, 100.0, 100.0), 100.0); // delta 0: nothing to do
    EXPECT_EQ(collateral::updated_balance(c, 100.0, 100.25), 100.25);
}

TEST(CollateralRules, RoundingActsOnTransfersWithTiesAwayFromZero) {
    Csa c;
    c.rounding = 50.0;
    EXPECT_EQ(collateral::updated_balance(c, 0.0, 25.0), 50.0);    // tie rounds up
    EXPECT_EQ(collateral::updated_balance(c, 0.0, -25.0), -50.0);  // tie rounds away from zero
    EXPECT_EQ(collateral::updated_balance(c, 0.0, 24.9), 0.0);     // rounds to 0: balance unchanged
    EXPECT_EQ(collateral::updated_balance(c, 0.0, 74.0), 50.0);
    EXPECT_EQ(collateral::updated_balance(c, 0.0, 76.0), 100.0);
    EXPECT_EQ(collateral::updated_balance(c, 200.0, 130.0), 150.0); // delta -70 -> -50
    // The transfer is rounded, not the balance: from an unrounded 30 a delta of 70 becomes 50 and the balance 80.
    EXPECT_EQ(collateral::updated_balance(c, 30.0, 100.0), 80.0);
    // MTA first, then rounding: delta 60 < MTA 100 -> no call; delta 120 -> 2 units -> 100.
    c.mta = 100.0;
    EXPECT_EQ(collateral::updated_balance(c, 0.0, 60.0), 0.0);
    EXPECT_EQ(collateral::updated_balance(c, 0.0, 120.0), 100.0);
}

// ---- lag and dates ---------------------------------------------------------------------------------

TEST(CollateralRules, EffectiveLagFollowsBaselFormula) {
    Csa c; // defaults: 10 business days MPoR, daily margining
    EXPECT_DOUBLE_EQ(collateral::effective_lag(c), 10.0 * kDay);
    c.margin_frequency_years = 5.0 * kDay; // weekly: + (5 - 1) days
    EXPECT_NEAR(collateral::effective_lag(c), 14.0 * kDay, 1e-15);
    c.margin_frequency_years = 0.0; // continuous: never below the MPoR
    EXPECT_DOUBLE_EQ(collateral::effective_lag(c), 10.0 * kDay);
    EXPECT_EQ(collateral::effective_lag(c, CollateralModel::Instantaneous), 0.0);
}

TEST(CollateralRules, MarginDatesAreReportingDatesPlusShiftedClampedAndMerged) {
    Csa c;
    c.mpor_years = 0.25;
    c.margin_frequency_years = kDay;
    const std::vector<double> e{0.0, 0.1, 0.5, 1.0};
    // shifted: max(-0.25,0)=0, max(-0.15,0)=0, 0.25, 0.75
    const auto m = collateral::margin_dates(c, e);
    const std::vector<double> want{0.0, 0.1, 0.25, 0.5, 0.75, 1.0};
    ASSERT_EQ(m.size(), want.size());
    for (std::size_t i = 0; i < m.size(); ++i) EXPECT_NEAR(m[i], want[i], 1e-15);
    // A shifted date within kTimeTol of a reporting date is merged, the earliest kept.
    const std::vector<double> e2{0.25, 0.5 + 0.4 * sim::kTimeTol};
    Csa c2;
    c2.mpor_years = 0.25;
    const auto m2 = collateral::margin_dates(c2, e2);
    // {0.25, 0.5+4e-11} united with {0, 0.25+4e-11}: 0.25 and 0.25+4e-11 merge
    ASSERT_EQ(m2.size(), 3u);
    EXPECT_EQ(m2[1], 0.25);
    // Instantaneous: the reporting dates themselves.
    const auto mi = collateral::margin_dates(c, e, CollateralModel::Instantaneous);
    EXPECT_EQ(mi, e);
}

TEST(CollateralRules, CubeDatesAreUnionOverCsaSetsOnly) {
    Portfolio pf;
    pf.add_netting_set({"PLAIN", "X"});
    Csa a;
    a.mpor_years = 0.25;
    pf.add_netting_set({"A", "X", a});
    Csa b;
    b.mpor_years = 0.5;
    pf.add_netting_set({"B", "X", b});
    const std::vector<double> e{0.0, 1.0};
    const auto d = collateral::collateral_cube_dates(pf, e);
    const std::vector<double> want{0.0, 0.5, 0.75, 1.0}; // 1 - 0.25, 1 - 0.5, clamped 0
    ASSERT_EQ(d.size(), want.size());
    for (std::size_t i = 0; i < d.size(); ++i) EXPECT_NEAR(d[i], want[i], 1e-15);
    // A portfolio without CSA: just the reporting dates.
    Portfolio plain;
    plain.add_netting_set({"P", "X"});
    EXPECT_EQ(collateral::collateral_cube_dates(plain, e), e);
}

TEST(CollateralRules, ApplyCsaPicksTheLastMarginDateAtOrBeforeTMinusLag) {
    // L = 0.5. V(0)=10, V(0.5)=20, V(1)=5 on one path, zero threshold two-way.
    Csa c = zero_csa();
    c.mpor_years = 0.5;
    const auto cube = syn_cube({0.0, 0.5, 1.0}, {{10.0}, {20.0}, {5.0}});
    const std::vector<double> e{0.0, 0.5, 1.0};
    const auto r = collateral::apply_csa(cube, 0, c, e);
    ASSERT_EQ(r.n_dates(), 3u);
    EXPECT_DOUBLE_EQ(r.lag, 0.5);
    EXPECT_EQ(r.collateral_row(0)[0], 10.0); // t - L < 0: balance of time 0
    EXPECT_EQ(r.collateral_row(1)[0], 10.0); // t = 0.5: balance agreed at 0
    EXPECT_EQ(r.collateral_row(2)[0], 20.0); // t = 1: balance agreed at 0.5
    EXPECT_EQ(r.net_row(0)[0], 0.0);
    EXPECT_EQ(r.net_row(1)[0], 10.0);
    EXPECT_EQ(r.net_row(2)[0], -15.0);
    // Instantaneous variant: collateral from V(t) itself.
    CollateralOptions inst;
    inst.model = CollateralModel::Instantaneous;
    const auto ri = collateral::apply_csa(cube, 0, c, e, inst);
    for (std::size_t d = 0; d < 3; ++d) EXPECT_EQ(ri.net_row(d)[0], 0.0);
    // The MTA recursion starts from a zero balance at the first margin date: with MTA 15 the first call
    // (delta 10) is skipped, the second (delta 20 - 0) happens, the third (5 - 20 = -15, |.| >= 15) too.
    Csa m = c;
    m.mta = 15.0;
    const auto rm = collateral::apply_csa(cube, 0, m, e, inst);
    EXPECT_EQ(rm.collateral_row(0)[0], 0.0);
    EXPECT_EQ(rm.collateral_row(1)[0], 20.0);
    EXPECT_EQ(rm.collateral_row(2)[0], 5.0);
}

// ---- acceptance tests 4, 5, 7, 8 on a synthetic walk cube ------------------------------------------

TEST(CollateralPathwise, LargeThresholdEqualsUncollateralised) { // acceptance 4
    const auto cube = walk_cube(60, 400);
    Csa c;
    c.threshold_cpty = c.threshold_own = 1e15; // >> max |V|
    std::vector<double> e;
    for (std::size_t k = 0; k < 60; k += 3) e.push_back(cube.dates[k]);
    const auto r = collateral::apply_csa(cube, 0, c, e);
    for (std::size_t d = 0; d < e.size(); ++d) {
        const auto v = cube.set_row(0, 3 * d);
        for (std::size_t p = 0; p < cube.n_paths; ++p) {
            ASSERT_EQ(r.collateral_row(d)[p], 0.0);
            ASSERT_EQ(r.net_row(d)[p], v[p]); // exactly equal
        }
    }
}

TEST(CollateralPathwise, ThresholdWithoutMporGivesMinOfPositivePartAndH) { // acceptance 5
    const auto cube = walk_cube(60, 400);
    Csa c = zero_csa();
    const double H = 2.5e6;
    c.threshold_cpty = c.threshold_own = H;
    std::vector<double> e(cube.dates.begin(), cube.dates.end());
    const auto r = collateral::apply_csa(cube, 0, c, e);
    ASSERT_EQ(r.lag, 0.0);
    double worst = 0.0;
    for (std::size_t d = 0; d < e.size(); ++d) {
        const auto v = cube.set_row(0, d);
        for (std::size_t p = 0; p < cube.n_paths; ++p) {
            const double want = std::min(std::max(v[p], 0.0), H);
            worst = std::max(worst, std::abs(std::max(r.net_row(d)[p], 0.0) - want));
        }
    }
    // V - (V - H) differs from H only by floating-point round-off of a subtraction of values ~1e7:
    // one ulp there is ~2e-9, so 1e-6 leaves a wide margin and would still expose any modelling error.
    EXPECT_LT(worst, 1e-6);
}

TEST(CollateralPathwise, OneWayNeverPostsAndTwoWayExposureIsHigher) { // acceptance 7
    const auto cube = walk_cube(80, 500);
    Csa two = zero_csa();
    two.mpor_years = 10.0 * kDay;
    Csa one = two;
    one.two_way = false;
    std::vector<double> e;
    for (std::size_t k = 10; k < 80; k += 5) e.push_back(cube.dates[k]);
    const auto r2 = collateral::apply_csa(cube, 0, two, e);
    const auto r1 = collateral::apply_csa(cube, 0, one, e);
    double sum_gap = 0.0;
    for (std::size_t d = 0; d < e.size(); ++d)
        for (std::size_t p = 0; p < cube.n_paths; ++p) {
            ASSERT_GE(r1.collateral_row(d)[p], 0.0);
            // With zero threshold and MTA, C1 = max(C2, 0): posted collateral (C2 < 0) exists only two-way and
            // adds to our exposure, so X1 <= X2.
            ASSERT_LE(r1.net_row(d)[p], r2.net_row(d)[p] + 1e-6);
            sum_gap += r2.net_row(d)[p] - r1.net_row(d)[p];
        }
    EXPECT_GT(sum_gap, 0.0);
    // Where we hold collateral both agree exactly.
    for (std::size_t d = 0; d < e.size(); ++d)
        for (std::size_t p = 0; p < cube.n_paths; ++p)
            if (r2.collateral_row(d)[p] >= 0.0) ASSERT_EQ(r1.net_row(d)[p], r2.net_row(d)[p]);
}

TEST(CollateralPathwise, PositiveIndependentAmountReducesExposureOneForOne) { // acceptance 7
    const auto cube = walk_cube(80, 500);
    Csa base = zero_csa();
    base.mpor_years = 10.0 * kDay;
    Csa with = base;
    const double ia = 1.5e6;
    with.independent_amount = ia;
    std::vector<double> e;
    for (std::size_t k = 10; k < 80; k += 5) e.push_back(cube.dates[k]);
    const auto r0 = collateral::apply_csa(cube, 0, base, e);
    const auto r1 = collateral::apply_csa(cube, 0, with, e);
    for (std::size_t d = 0; d < e.size(); ++d)
        for (std::size_t p = 0; p < cube.n_paths; ++p) {
            const double x0 = r0.net_row(d)[p], x1 = r1.net_row(d)[p];
            ASSERT_NEAR(x0 - x1, ia, 1e-6); // X shifts by exactly IA (round-off only)
            ASSERT_EQ(r1.collateral_row(d)[p], r0.collateral_row(d)[p]); // IA is not part of the VM balance
            const double drop = std::max(x0, 0.0) - std::max(x1, 0.0);
            ASSERT_LE(drop, ia + 1e-6);
            if (x0 >= ia) ASSERT_NEAR(drop, ia, 1e-6); // one-for-one wherever exposure exceeds IA
        }
    // Negative IA (posted) raises the exposure by the same amount.
    Csa posted = base;
    posted.independent_amount = -ia;
    const auto rp = collateral::apply_csa(cube, 0, posted, e);
    EXPECT_NEAR(rp.net_row(3)[7] - r0.net_row(3)[7], ia, 1e-6);
}

TEST(CollateralPathwise, BalanceChangesOnlyAtOrBeyondMta) { // acceptance 6 (consistency part)
    const auto cube = walk_cube(120, 300);
    Csa c = zero_csa();
    c.mta = 1.2e6;
    CollateralOptions inst;
    inst.model = CollateralModel::Instantaneous; // C(t) is then the balance sequence itself
    std::vector<double> e(cube.dates.begin(), cube.dates.end());
    const auto r = collateral::apply_csa(cube, 0, c, e, inst);
    std::size_t calls = 0, skips = 0;
    for (std::size_t p = 0; p < cube.n_paths; ++p) {
        double prev = 0.0;
        for (std::size_t d = 0; d < e.size(); ++d) {
            const double target = std::max(cube.set_row(0, d)[p], 0.0) - std::max(-cube.set_row(0, d)[p], 0.0);
            const double got = r.collateral_row(d)[p];
            if (std::abs(target - prev) >= c.mta) {
                ASSERT_EQ(got, target);
                if (target != prev) ++calls;
            } else {
                ASSERT_EQ(got, prev);
                ++skips;
            }
            prev = got;
        }
    }
    EXPECT_GT(calls, 100u); // the test is not vacuous
    EXPECT_GT(skips, 100u);
}

TEST(CollateralPathwise, RoundingAppliesToTransfersNotToTheBalance) { // acceptance 8
    const auto cube = walk_cube(120, 300);
    Csa c = zero_csa();
    c.rounding = 400000.0;
    c.mta = 150000.0;
    CollateralOptions inst;
    inst.model = CollateralModel::Instantaneous;
    std::vector<double> e(cube.dates.begin(), cube.dates.end());
    const auto r = collateral::apply_csa(cube, 0, c, e, inst);
    std::size_t transfers = 0;
    for (std::size_t p = 0; p < cube.n_paths; ++p) {
        double prev = 0.0;
        for (std::size_t d = 0; d < e.size(); ++d) {
            const double got = r.collateral_row(d)[p];
            const double delta = got - prev;
            const double target = cube.set_row(0, d)[p]; // zero threshold, two-way: target = V
            const double units = delta / c.rounding;
            // Every transfer is a whole number of rounding units (balance starts at 0, so the balance is too:
            // that is a consequence of rounding the transfers) ...
            ASSERT_NEAR(units, std::round(units), 1e-9);
            if (delta != 0.0) {
                ++transfers;
                ASSERT_GE(std::abs(target - prev), c.mta); // ... only made when the call reaches the MTA
                ASSERT_LE(std::abs(delta - (target - prev)), 0.5 * c.rounding * (1.0 + 1e-12)); // nearest unit
            } else {
                // No transfer: either below the MTA or the call rounds to zero units.
                ASSERT_TRUE(std::abs(target - prev) < c.mta || std::abs(target - prev) < 0.5 * c.rounding);
            }
            prev = got;
        }
    }
    EXPECT_GT(transfers, 100u);
}

// ---- validation ------------------------------------------------------------------------------------

TEST(CollateralValidation, BadCsaTermsThrow) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (int field = 0; field < 7; ++field) {
        for (const double bad : {-1.0, nan, inf}) {
            Csa c;
            switch (field) {
                case 0: c.threshold_cpty = bad; break;
                case 1: c.threshold_own = bad; break;
                case 2: c.mta = bad; break;
                case 3: c.rounding = bad; break;
                case 4: c.mpor_years = bad; break;
                case 5: c.margin_frequency_years = bad; break;
                default: c.independent_amount = bad; break;
            }
            if (field == 6 && bad == -1.0) { // a negative IA (posted) is valid
                EXPECT_NO_THROW(collateral::validate_csa(c));
                continue;
            }
            EXPECT_THROW(collateral::validate_csa(c), std::invalid_argument) << "field " << field << " value " << bad;
        }
    }
    try {
        Csa c;
        c.mta = -5.0;
        collateral::validate_csa(c);
        FAIL();
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("mta"), std::string::npos); // names the input
    }
    EXPECT_NO_THROW(collateral::validate_csa(Csa{}));
}

TEST(CollateralValidation, PortfolioRejectsAnInvalidCsa) {
    Portfolio pf;
    Csa c;
    c.threshold_cpty = -1.0;
    EXPECT_THROW(pf.add_netting_set({"A", "X", c}), std::invalid_argument);
    EXPECT_TRUE(pf.netting_sets().empty());
    EXPECT_NO_THROW(pf.add_netting_set({"A", "X", Csa{}}));
    EXPECT_TRUE(pf.netting_sets()[0].csa.has_value());
}

TEST(CollateralValidation, ApplyCsaRejectsBadInputs) {
    const auto cube = syn_cube({0.0, 0.5, 1.0}, {{1.0, 2.0}, {2.0, 3.0}, {3.0, 4.0}});
    Csa c = zero_csa();
    const std::vector<double> ok{0.0, 0.5, 1.0};
    EXPECT_THROW((void)collateral::apply_csa(cube, 1, c, ok), std::invalid_argument);                    // set index
    EXPECT_THROW((void)collateral::apply_csa(cube, 0, c, std::vector<double>{}), std::invalid_argument);  // empty
    EXPECT_THROW((void)collateral::apply_csa(cube, 0, c, std::vector<double>{0.5, 0.5}), std::invalid_argument);
    EXPECT_THROW((void)collateral::apply_csa(cube, 0, c, std::vector<double>{0.5, 0.0}), std::invalid_argument);
    EXPECT_THROW((void)collateral::apply_csa(cube, 0, c, std::vector<double>{-0.5, 0.0}), std::invalid_argument);
    EXPECT_THROW((void)collateral::apply_csa(cube, 0, c, std::vector<double>{0.0, std::nan("")}), std::invalid_argument);
    CollateralOptions bad;
    bad.n_threads = -1;
    EXPECT_THROW((void)collateral::apply_csa(cube, 0, c, ok, bad), std::invalid_argument);
    Csa neg = c;
    neg.mta = -1.0;
    EXPECT_THROW((void)collateral::apply_csa(cube, 0, neg, ok), std::invalid_argument);
    // A reporting date missing from the cube is named in the message.
    try {
        (void)collateral::apply_csa(cube, 0, c, std::vector<double>{0.0, 0.75});
        FAIL() << "expected a throw";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("0.75"), std::string::npos) << e.what();
    }
    // So is a margin date (t - L) the cube lacks.
    Csa lagged = c;
    lagged.mpor_years = 0.25;
    try {
        (void)collateral::apply_csa(cube, 0, lagged, ok);
        FAIL() << "expected a throw";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("0.25"), std::string::npos) << e.what();
    }
    // Portfolio overload: a set without CSA still needs the dates in the cube; index checked.
    Portfolio pf;
    pf.add_netting_set({"P", "X"});
    EXPECT_THROW((void)collateral::apply_csa(pf, cube, 1, ok), std::invalid_argument);
    EXPECT_THROW((void)collateral::apply_csa(pf, cube, 0, std::vector<double>{0.0, 0.75}), std::invalid_argument);
    const auto plain = collateral::apply_csa(pf, cube, 0, ok); // acceptance 1 at rule level: X = V, C = 0
    for (std::size_t d = 0; d < 3; ++d)
        for (std::size_t p = 0; p < 2; ++p) {
            EXPECT_EQ(plain.net_row(d)[p], cube.set_row(0, d)[p]);
            EXPECT_EQ(plain.collateral_row(d)[p], 0.0);
        }
}
