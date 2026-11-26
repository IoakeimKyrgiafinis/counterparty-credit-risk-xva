#include "ccr/exposure/allocation.hpp"
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/exposure/profiles.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/trade/european_swaption.hpp"
#include "ccr/trade/interest_rate_swap.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ccr;
using exposure::MtmCube;
using exposure::Portfolio;
using model::G2pp;
using trade::InterestRateSwap;
using trade::SwapSpec;

namespace {

constexpr double kN = 1e6;

SwapSpec swap_spec(const std::string& id, const std::string& ns, double N, bool payer, double K, double start,
                   double mat, int ffreq = 1, int lfreq = 4) {
    SwapSpec s;
    s.trade_id = id;
    s.netting_set_id = ns;
    s.notional = N;
    s.payer_fixed = payer;
    s.fixed_rate = K;
    s.start = start;
    s.maturity = mat;
    s.fixed_freq = ffreq;
    s.float_freq = lfreq;
    return s;
}

double par_rate(const curve::DiscountCurve& c, double mat) {
    double ann = 0.0;
    for (int i = 1; i <= static_cast<int>(std::lround(mat)); ++i) ann += c.df(static_cast<double>(i));
    return (1.0 - c.df(mat)) / ann;
}

struct Book {
    curve::DiscountCurve curve = test::sample_curve();
    G2pp model{curve, test::typical_params()};
    std::vector<std::shared_ptr<const trade::Trade>> trades;

    Book() {
        trades.push_back(std::make_shared<InterestRateSwap>(
            swap_spec("s5", "S0", kN, true, par_rate(curve, 5.0) + 0.002, 0.0, 5.0)));
        trades.push_back(std::make_shared<InterestRateSwap>(
            swap_spec("s3", "S0", 0.7 * kN, false, par_rate(curve, 3.0) - 0.001, 0.0, 3.0, 2, 2)));
        trades.push_back(std::make_shared<trade::EuropeanSwaption>(
            "sw", "S0", InterestRateSwap(swap_spec("sw", "S0", kN, true, par_rate(curve, 5.0), 1.0, 5.0)), 1.0, true));
        trades.push_back(std::make_shared<InterestRateSwap>(
            swap_spec("o4", "S1", kN, true, par_rate(curve, 4.0) + 0.004, 0.0, 4.0)));
    }
    // Portfolio of the given trades (by index), sets S0 and S1 always present.
    [[nodiscard]] Portfolio portfolio(const std::vector<std::size_t>& which) const {
        Portfolio pf;
        pf.add_netting_set({"S0", "cp0"});
        pf.add_netting_set({"S1", "cp1"});
        for (const auto i : which) pf.add_trade(trades[i]);
        return pf;
    }
};

struct RunData {
    sim::SimGrid grid;
    sim::ScenarioSet sc;
    MtmCube cube;
};

RunData run_book(const Book& b, const Portfolio& pf, bool per_trade = true, int threads = 0) {
    RunData r;
    r.grid = exposure::portfolio_grid(pf, {});
    sim::SimConfig cfg;
    cfg.n_paths = 8000;
    cfg.seed = 17;
    cfg.antithetic = true;
    r.sc = sim::G2ppSimulator(b.model, r.grid.times).simulate(cfg);
    exposure::CubeOptions o;
    o.per_trade = per_trade;
    o.n_threads = threads;
    r.cube = exposure::compute_mtm_cube(pf, b.model, r.sc, r.grid, {}, o);
    return r;
}

} // namespace

// ---- spec acceptance test 4: Euler allocation sums to the netting-set EE ---------------------------------

TEST(Allocation, EulerSumsToNettingSetEeOnEveryDate) {
    const Book b;
    const auto pf = b.portfolio({0, 1, 2, 3});
    const auto r = run_book(b, pf);
    for (std::size_t s = 0; s < 2; ++s) {
        const auto al = exposure::euler_allocation(pf, r.cube, r.sc, s);
        const auto prof = exposure::compute_profiles(r.cube, r.sc, s);
        ASSERT_EQ(al.trade_index.size(), s == 0 ? 3u : 1u);
        std::size_t positive_dates = 0;
        for (std::size_t d = 0; d < r.cube.n_dates; ++d) {
            double sum_ee = 0.0, sum_dee = 0.0;
            for (std::size_t j = 0; j < al.trade_index.size(); ++j) {
                sum_ee += al.ee[j][d];
                sum_dee += al.dee[j][d];
            }
            // 1e-12 relative to EE (the sums of ~1e4 compensated terms are accurate to ~1e-15 relative).
            EXPECT_LE(std::abs(sum_ee - prof.ee[d]), 1e-12 * prof.ee[d]) << "set " << s << " date " << d;
            EXPECT_LE(std::abs(sum_dee - prof.dee[d]), 1e-12 * prof.dee[d]) << "set " << s << " date " << d;
            // The allocation's own total is the same number as the profile EE.
            EXPECT_LE(std::abs(al.ee_total[d] - prof.ee[d]), 1e-12 * prof.ee[d]);
            EXPECT_LE(std::abs(al.dee_total[d] - prof.dee[d]), 1e-12 * prof.dee[d]);
            positive_dates += prof.ee[d] > 0.0;
        }
        EXPECT_GT(positive_dates, 20u);
    }
}

TEST(Allocation, EulerMatchesIndependentLoopAndTheDerivativeOfEe) {
    const Book b;
    const auto pf = b.portfolio({0, 1, 2, 3});
    const auto r = run_book(b, pf);
    const auto al = exposure::euler_allocation(pf, r.cube, r.sc, 0);
    const std::size_t n = r.cube.n_paths;
    const double h = 1e-5;
    for (std::size_t d = 5; d < r.cube.n_dates; d += 7) {
        const auto v = r.cube.set_row(0, d);
        for (std::size_t j = 0; j < al.trade_index.size(); ++j) {
            const auto vi = r.cube.trade_row(al.trade_index[j], d);
            // Independent plain loop: E[V_i 1{V > 0}].
            double e = 0.0, de = 0.0;
            for (std::size_t p = 0; p < n; ++p)
                if (v[p] > 0.0) {
                    e += vi[p];
                    de += r.sc.disc_at(r.cube.grid_index[d], p) * vi[p];
                }
            e /= static_cast<double>(n);
            de /= static_cast<double>(n);
            const double scale = std::max(al.ee_total[d], 1.0);
            EXPECT_NEAR(al.ee[j][d], e, 1e-10 * scale);
            EXPECT_NEAR(al.dee[j][d], de, 1e-10 * scale);
            // Euler = derivative of EE in the trade's weight: (EE(V + h V_i) - EE(V)) / h. Paths with
            // |V| < h |V_i| make the difference quotient differ from E[V_i 1{V>0}] by O(h * density), well
            // inside 1e-3 of the netting-set EE here (h = 1e-5, values ~1e4-1e5 per unit of V_i).
            std::vector<double> bump(r.cube.n_dates * n, 0.0);
            for (std::size_t p = 0; p < n; ++p) bump[d * n + p] = h * vi[p];
            const auto bumped = exposure::ee_with_new_trade(r.cube, 0, bump);
            EXPECT_NEAR((bumped[d] - al.ee_total[d]) / h, al.ee[j][d], 1e-3 * scale) << "date " << d << " trade " << j;
        }
    }
}

// ---- spec acceptance test 5: netting benefit ----------------------------------------------------------

TEST(Allocation, NettingBenefitOffsettingTradesAndSplitSets) {
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const double K = par_rate(curve, 4.0) + 0.003;
    auto payer = std::make_shared<InterestRateSwap>(swap_spec("p", "N", kN, true, K, 0.0, 4.0));
    auto recv = std::make_shared<InterestRateSwap>(swap_spec("r", "N", kN, false, K, 0.0, 4.0));
    auto run_pf = [&](const Portfolio& pf) {
        RunData r;
        r.grid = exposure::portfolio_grid(pf, {});
        sim::SimConfig cfg;
        cfg.n_paths = 4000;
        cfg.seed = 3;
        r.sc = sim::G2ppSimulator(m, r.grid.times).simulate(cfg);
        r.cube = exposure::compute_mtm_cube(pf, m, r.sc, r.grid);
        return r;
    };
    // Exactly offsetting trades in one netting set: V = 0 on every path, EE = 0.
    Portfolio one;
    one.add_netting_set({"N", "cp"});
    one.add_trade(payer);
    one.add_trade(recv);
    const auto r1 = run_pf(one);
    const auto p1 = exposure::compute_profiles(r1.cube, r1.sc, 0);
    for (std::size_t d = 0; d < p1.n_dates(); ++d) {
        EXPECT_NEAR(p1.ee[d], 0.0, 1e-9) << d; // the payer and receiver rows are exact negatives, so exactly 0 up to ulps
        EXPECT_NEAR(p1.pfe[1][d], 0.0, 1e-9) << d;
    }
    // The same two trades in separate netting sets (same scenarios: same grid and seed): the sets' EEs are the
    // standalone EEs, and their sum is the un-netted EE.
    Portfolio two;
    two.add_netting_set({"A", "cp"});
    two.add_netting_set({"B", "cp"});
    two.add_trade(std::make_shared<InterestRateSwap>(swap_spec("p", "A", kN, true, K, 0.0, 4.0)));
    two.add_trade(std::make_shared<InterestRateSwap>(swap_spec("r", "B", kN, false, K, 0.0, 4.0)));
    const auto r2 = run_pf(two);
    ASSERT_EQ(r2.grid.times, r1.grid.times);
    const auto pa = exposure::compute_profiles(r2.cube, r2.sc, 0);
    const auto pb = exposure::compute_profiles(r2.cube, r2.sc, 1);
    // Standalone single-trade portfolios on the same grid.
    auto standalone = [&](bool is_payer) {
        Portfolio pf;
        pf.add_netting_set({"X", "cp"});
        pf.add_trade(std::make_shared<InterestRateSwap>(swap_spec("t", "X", kN, is_payer, K, 0.0, 4.0)));
        auto r = run_pf(pf);
        return exposure::compute_profiles(r.cube, r.sc, 0);
    };
    const auto sa = standalone(true), sb = standalone(false);
    for (std::size_t d = 0; d < pa.n_dates(); ++d) {
        EXPECT_NEAR(pa.ee[d], sa.ee[d], 1e-12 * std::max(sa.ee[d], 1.0));
        EXPECT_NEAR(pb.ee[d], sb.ee[d], 1e-12 * std::max(sb.ee[d], 1.0));
        // Gross exposure of the two sets is strictly positive where the swap has value, netted is zero.
    }
    const std::size_t mid = pa.n_dates() / 2;
    EXPECT_GT(pa.ee[mid] + pb.ee[mid], 1000.0);
    EXPECT_NEAR(p1.ee[mid], 0.0, 1e-9);
}

TEST(Allocation, PartialNettingNeverIncreasesEe) {
    const Book b;
    const auto pf = b.portfolio({0, 1, 2});
    const auto r = run_book(b, pf);
    const auto net = exposure::compute_profiles(r.cube, r.sc, 0);
    // Sum of the standalone EEs: E[max(V_i,0)] per trade from the trade cube.
    for (std::size_t d = 0; d < r.cube.n_dates; ++d) {
        double gross = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            double e = 0.0;
            for (const double v : r.cube.trade_row(i, d)) e += std::max(v, 0.0);
            gross += e / static_cast<double>(r.cube.n_paths);
        }
        EXPECT_LE(net.ee[d], gross * (1.0 + 1e-12) + 1e-9) << d;
    }
}

// ---- incremental EE utilities ----------------------------------------------------------------------------------

TEST(Allocation, IncrementalEeWithoutAndWithTradeMatchRecomputation) {
    const Book b;
    const auto full = b.portfolio({0, 1, 2, 3});
    const auto r = run_book(b, full);
    const auto base = exposure::compute_profiles(r.cube, r.sc, 0);
    const std::size_t n = r.cube.n_paths;
    for (const std::size_t drop : {0u, 1u, 2u}) {
        // Independent recomputation: a portfolio without the trade, valued on the very same scenarios and grid.
        std::vector<std::size_t> rest;
        for (const std::size_t i : {0u, 1u, 2u, 3u})
            if (i != drop) rest.push_back(i);
        const auto reduced = b.portfolio(rest);
        const auto cube2 = exposure::compute_mtm_cube(reduced, b.model, r.sc, r.grid);
        const auto prof2 = exposure::compute_profiles(cube2, r.sc, 0);
        const auto without = exposure::ee_without_trade(full, r.cube, drop);
        const auto incr = exposure::incremental_ee_of_trade(full, r.cube, drop);
        ASSERT_EQ(without.size(), r.cube.n_dates);
        for (std::size_t d = 0; d < r.cube.n_dates; ++d) {
            EXPECT_NEAR(without[d], prof2.ee[d], 1e-8) << "drop " << drop << " date " << d; // rounding of V - V_i vs sum
            EXPECT_NEAR(incr[d], base.ee[d] - prof2.ee[d], 1e-8) << "drop " << drop << " date " << d;
        }
    }
    // New trade given by its value rows: here trade 3's rows (from the other netting set) added to set 0.
    std::vector<double> rows(r.cube.n_dates * n);
    for (std::size_t d = 0; d < r.cube.n_dates; ++d) {
        const auto v3 = r.cube.trade_row(3, d);
        std::copy(v3.begin(), v3.end(), rows.begin() + static_cast<std::ptrdiff_t>(d * n));
    }
    const auto with = exposure::ee_with_new_trade(r.cube, 0, rows);
    const auto incr = exposure::incremental_ee_new_trade(r.cube, 0, rows);
    for (std::size_t d = 0; d < r.cube.n_dates; d += 5) {
        double e = 0.0;
        for (std::size_t p = 0; p < n; ++p) e += std::max(r.cube.set_row(0, d)[p] + r.cube.trade_row(3, d)[p], 0.0);
        e /= static_cast<double>(n);
        EXPECT_NEAR(with[d], e, 1e-8);
        EXPECT_NEAR(incr[d], e - base.ee[d], 1e-8);
    }
    // Subadditivity: adding a trade never costs more than its standalone EE.
    for (std::size_t d = 0; d < r.cube.n_dates; ++d) {
        double alone = 0.0;
        for (const double v : r.cube.trade_row(3, d)) alone += std::max(v, 0.0);
        EXPECT_LE(incr[d], alone / static_cast<double>(n) + 1e-8);
    }
    EXPECT_THROW((void)exposure::ee_with_new_trade(r.cube, 0, std::vector<double>(3)), std::invalid_argument);
}

TEST(Allocation, NeedsTheTradeCubeAndIsThreadIndependent) {
    const Book b;
    const auto pf = b.portfolio({0, 1, 2, 3});
    const auto lite = run_book(b, pf, false);
    EXPECT_THROW((void)exposure::euler_allocation(pf, lite.cube, lite.sc, 0), std::invalid_argument);
    EXPECT_THROW((void)exposure::ee_without_trade(pf, lite.cube, 0), std::invalid_argument);
    const auto r = run_book(b, pf, true, 1);
    const auto a1 = exposure::euler_allocation(pf, r.cube, r.sc, 0, 1);
    const auto a4 = exposure::euler_allocation(pf, r.cube, r.sc, 0, 4);
    ASSERT_EQ(a1.ee.size(), a4.ee.size());
    for (std::size_t j = 0; j < a1.ee.size(); ++j) {
        EXPECT_EQ(std::memcmp(a1.ee[j].data(), a4.ee[j].data(), a1.ee[j].size() * sizeof(double)), 0);
        EXPECT_EQ(std::memcmp(a1.dee[j].data(), a4.dee[j].data(), a1.dee[j].size() * sizeof(double)), 0);
    }
    EXPECT_THROW((void)exposure::euler_allocation(pf, r.cube, r.sc, 5), std::invalid_argument);
    EXPECT_THROW((void)exposure::ee_without_trade(pf, r.cube, 99), std::invalid_argument);
}
