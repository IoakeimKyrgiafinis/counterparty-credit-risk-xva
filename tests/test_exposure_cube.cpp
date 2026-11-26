#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/trade/interest_rate_swap.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>

using namespace ccr;
using exposure::CubeOptions;
using exposure::MtmCube;
using exposure::Portfolio;
using model::G2pp;
using trade::FixingHistory;
using trade::InterestRateSwap;
using trade::SwapSpec;

namespace {

SwapSpec make_spec(const std::string& id, const std::string& ns, double N, bool payer, double K, double start,
                   double mat, int ffreq = 1, int lfreq = 4, double spread = 0.0) {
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
    s.float_spread = spread;
    return s;
}

std::shared_ptr<const trade::Trade> swap_ptr(const SwapSpec& s) { return std::make_shared<InterestRateSwap>(s); }

struct Run {
    sim::SimGrid grid;
    sim::ScenarioSet sc;
    MtmCube cube;
};

Run run(const Portfolio& pf, const G2pp& m, const std::vector<double>& expo, std::size_t n_paths, std::uint64_t seed = 7,
        const FixingHistory& h = {}, const CubeOptions& o = {}) {
    Run r;
    r.grid = exposure::portfolio_grid(pf, expo);
    sim::SimConfig cfg;
    cfg.n_paths = n_paths;
    cfg.seed = seed;
    r.sc = sim::G2ppSimulator(m, r.grid.times).simulate(cfg);
    r.cube = exposure::compute_mtm_cube(pf, m, r.sc, r.grid, h, o);
    return r;
}

std::size_t grid_idx(const sim::SimGrid& g, double t) {
    for (std::size_t k = 0; k < g.times.size(); ++k)
        if (std::abs(g.times[k] - t) < 1e-9) return k;
    ADD_FAILURE() << "time " << t << " is not a grid point";
    return 0;
}

// Boundaries start + i / freq (forward construction, independent of the backward schedule code);
// the tests only use (maturity - start) * freq integral.
std::vector<double> bounds(double start, double mat, int freq) {
    const long n = std::lround((mat - start) * freq);
    std::vector<double> b;
    for (long i = 0; i <= n; ++i) b.push_back(start + static_cast<double>(i) / freq);
    return b;
}

// Time-0 value to the holder, from the curve alone. hist: fixing of a reset before 0.
double closed_form(const curve::DiscountCurve& c, const SwapSpec& s, double hist) {
    const double sgn = s.payer_fixed ? 1.0 : -1.0;
    double fixed = 0.0, flt = 0.0;
    const auto fb = bounds(s.start, s.maturity, s.fixed_freq);
    for (std::size_t i = 0; i + 1 < fb.size(); ++i)
        if (fb[i + 1] > 1e-10) fixed += s.notional * s.fixed_rate * (fb[i + 1] - fb[i]) * c.df(fb[i + 1]);
    const auto lb = bounds(s.start, s.maturity, s.float_freq);
    for (std::size_t j = 0; j + 1 < lb.size(); ++j) {
        const double st = lb[j], e = lb[j + 1], yf = e - st;
        if (e <= 1e-10) continue; // paid (or paying exactly now: ex-coupon)
        const double L = st >= -1e-10 ? (c.df(std::max(st, 0.0)) / c.df(e) - 1.0) / yf : hist;
        flt += s.notional * (L + s.float_spread) * yf * c.df(e);
    }
    return sgn * (flt - fixed);
}

double par_rate(const curve::DiscountCurve& c, double start, double mat, int ffreq) {
    const auto fb = bounds(start, mat, ffreq);
    double ann = 0.0;
    for (std::size_t i = 0; i + 1 < fb.size(); ++i) ann += (fb[i + 1] - fb[i]) * c.df(fb[i + 1]);
    return (c.df(start) - c.df(mat)) / ann;
}

} // namespace

// ---- spec acceptance test 1 ------------------------------------------------------------------

TEST(Cube, TimeZeroValueEqualsClosedFormOffTheCurve) {
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const double N = 1e6;
    const double hist_rate = 0.032;
    std::vector<SwapSpec> specs{
        make_spec("A", "NS", N, true, 0.04, 0.0, 5.0),
        make_spec("B", "NS", N, false, 0.035, 0.0, 10.0, 1, 4, 0.0025),   // receiver, with a spread
        make_spec("C", "NS", N, true, 0.04, 1.0, 7.0, 2, 4),               // forward-starting, semi-annual fixed
        make_spec("D", "NS", N, true, 0.03, -0.4, 4.6),                    // seasoned: reset -0.15 from history
        make_spec("E", "NS", N, false, 0.03, -0.25, 3.0, 4, 4, 0.001),     // reset at exactly 0: no history needed
        make_spec("F", "NS", N, true, 0.04, 0.0, 3.0, 1, 1),               // annual float
    };
    Portfolio pf;
    pf.add_netting_set({"NS", "CP"});
    FixingHistory hist;
    for (const auto& s : specs) pf.add_trade(swap_ptr(s));
    hist.add("D", -0.15, hist_rate);
    // Only the coarsest exposure grid: date 0 is what is checked here.
    const auto r = run(pf, m, {0.0, 1.0}, 16, 3, hist, [] { CubeOptions o; o.per_trade = true; return o; }());
    ASSERT_EQ(r.cube.dates[0], 0.0);
    for (std::size_t i = 0; i < specs.size(); ++i) {
        const double want = closed_form(curve, specs[i], hist_rate);
        for (double v : r.cube.trade_row(i, 0)) EXPECT_NEAR(v, want, 1e-10 * N) << specs[i].trade_id;
    }
    // Rough sanity that the closed form is not trivially zero.
    EXPECT_GT(std::abs(closed_form(curve, specs[0], hist_rate)), 1e3);
}

TEST(Cube, ParSwapValuesToZero) {
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const double N = 1e7;
    Portfolio pf;
    pf.add_netting_set({"NS", "CP"});
    pf.add_trade(swap_ptr(make_spec("P1", "NS", N, true, par_rate(curve, 0.0, 5.0, 1), 0.0, 5.0)));
    pf.add_trade(swap_ptr(make_spec("P2", "NS", N, false, par_rate(curve, 1.0, 8.0, 2), 1.0, 8.0, 2, 4)));
    const auto r = run(pf, m, {0.0, 1.0}, 8, 3, {}, [] { CubeOptions o; o.per_trade = true; return o; }());
    for (std::size_t i = 0; i < 2; ++i)
        for (double v : r.cube.trade_row(i, 0)) EXPECT_NEAR(v, 0.0, 1e-10 * N);
}

// ---- spec acceptance test 2: martingale ---------------------------------------------------------

TEST(Cube, MartingaleSeasonedAndForwardStarting) {
    // E[ D(0,t) V(t) + sum_{0 < tau <= t} D(0,tau) CF(tau) ] = V(0), cash flows discounted along the path.
    // Every payment time <= t is on the grid (multiples of 0.05), so D(0,tau) is on-path. The standard
    // error comes from the iid sample of path values; the bound is 4 s.e. (false-alarm rate ~6e-5 per
    // check, and the seed is fixed).
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const double hist_rate = 0.031;
    const std::vector<SwapSpec> specs{
        make_spec("SEAS", "A", 1.0, true, 0.04, -0.4, 4.6, 1, 4, 0.0010),
        make_spec("FWD", "B", 1.0, false, 0.035, 0.5, 5.5, 1, 4, 0.0005),
    };
    Portfolio pf;
    pf.add_netting_set({"A", "CP1"});
    pf.add_netting_set({"B", "CP2"});
    for (const auto& s : specs) pf.add_trade(swap_ptr(s));
    FixingHistory hist;
    hist.add("SEAS", -0.15, hist_rate);

    std::vector<double> expo;
    for (int j = 0; j <= 60; ++j) expo.push_back(0.05 * j);
    const std::size_t n_paths = 20000;
    const auto r = run(pf, m, expo, n_paths, 7, hist);

    for (std::size_t si = 0; si < specs.size(); ++si) {
        const SwapSpec& s = specs[si];
        const double sgn = s.payer_fixed ? 1.0 : -1.0;
        const double v0 = closed_form(curve, s, hist_rate);
        const auto fb = bounds(s.start, s.maturity, s.fixed_freq);
        const auto lb = bounds(s.start, s.maturity, s.float_freq);
        for (double t : {0.1, 0.35, 0.6, 1.0, 1.6, 3.0}) {
            const std::size_t kt = grid_idx(r.grid, t);
            std::size_t d = 0;
            while (std::abs(r.cube.dates[d] - t) > 1e-9) ++d;
            const auto row = r.cube.set_row(si, d);
            test::Stats st;
            for (std::size_t p = 0; p < n_paths; ++p) {
                double acc = r.sc.disc_at(kt, p) * row[p];
                for (std::size_t i = 0; i + 1 < fb.size(); ++i) {
                    const double pay = fb[i + 1];
                    if (pay > 1e-10 && pay <= t + 1e-9)
                        acc += r.sc.disc_at(grid_idx(r.grid, pay), p) * (-sgn * s.notional * s.fixed_rate * (pay - fb[i]));
                }
                for (std::size_t j = 0; j + 1 < lb.size(); ++j) {
                    const double st_ = lb[j], pay = lb[j + 1], yf = pay - st_;
                    if (!(pay > 1e-10 && pay <= t + 1e-9)) continue;
                    double L;
                    if (st_ < -1e-10) {
                        L = hist_rate;
                    } else {
                        const std::size_t ks = grid_idx(r.grid, st_);
                        L = (1.0 / m.zcb(std::max(st_, 0.0), pay, r.sc.x_at(ks, p), r.sc.y_at(ks, p)) - 1.0) / yf;
                    }
                    acc += r.sc.disc_at(grid_idx(r.grid, pay), p) * sgn * s.notional * (L + s.float_spread) * yf;
                }
                st.add(acc);
            }
            EXPECT_NEAR(st.mean(), v0, 4.0 * st.se()) << s.trade_id << " t=" << t << " se=" << st.se();
            EXPECT_GT(st.se(), 0.0);
        }
    }
}

// ---- spec acceptance test 4: fixings ------------------------------------------------------------

TEST(Cube, FixingsUseTheStoredPathFixingHandComputation) {
    const G2pp m(test::sample_curve(), test::typical_params());
    const SwapSpec s = make_spec("FX", "NS", 1e6, true, 0.04, 0.0, 2.0, 1, 4, 0.001);
    Portfolio pf;
    pf.add_netting_set({"NS", "CP"});
    pf.add_trade(swap_ptr(s));
    // 0.6 and 1.1 are just after the resets at 0.5 and 1.0, which are not exposure dates (the
    // fixings are captured by advance() at those non-exposure grid points).
    const auto r = run(pf, m, {0.0, 0.6, 1.1}, 64, 5);
    ASSERT_EQ(r.cube.n_dates, 3u);
    const std::size_t p = 17;
    const auto lb = bounds(0.0, 2.0, 4);
    for (std::size_t d = 1; d <= 2; ++d) {
        const double t = r.cube.dates[d];
        const std::size_t kt = r.cube.grid_index[d];
        const double x = r.sc.x_at(kt, p), y = r.sc.y_at(kt, p);
        double fl = 0.0, fl_unfixed = 0.0, fx = 0.0;
        for (std::size_t j = 0; j + 1 < lb.size(); ++j) {
            const double st = lb[j], e = lb[j + 1], yf = e - st;
            if (e <= t + 1e-10) continue;
            const double Pe = m.zcb(t, e, x, y);
            const double unfixed = s.notional * ((m.zcb(t, std::max(st, t), x, y) - Pe) + s.float_spread * yf * Pe);
            fl_unfixed += unfixed;
            if (st < t - 1e-10) { // reset in the past: coupon fixed at st on this path
                const std::size_t ks = grid_idx(r.grid, st);
                const double L = (1.0 / m.zcb(st, e, r.sc.x_at(ks, p), r.sc.y_at(ks, p)) - 1.0) / yf;
                fl += s.notional * (L + s.float_spread) * yf * Pe;
            } else {
                fl += unfixed;
            }
        }
        for (double pay : {1.0, 2.0})
            if (pay > t + 1e-10) fx += s.notional * s.fixed_rate * 1.0 * m.zcb(t, pay, x, y);
        const double want = fl - fx;
        EXPECT_NEAR(r.cube.set_row(0, d)[p], want, 1e-12 * s.notional) << "t=" << t; // rounding only
        EXPECT_GT(std::abs(fl - fl_unfixed), 1.0) << "the stored fixing must differ from the unfixed value (t=" << t << ")";
    }
}

TEST(Cube, MissingFixingForSeasonedTradeThrowsNamingTradeAndTime) {
    const G2pp m(test::sample_curve(), test::typical_params());
    Portfolio pf;
    pf.add_netting_set({"NS", "CP"});
    pf.add_trade(swap_ptr(make_spec("SEAS", "NS", 1e6, true, 0.04, -0.4, 3.1))); // alive period [-0.15, 0.1]
    try {
        (void)run(pf, m, {0.0, 1.0}, 8);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        const std::string msg = e.what();
        EXPECT_NE(msg.find("SEAS"), std::string::npos) << msg;
        EXPECT_NE(msg.find("-0.15"), std::string::npos) << msg;
    }
    // With the fixing it prices; a fixing for another trade does not help.
    FixingHistory wrong;
    wrong.add("OTHER", -0.15, 0.03);
    EXPECT_THROW((void)run(pf, m, {0.0, 1.0}, 8, 7, wrong), std::invalid_argument);
    FixingHistory ok;
    ok.add("SEAS", -0.15, 0.03);
    EXPECT_NO_THROW((void)run(pf, m, {0.0, 1.0}, 8, 7, ok));
}

TEST(Cube, ResetExactlyAtZeroNeedsNoHistory) {
    const G2pp m(test::sample_curve(), test::typical_params());
    Portfolio pf;
    pf.add_netting_set({"NS", "CP"});
    // start -0.25, maturity 3: the period [-0.25, 0] pays exactly at 0 (ex-coupon), the next resets at 0.
    pf.add_trade(swap_ptr(make_spec("Z", "NS", 1e6, true, 0.04, -0.25, 3.0)));
    EXPECT_NO_THROW((void)run(pf, m, {0.0, 1.0}, 8));
}

TEST(Cube, ResetNotOnTheGridIsDetected) {
    // A grid that lacks the reset times (not built with portfolio_grid) must not silently reuse a
    // stale fixing.
    const G2pp m(test::sample_curve(), test::typical_params());
    Portfolio pf;
    pf.add_netting_set({"NS", "CP"});
    pf.add_trade(swap_ptr(make_spec("G", "NS", 1e6, true, 0.04, 0.0, 2.0)));
    const std::vector<double> expo{0.0, 0.6};
    const auto grid = sim::build_grid(expo, {}, {});
    sim::SimConfig cfg;
    cfg.n_paths = 8;
    const auto sc = sim::G2ppSimulator(m, grid.times).simulate(cfg);
    EXPECT_THROW((void)exposure::compute_mtm_cube(pf, m, sc, grid), std::logic_error);
}

// ---- spec acceptance test 5: ex-coupon ----------------------------------------------------------

TEST(Cube, ExCouponValueJumpsByExactlyTheCashFlow) {
    const G2pp m(test::sample_curve(), test::typical_params());
    const double N = 1e6, K = 0.03;
    // Single-period swap [0, 1]: pays N (L - K) at 1, L the time-0 forward (reset at 0).
    Portfolio pf;
    pf.add_netting_set({"NS", "CP"});
    pf.add_trade(swap_ptr(make_spec("J", "NS", N, true, K, 0.0, 1.0, 1, 1)));
    const double eps = 1e-6;
    const auto r = run(pf, m, {0.0, 1.0 - eps, 1.0}, 32, 9);
    const double L = (1.0 / m.curve().df(1.0) - 1.0) / 1.0;
    const double cf = N * (L - K);
    const std::size_t kb = r.cube.grid_index[1];
    for (std::size_t p = 0; p < 32; ++p) {
        const double P = m.zcb(1.0 - eps, 1.0, r.sc.x_at(kb, p), r.sc.y_at(kb, p));
        // Just before the payment the value is the cash flow discounted over eps; at the payment it is 0.
        EXPECT_NEAR(r.cube.set_row(0, 1)[p] / P, cf, 1e-8);
        EXPECT_EQ(r.cube.set_row(0, 2)[p], 0.0); // at maturity (a grid date): worth exactly 0
        EXPECT_NEAR(r.cube.set_row(0, 1)[p] / P - r.cube.set_row(0, 2)[p], cf, 1e-8);
    }

    // Multi-period swap on a hand-made deterministic scenario set (x = y = 0), valued on its payment
    // dates: at t = 2 the coupons paid at 2 are excluded, only the period [2, 3] remains.
    Portfolio pf2;
    pf2.add_netting_set({"NS", "CP"});
    pf2.add_trade(swap_ptr(make_spec("M", "NS", N, true, K, 0.0, 3.0, 1, 1)));
    sim::ScenarioSet sc;
    sc.grid = {0.0, 1.0, 2.0, 3.0};
    sc.n_paths = 3;
    sc.x.assign(12, 0.0);
    sc.y.assign(12, 0.0);
    sc.log_disc.assign(12, 0.0);
    const std::vector<double> ex{0.0, 1.0, 2.0, 3.0};
    const auto grid = sim::build_grid(ex, {}, {});
    ASSERT_EQ(grid.times.size(), 4u);
    const auto cube = exposure::compute_mtm_cube(pf2, m, sc, grid);
    const double P23 = m.zcb(2.0, 3.0, 0.0, 0.0);
    const double P12 = m.zcb(1.0, 2.0, 0.0, 0.0), P13 = m.zcb(1.0, 3.0, 0.0, 0.0);
    // t = 2: float period [2,3] unfixed worth N (1 - P23); fixed coupon N K P23.
    EXPECT_NEAR(cube.set_row(0, 2)[0], N * (1.0 - P23) - N * K * P23, 1e-6);
    // t = 1: periods [1,2] (reset now) and [2,3] unfixed: float N (1 - P13); fixed N K (P12 + P13).
    EXPECT_NEAR(cube.set_row(0, 1)[0], N * (1.0 - P13) - N * K * (P12 + P13), 1e-6);
    EXPECT_EQ(cube.set_row(0, 3)[0], 0.0);
}

TEST(Cube, MaturityOnGridDateAndBeyond) {
    const G2pp m(test::sample_curve(), test::typical_params());
    Portfolio pf;
    pf.add_netting_set({"NS", "CP"});
    pf.add_trade(swap_ptr(make_spec("S2", "NS", 1e6, true, 0.04, 0.0, 2.0)));
    const auto r = run(pf, m, {0.0, 1.5, 2.0, 2.5}, 16);
    ASSERT_EQ(r.cube.n_dates, 4u);
    for (std::size_t p = 0; p < 16; ++p) {
        EXPECT_NE(r.cube.set_row(0, 1)[p], 0.0);
        EXPECT_EQ(r.cube.set_row(0, 2)[p], 0.0); // exactly at maturity
        EXPECT_EQ(r.cube.set_row(0, 3)[p], 0.0); // after maturity
    }
    // The grid contains the maturity itself.
    EXPECT_EQ(r.grid.times[grid_idx(r.grid, 2.0)], r.grid.times[r.cube.grid_index[2]]);
}

// ---- spec acceptance tests 7 and 8 --------------------------------------------------------------

namespace {
Portfolio mixed_portfolio() {
    Portfolio pf;
    pf.add_netting_set({"N1", "CPA"});
    pf.add_netting_set({"N2", "CPB"});
    pf.add_netting_set({"N3", "CPC"}); // stays empty
    pf.add_trade(swap_ptr(make_spec("T1", "N1", 1e6, true, 0.040, 0.0, 5.0)));
    pf.add_trade(swap_ptr(make_spec("T2", "N2", 2e6, false, 0.035, 0.5, 7.5, 2, 4, 0.0010)));
    pf.add_trade(swap_ptr(make_spec("T3", "N1", 3e6, false, 0.030, -0.3, 3.2)));
    pf.add_trade(swap_ptr(make_spec("T4", "N2", 1e6, true, 0.045, 0.0, 10.0, 1, 2)));
    pf.add_trade(swap_ptr(make_spec("T5", "N1", 5e5, true, 0.050, 1.0, 2.0, 1, 4, 0.0020)));
    return pf;
}
FixingHistory mixed_history() {
    FixingHistory h;
    h.add("T3", -0.05, 0.031); // T3: 3.2 - i/4 ... 0.2, -0.05: alive at 0 with reset -0.05
    return h;
}
} // namespace

TEST(Cube, NettingSetEqualsSumOfItsTradesExactly) {
    const G2pp m(test::sample_curve(), test::typical_params());
    const auto pf = mixed_portfolio();
    CubeOptions o;
    o.per_trade = true;
    std::vector<double> expo;
    for (int j = 0; j <= 40; ++j) expo.push_back(0.25 * j);
    const auto r = run(pf, m, expo, 300, 11, mixed_history(), o);
    ASSERT_EQ(r.cube.n_sets, 3u);
    ASSERT_EQ(r.cube.n_trades, 5u);
    for (std::size_t d = 0; d < r.cube.n_dates; ++d) {
        for (std::size_t s = 0; s < 3; ++s) {
            const auto row = r.cube.set_row(s, d);
            for (std::size_t p = 0; p < r.cube.n_paths; ++p) {
                double sum = 0.0; // same order as the pricer: portfolio order, starting from 0
                for (std::size_t i = 0; i < 5; ++i)
                    if (pf.netting_set_of(i) == s) sum += r.cube.trade_row(i, d)[p];
                EXPECT_EQ(row[p], sum) << "set " << s << " date " << d << " path " << p;
            }
        }
    }
    // The empty netting set is all zeros and the cube is not trivially zero.
    for (std::size_t d = 0; d < r.cube.n_dates; ++d)
        for (double v : r.cube.set_row(2, d)) EXPECT_EQ(v, 0.0);
    double mx = 0.0;
    for (double v : r.cube.data) mx = std::max(mx, std::abs(v));
    EXPECT_GT(mx, 1e4);
}

TEST(Cube, ThreadCountDoesNotChangeTheCube) {
    const G2pp m(test::sample_curve(), test::typical_params());
    const auto pf = mixed_portfolio();
    std::vector<double> expo;
    for (int j = 0; j <= 40; ++j) expo.push_back(0.25 * j);
    CubeOptions o1, o4, od;
    o1.n_threads = 1;
    o4.n_threads = 4;
    o1.per_trade = o4.per_trade = od.per_trade = true;
    // 700 paths: six blocks of 128 paths with a ragged last one.
    const auto grid = exposure::portfolio_grid(pf, expo);
    sim::SimConfig cfg;
    cfg.n_paths = 700;
    cfg.seed = 21;
    const auto sc = sim::G2ppSimulator(m, grid.times).simulate(cfg);
    const auto h = mixed_history();
    const auto c1 = exposure::compute_mtm_cube(pf, m, sc, grid, h, o1);
    const auto c4 = exposure::compute_mtm_cube(pf, m, sc, grid, h, o4);
    const auto cd = exposure::compute_mtm_cube(pf, m, sc, grid, h, od);
    ASSERT_EQ(c1.data.size(), c4.data.size());
    EXPECT_TRUE(std::equal(c1.data.begin(), c1.data.end(), c4.data.begin())); // bit-identical (== on doubles)
    EXPECT_TRUE(std::equal(c1.data.begin(), c1.data.end(), cd.data.begin()));
    EXPECT_TRUE(std::equal(c1.trade_data.begin(), c1.trade_data.end(), c4.trade_data.begin()));
    EXPECT_TRUE(std::equal(c1.trade_data.begin(), c1.trade_data.end(), cd.trade_data.begin()));
}

// ---- portfolio and input checks -----------------------------------------------------------------

TEST(Cube, PortfolioValidation) {
    Portfolio pf;
    EXPECT_THROW(pf.add_netting_set({"", "CP"}), std::invalid_argument);
    pf.add_netting_set({"NS", "CP"});
    EXPECT_THROW(pf.add_netting_set({"NS", "CP2"}), std::invalid_argument);
    pf.add_trade(swap_ptr(make_spec("T", "NS", 1.0, true, 0.04, 0.0, 2.0)));
    EXPECT_THROW(pf.add_trade(swap_ptr(make_spec("T", "NS", 1.0, true, 0.04, 0.0, 2.0))), std::invalid_argument);
    EXPECT_THROW(pf.add_trade(swap_ptr(make_spec("U", "NOPE", 1.0, true, 0.04, 0.0, 2.0))), std::invalid_argument);
    EXPECT_THROW(pf.add_trade(nullptr), std::invalid_argument);
    EXPECT_THROW(InterestRateSwap(make_spec("V", "NS", 0.0, true, 0.04, 0.0, 2.0)), std::invalid_argument);
    EXPECT_THROW(InterestRateSwap(make_spec("V", "NS", 1.0, true, 0.04, 2.0, 2.0)), std::invalid_argument);
    EXPECT_THROW(InterestRateSwap(make_spec("V", "NS", 1.0, true, 0.04, -3.0, -1.0)), std::invalid_argument);
    EXPECT_NEAR(pf.last_date(), 2.0, 0.0);

    // Scenario grid that does not match the SimGrid.
    const G2pp m(test::sample_curve(), test::typical_params());
    const auto grid = exposure::portfolio_grid(pf, std::vector<double>{0.0, 1.0, 2.0});
    sim::ScenarioSet sc;
    sc.grid = {0.0, 1.0};
    sc.n_paths = 1;
    sc.x.assign(2, 0.0);
    sc.y.assign(2, 0.0);
    sc.log_disc.assign(2, 0.0);
    EXPECT_THROW((void)exposure::compute_mtm_cube(pf, m, sc, grid), std::invalid_argument);
}

TEST(Cube, PortfolioGridContainsResetsAndDefaultDates) {
    Portfolio pf;
    pf.add_netting_set({"NS", "CP"});
    pf.add_trade(swap_ptr(make_spec("T", "NS", 1.0, true, 0.04, 0.0, 3.0, 1, 4)));
    const auto g = exposure::portfolio_grid(pf);
    EXPECT_EQ(g.times.front(), 0.0);
    EXPECT_NEAR(g.times.back(), 3.0, 1e-12);
    EXPECT_EQ(g.is_exposure[0], 1); // default dates include 0
    // Every float reset 0.25 ... 2.75 is a grid point.
    for (int i = 1; i < 12; ++i) {
        const double t = 0.25 * i;
        bool found = false;
        for (double x : g.times) found = found || std::abs(x - t) < 1e-9;
        EXPECT_TRUE(found) << t;
    }
}

// ---- ZCB coefficient cache scaling -------------------------------------------------------------------

TEST(Cube, CoefficientMemoryDoesNotGrowQuadraticallyWithNonAlignedTrades) {
    // Every float reset is a grid point, so non-aligned maturities make the grid grow with the trade
    // count; the coefficient cache must not be (grid points) x (cash-flow times). 300 swaps give
    // ~20k grid points and ~25k cash-flow times (a dense table would be ~12 GB).
    const G2pp m(test::sample_curve(), test::typical_params());
    std::mt19937_64 rng(2024);
    std::uniform_real_distribution<double> U(2.0, 30.0);
    Portfolio pf;
    for (int s = 0; s < 3; ++s) pf.add_netting_set({"NS" + std::to_string(s), "CP"});
    for (int i = 0; i < 300; ++i)
        pf.add_trade(swap_ptr(make_spec("T" + std::to_string(i), "NS" + std::to_string(i % 3), 1e6, i % 2 == 0, 0.035, 0.0,
                                        U(rng), 1, 4)));
    const auto t0 = std::chrono::steady_clock::now();
    const std::vector<double> expo{0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0};
    const auto grid = exposure::portfolio_grid(pf, expo);
    sim::SimConfig cfg;
    cfg.n_paths = 64;
    const auto sc = sim::G2ppSimulator(m, grid.times).simulate(cfg);
    MtmCube cube;
    ASSERT_NO_THROW(cube = exposure::compute_mtm_cube(pf, m, sc, grid, {}, {}));
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    EXPECT_GT(grid.size(), 15000u);
    EXPECT_LT(secs, 3.0);

    std::vector<double> cf;
    std::vector<trade::ZcbRequest> req;
    for (const auto& t : pf.trades()) {
        t->zcb_times(cf);
        t->zcb_requests(req);
    }
    const trade::PricingContext ctx(m, sc, {}, cf, grid.is_exposure, req);
    EXPECT_LT(ctx.coefficient_bytes(), 50u * 1000 * 1000);
    EXPECT_GT(ctx.n_cashflow_times(), 15000u);
    // the dates produced values (the portfolio is not trivially zero)
    double s1 = 0.0;
    for (double v : cube.data) s1 += std::abs(v);
    EXPECT_GT(s1, 0.0);
}

TEST(Cube, UndeclaredCoefficientRequestThrowsAndDeclaredOnesMatchTheDenseTable) {
    const G2pp m(test::sample_curve(), test::typical_params());
    Portfolio pf;
    pf.add_netting_set({"NS", "CP"});
    pf.add_trade(swap_ptr(make_spec("A", "NS", 1e6, true, 0.03, 0.0, 3.3)));
    pf.add_trade(swap_ptr(make_spec("B", "NS", 1e6, false, 0.03, 0.0, 4.71)));
    const auto grid = exposure::portfolio_grid(pf, std::vector<double>{0.0, 1.0, 2.0});
    sim::SimConfig cfg;
    cfg.n_paths = 16;
    const auto sc = sim::G2ppSimulator(m, grid.times).simulate(cfg);
    std::vector<double> cf;
    std::vector<trade::ZcbRequest> req;
    for (const auto& t : pf.trades()) {
        t->zcb_times(cf);
        t->zcb_requests(req);
    }
    const trade::PricingContext dense(m, sc, {}, cf);
    const trade::PricingContext sparse(m, sc, {}, cf, grid.is_exposure, req);
    EXPECT_LT(sparse.coefficient_bytes(), dense.coefficient_bytes());
    auto same = [](const model::ZcbCoeffs& a, const model::ZcbCoeffs& b) {
        return a.log_A == b.log_A && a.Ba == b.Ba && a.Bb == b.Bb;
    };
    int n_checked = 0;
    for (const auto& r : req) {
        const std::size_t k = grid_idx(grid, r.t);
        EXPECT_TRUE(same(sparse.zcb(k, sparse.time_id(r.T)), dense.zcb(k, dense.time_id(r.T)))) << r.t << " " << r.T;
        ++n_checked;
    }
    EXPECT_GT(n_checked, 0);
    for (std::size_t k = 0; k < grid.size(); ++k) {
        if (!grid.is_exposure[k]) continue;
        for (std::size_t id = 0; id < sparse.n_cashflow_times(); ++id) {
            if (sparse.cashflow_time(id) < grid.times[k] - 1e-10) continue;
            ASSERT_TRUE(same(sparse.zcb(k, id), dense.zcb(k, id))) << k << " " << id;
        }
    }
    // A non-exposure grid point (a reset) with a pair nobody declared: the last cash-flow time.
    std::size_t kr = 0;
    while (kr < grid.size() && (grid.is_exposure[kr] || grid.times[kr] < 0.2)) ++kr;
    ASSERT_LT(kr, grid.size());
    const std::size_t last = sparse.n_cashflow_times() - 1;
    EXPECT_THROW((void)sparse.zcb(kr, last), std::logic_error);
    try {
        (void)sparse.zcb(kr, last);
        FAIL() << "expected std::logic_error";
    } catch (const std::logic_error& e) {
        EXPECT_NE(std::string(e.what()).find(std::to_string(grid.times[kr])), std::string::npos) << e.what();
    }
    // A maturity before the date is not stored either, even at an exposure date.
    std::size_t ke = grid.size() - 1;
    while (ke > 0 && !grid.is_exposure[ke]) --ke;
    EXPECT_THROW((void)sparse.zcb(ke, 0), std::logic_error);
    // A request whose T is not a registered cash-flow time throws at construction.
    std::vector<trade::ZcbRequest> bad{{grid.times[kr], 1.2345678}};
    EXPECT_THROW(trade::PricingContext(m, sc, {}, cf, grid.is_exposure, bad), std::logic_error);
}
