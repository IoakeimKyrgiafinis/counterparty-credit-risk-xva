#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/trade/european_swaption.hpp"
#include "ccr/trade/interest_rate_swap.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>

using namespace ccr;
using exposure::CubeOptions;
using exposure::Portfolio;
using model::G2pp;
using trade::EuropeanSwaption;
using trade::InterestRateSwap;
using trade::SwapSpec;

namespace {

SwapSpec swap_spec(const std::string& id, bool payer, double K, double start, double mat, double N = 1e6, int ffreq = 1,
                   int lfreq = 4, double spread = 0.0) {
    SwapSpec s;
    s.trade_id = id;
    s.netting_set_id = "NS";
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

std::shared_ptr<EuropeanSwaption> make_swaption(const std::string& id, const std::string& ns, bool payer, bool is_long,
                                                double K, double expiry, double mat, double N = 1e6) {
    return std::make_shared<EuropeanSwaption>(id, ns, InterestRateSwap(swap_spec("U" + id, payer, K, expiry, mat, N)),
                                              expiry, is_long);
}

struct Run {
    sim::SimGrid grid;
    sim::ScenarioSet sc;
    exposure::MtmCube cube;
};

Run run(const Portfolio& pf, const G2pp& m, const std::vector<double>& expo, std::size_t n_paths, std::uint64_t seed = 11,
        const CubeOptions& o = {}) {
    Run r;
    r.grid = exposure::portfolio_grid(pf, expo);
    sim::SimConfig cfg;
    cfg.n_paths = n_paths;
    cfg.seed = seed;
    r.sc = sim::G2ppSimulator(m, r.grid.times).simulate(cfg);
    r.cube = exposure::compute_mtm_cube(pf, m, r.sc, r.grid, {}, o);
    return r;
}

std::size_t grid_idx(const sim::SimGrid& g, double t) {
    for (std::size_t k = 0; k < g.times.size(); ++k)
        if (std::abs(g.times[k] - t) < 1e-9) return k;
    ADD_FAILURE() << "time " << t << " is not a grid point";
    return 0;
}

std::size_t cube_idx(const exposure::MtmCube& c, double t) {
    for (std::size_t d = 0; d < c.dates.size(); ++d)
        if (std::abs(c.dates[d] - t) < 1e-9) return d;
    ADD_FAILURE() << "time " << t << " is not an exposure date";
    return 0;
}

double atm_strike(const G2pp& m, double expiry, double mat) {
    return m.forward_swap_rate(model::SwaptionSpec::regular(expiry, mat - expiry, 0.0, true, 1));
}

} // namespace

// ---- validation -----------------------------------------------------------------------------------

TEST(Swaption, ValidationThrowsNamingTheInput) {
    auto expect_throw = [](auto&& make, const std::string& needle) {
        try {
            make();
            FAIL() << "expected std::invalid_argument containing '" << needle << "'";
        } catch (const std::invalid_argument& e) {
            EXPECT_NE(std::string(e.what()).find(needle), std::string::npos) << e.what();
        }
    };
    auto sw = [](const SwapSpec& s, double expiry, const std::string& id = "S", const std::string& ns = "NS") {
        return EuropeanSwaption(id, ns, InterestRateSwap(s), expiry, true);
    };
    EXPECT_NO_THROW(sw(swap_spec("U", true, 0.03, 1.0, 5.0), 1.0));
    expect_throw([&] { sw(swap_spec("U", true, 0.03, 0.5, 5.0), 1.0); }, "start at the expiry");     // swap starts before expiry
    expect_throw([&] { sw(swap_spec("U", true, 0.03, 1.5, 5.0), 1.0); }, "start at the expiry");     // swap starts after expiry
    expect_throw([&] { sw(swap_spec("U", true, 0.03, 1.0, 5.0, 1e6, 1, 4, 0.001), 1.0); }, "float_spread");
    expect_throw([&] { sw(swap_spec("U", true, -0.01, 1.0, 5.0), 1.0); }, "fixed_rate");
    expect_throw([&] { sw(swap_spec("U", true, 0.03, 0.0, 5.0), 0.0); }, "expiry");                    // expiry == 0
    expect_throw([&] { sw(swap_spec("U", true, 0.03, -0.5, 5.0), -0.5); }, "expiry");                  // seasoned
    expect_throw([&] { sw(swap_spec("U", true, 0.03, 1.0, 5.0), std::nan("")); }, "expiry");
    expect_throw([&] { sw(swap_spec("U", true, 0.03, 1.0, 5.0), 1.0, ""); }, "trade_id");
    expect_throw([&] { sw(swap_spec("U", true, 0.03, 1.0, 5.0), 1.0, "S", ""); }, "netting_set_id");
    EXPECT_NO_THROW(sw(swap_spec("U", false, 0.0, 1.0, 5.0), 1.0)); // zero strike is allowed
}

TEST(Swaption, ExpiryAndUnderlyingResetsAreGridPoints) {
    const G2pp m(test::sample_curve(), test::typical_params());
    Portfolio pf;
    pf.add_netting_set({"NS", "CP"});
    pf.add_trade(make_swaption("S", "NS", true, true, 0.03, 0.9, 2.0));
    const auto grid = exposure::portfolio_grid(pf, std::vector<double>{0.0, 0.5, 3.0});
    (void)grid_idx(grid, 0.9);
    (void)grid_idx(grid, 1.25); // a reset of the underlying (backward schedule, front stub [0.9, 1.0])
    EXPECT_EQ(pf.trades()[0]->last_date(), 2.0);
}

// ---- interpolation table ----------------------------------------------------------------------------

TEST(Swaption, TableMatchesDirectFormula) {
    // The 1e-5 * notional accuracy of the pre-expiry (x, y) table, measured against the direct
    // formula (default quad_tol 1e-11, i.e. independent of the 1e-9 used for the nodes) at 400
    // random points of each table's box (uniform in the scaled coordinates, corners included).
    const G2pp m(test::sample_curve(), test::typical_params());
    const double expiry = 1.0, mat = 6.0, N = 1e6;
    const double K = atm_strike(m, expiry, mat);
    for (bool payer : {true, false}) {
        const auto sw = make_swaption("S", "NS", payer, true, K, expiry, mat, N);
        Portfolio pf;
        pf.add_netting_set({"NS", "CP"});
        pf.add_trade(sw);
        const std::vector<double> expo{0.0, 0.25, 0.5, 0.75, 0.9, 0.97, 1.0, 3.0};
        const auto r = run(pf, m, expo, 5000, 3);
        std::vector<double> cf;
        sw->zcb_times(cf);
        const trade::FixingHistory hist;
        const trade::PricingContext ctx(m, r.sc, hist, cf);
        const auto prep = sw->prepare(ctx, r.grid.is_exposure);
        const auto* tabs = static_cast<const EuropeanSwaption::Tables*>(prep.get());
        ASSERT_NE(tabs, nullptr);
        ASSERT_EQ(tabs->by_date.size(), r.grid.size());

        std::mt19937_64 rng(5);
        std::uniform_real_distribution<double> U(-1.0, 1.0);
        int n_tables = 0, n_direct = 0;
        for (double t : {0.0, 0.25, 0.5, 0.75, 0.9, 0.97}) {
            const std::size_t k = grid_idx(r.grid, t);
            const auto& dt = tabs->by_date[k];
            ASSERT_TRUE(dt.valid) << t;
            // the box holds every simulated path, with the 1% padding
            const double* xr = ctx.x(k);
            const double* yr = ctx.y(k);
            for (std::size_t p = 0; p < r.sc.n_paths; ++p) {
                EXPECT_LE(std::abs(xr[p] - dt.xmid), dt.xhalf);
                EXPECT_LE(std::abs(yr[p] - dt.ymid), dt.yhalf);
            }
            if (dt.direct) {
                ++n_direct;
                std::printf("  swaption %s t=%.2f: direct evaluation (no table within %.0e)\n", payer ? "payer" : "receiver", t,
                            EuropeanSwaption::kBuildCheckTol);
                continue;
            }
            ++n_tables;
            double worst = 0.0;
            for (int i = 0; i < 400; ++i) {
                const double sx = i < 4 ? ((i & 1) ? 1.0 : -1.0) : U(rng), sy = i < 4 ? ((i & 2) ? 1.0 : -1.0) : U(rng);
                const double x = dt.xmid + dt.xhalf * sx, y = dt.ymid + dt.yhalf * sy;
                const double direct = m.swaption(t, x, y, model::SwaptionSpec{expiry, sw->swaption_spec().pay_times,
                                                                              sw->swaption_spec().accruals, K, payer, 1.0});
                worst = std::max(worst, std::abs(dt.eval(x, y) - direct));
            }
            std::printf("  swaption %s t=%.2f: n=%d nodes^2=%d build-time %.3f s check-error %.2e measured max error %.2e (bound %.0e)\n",
                        payer ? "payer" : "receiver", t, dt.n, dt.n * dt.n, dt.build_seconds, dt.max_check_error, worst,
                        EuropeanSwaption::kTableTol);
            EXPECT_LE(worst * N, EuropeanSwaption::kTableTol * N) << "t=" << t;
        }
        EXPECT_GE(n_tables, 4); // a table (not the fallback) is used well before the expiry
        // The dates the check cannot satisfy are priced directly and exactly.
        EXPECT_EQ(n_tables + n_direct, 6);
    }
}

// ---- spec acceptance test 3 ---------------------------------------------------------------------------

TEST(Swaption, MartingalePreAndPostExpiryAndShortIsMinusLong) {
    // Pre-expiry: E[D(0,t) V(t)] = G2pp::swaption at 0 (4 s.e.). At and after the expiry:
    //   E[D(0,t) V(t) + sum_{expiry < tau <= t} D(0,tau) CF(tau)] = the same price (4 s.e.),
    // where CF = the underlying swap's cash flows on the paths that exercised (S(expiry) > 0, computed
    // here independently from the ZCB formula), all payment times being grid points. s.e. from the iid
    // path sample, seed fixed. The checks at different dates share the same paths, so they are strongly
    // correlated (a path sample with an unlucky mean shifts all of them: seed 17 gives z ~ 3-4 for the
    // receiver at every date, seeds 19, 31, 41, 53 give |z| < 2.2 throughout).
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const double N = 1e6, expiry = 1.0, mat = 4.0;
    const double K = atm_strike(m, expiry, mat);
    Portfolio pf;
    pf.add_netting_set({"PL", "CP"});
    pf.add_netting_set({"PS", "CP"});
    pf.add_netting_set({"RL", "CP"});
    const auto payer_long = make_swaption("PL", "PL", true, true, K, expiry, mat, N);
    const auto payer_short = make_swaption("PS", "PS", true, false, K, expiry, mat, N);
    const auto recv_long = make_swaption("RL", "RL", false, true, K, expiry, mat, N);
    pf.add_trade(payer_long);
    pf.add_trade(payer_short);
    pf.add_trade(recv_long);
    const std::size_t n_paths = 20000;
    const auto r = run(pf, m, {0.0, 0.3, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0}, n_paths, 19);

    for (bool payer : {true, false}) {
        const auto& sw = payer ? payer_long : recv_long;
        const std::size_t si = payer ? 0 : 2;
        const double price = m.swaption(sw->swaption_spec());
        ASSERT_GT(price, 1e3);
        const double sgn = payer ? 1.0 : -1.0;
        const auto fb = std::vector<double>{1.0, 2.0, 3.0, 4.0};
        // pre-expiry
        {
            const std::size_t d0 = cube_idx(r.cube, 0.0);
            for (double v : r.cube.set_row(si, d0)) EXPECT_NEAR(v, price, 1e-8 * N); // deterministic at t = 0
        }
        for (double t : {0.3, 0.6, 0.8}) {
            const std::size_t kt = grid_idx(r.grid, t), d = cube_idx(r.cube, t);
            const auto row = r.cube.set_row(si, d);
            test::Stats st;
            for (std::size_t p = 0; p < n_paths; ++p) {
                EXPECT_GE(row[p], 0.0);
                st.add(r.sc.disc_at(kt, p) * row[p]);
            }
            EXPECT_NEAR(st.mean(), price, 4.0 * st.se()) << (payer ? "payer" : "receiver") << " t=" << t << " se=" << st.se();
            EXPECT_GT(st.se(), 0.0);
        }
        // at and after the expiry
        const std::size_t ke = grid_idx(r.grid, expiry);
        std::vector<char> exercised(n_paths);
        for (std::size_t p = 0; p < n_paths; ++p) {
            double sum = 0.0;
            for (std::size_t i = 1; i < fb.size(); ++i)
                sum += (K * 1.0 + (i + 1 == fb.size() ? 1.0 : 0.0)) * m.zcb(expiry, fb[i], r.sc.x_at(ke, p), r.sc.y_at(ke, p));
            // fixed leg pays at 2, 3, 4 (annual): c_i = K, K, 1 + K
            const double S = sgn * N * (1.0 - sum);
            exercised[p] = S > 0.0 ? 1 : 0;
            if (std::abs(r.cube.set_row(si, cube_idx(r.cube, expiry))[p] - std::max(S, 0.0)) > 1e-9 * N)
                ADD_FAILURE() << "V(expiry) != max(S, 0) on path " << p;
        }
        for (double t : {1.0, 1.5, 2.0, 3.0}) {
            const std::size_t kt = grid_idx(r.grid, t), d = cube_idx(r.cube, t);
            const auto row = r.cube.set_row(si, d);
            test::Stats st;
            for (std::size_t p = 0; p < n_paths; ++p) {
                double acc = r.sc.disc_at(kt, p) * row[p];
                if (!exercised[p]) {
                    EXPECT_EQ(row[p], 0.0) << "dead path " << p << " t=" << t;
                } else {
                    for (std::size_t i = 1; i < fb.size(); ++i)
                        if (fb[i] <= t + 1e-9)
                            acc += r.sc.disc_at(grid_idx(r.grid, fb[i]), p) * (-sgn * N * K * 1.0);
                    for (int j = 0; j < 12; ++j) { // quarterly float periods [1 + j/4, 1.25 + j/4]
                        const double s0 = expiry + 0.25 * j, e0 = s0 + 0.25;
                        if (e0 > t + 1e-9) continue;
                        const std::size_t ks = grid_idx(r.grid, s0);
                        const double L = (1.0 / m.zcb(s0, e0, r.sc.x_at(ks, p), r.sc.y_at(ks, p)) - 1.0) / 0.25;
                        acc += r.sc.disc_at(grid_idx(r.grid, e0), p) * sgn * N * L * 0.25;
                    }
                }
                st.add(acc);
            }
            EXPECT_NEAR(st.mean(), price, 4.0 * st.se()) << (payer ? "payer" : "receiver") << " t=" << t << " se=" << st.se();
        }
    }

    // short = -long, exactly, on every date and path
    for (std::size_t d = 0; d < r.cube.n_dates; ++d) {
        const auto l = r.cube.set_row(0, d), s = r.cube.set_row(1, d);
        for (std::size_t p = 0; p < n_paths; ++p) ASSERT_EQ(s[p], -l[p]) << "date " << r.cube.dates[d] << " path " << p;
    }
}

// ---- determinism --------------------------------------------------------------------------------------

TEST(Swaption, PortfolioOfSwapsAndSwaptionsIsThreadCountIndependent) {
    const G2pp m(test::sample_curve(), test::typical_params());
    Portfolio pf;
    pf.add_netting_set({"A", "CP1"});
    pf.add_netting_set({"B", "CP2"});
    auto w1 = swap_spec("W1", true, 0.035, 0.0, 6.0);
    w1.netting_set_id = "A";
    auto w2 = swap_spec("W2", false, 0.03, 0.5, 4.0, 2e6, 2, 4);
    w2.netting_set_id = "B";
    pf.add_trade(std::make_shared<InterestRateSwap>(w1));
    pf.add_trade(std::make_shared<InterestRateSwap>(w2));
    pf.add_trade(make_swaption("X1", "A", true, true, 0.035, 0.75, 5.0));
    pf.add_trade(make_swaption("X2", "A", false, false, 0.03, 2.0, 7.0, 3e6));
    pf.add_trade(make_swaption("X3", "B", true, false, 0.04, 0.4, 3.0, 5e5)); // expiry not on the default dates
    pf.add_trade(make_swaption("X4", "B", false, true, 0.02, 1.0, 2.0));
    const std::vector<double> expo{0.0, 0.1, 0.25, 0.4, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0};
    CubeOptions o1, o4;
    o1.n_threads = 1;
    o1.per_trade = true;
    o4.n_threads = 4;
    o4.per_trade = true;
    const auto grid = exposure::portfolio_grid(pf, expo);
    sim::SimConfig cfg;
    cfg.n_paths = 700; // 5 blocks of 128 paths, a ragged last block
    cfg.seed = 23;
    const auto sc = sim::G2ppSimulator(m, grid.times).simulate(cfg);
    const auto c1 = exposure::compute_mtm_cube(pf, m, sc, grid, {}, o1);
    const auto c4 = exposure::compute_mtm_cube(pf, m, sc, grid, {}, o4);
    ASSERT_EQ(c1.data.size(), c4.data.size());
    EXPECT_TRUE(c1.data == c4.data);
    EXPECT_TRUE(c1.trade_data == c4.trade_data);
    // netting-set row = sum of its trades' rows, exactly (swaptions included)
    for (std::size_t d = 0; d < c1.n_dates; ++d)
        for (std::size_t p = 0; p < c1.n_paths; ++p) {
            double a = 0.0, b = 0.0;
            for (std::size_t i : {0u, 2u, 3u}) a += c1.trade_row(i, d)[p];
            for (std::size_t i : {1u, 4u, 5u}) b += c1.trade_row(i, d)[p];
            ASSERT_EQ(c1.set_row(0, d)[p], a);
            ASSERT_EQ(c1.set_row(1, d)[p], b);
        }
    // a swaption is not trivially zero
    double mx = 0.0;
    for (double v : c1.trade_row(2, 3)) mx = std::max(mx, std::abs(v));
    EXPECT_GT(mx, 1e3);
}
