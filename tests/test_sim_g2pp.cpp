#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstring>
#include <stdexcept>

using namespace ccr;
using model::G2pp;
using sim::G2ppSimulator;
using sim::SimConfig;

namespace {
std::vector<double> regular_grid(double horizon, int n) {
    std::vector<double> g{0.0};
    for (int k = 1; k <= n; ++k) g.push_back(horizon * k / n);
    return g;
}
// I(t) recovered from the path discount factor: ln D = ln P(0,t) - V(0,t)/2 - I(t).
double I_at(const G2pp& m, const sim::ScenarioSet& sc, std::size_t k, std::size_t p) {
    const double t = sc.grid[k];
    return m.curve().log_df(t) - 0.5 * m.V(0.0, t) - sc.log_disc[sc.index(k, p)];
}
} // namespace

TEST(Simulator, DiscountFactorIsMartingaleTo30y) {
    // Spec 3: mean of D(0, t_k) over 50k paths equals P(0, t_k) within 4 s.e. at every date.
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const G2ppSimulator simr(m, regular_grid(30.0, 120)); // quarterly to 30y
    SimConfig cfg;
    cfg.n_paths = 50000;
    cfg.seed = 11;
    const auto sc = simr.simulate(cfg);
    for (std::size_t k = 1; k < sc.n_dates(); ++k) {
        test::Stats st;
        for (std::size_t p = 0; p < sc.n_paths; ++p) st.add(sc.disc_at(k, p));
        // 4 s.e. per date (120 correlated dates; family-wise false-alarm rate < 1% for a correct model).
        EXPECT_NEAR(st.mean(), curve.df(sc.grid[k]), 4.0 * st.se()) << "t = " << sc.grid[k];
    }
}

TEST(Simulator, MartingaleWithTinyMeanReversion) {
    // Reviewer repro: with b = 1e-16 the exact-transition covariance (g2_C / g2_E) was wrong and
    // the martingale test failed by 13 s.e. at t = 20. Check b = 1e-16 and b = 1e-12 to 30y.
    const auto curve = test::sample_curve();
    for (double b : {1e-16, 1e-12}) {
        const G2pp m(curve, {0.3, b, 0.01, 0.008, -0.7});
        const G2ppSimulator simr(m, regular_grid(30.0, 60));
        SimConfig cfg;
        cfg.n_paths = 50000;
        cfg.seed = 17;
        const auto sc = simr.simulate(cfg);
        for (std::size_t k = 1; k < sc.n_dates(); ++k) {
            test::Stats st;
            for (std::size_t p = 0; p < sc.n_paths; ++p) st.add(sc.disc_at(k, p));
            EXPECT_NEAR(st.mean(), curve.df(sc.grid[k]), 4.0 * st.se()) << "b " << b << " t " << sc.grid[k]; // 4 s.e.
        }
        // Var I(t) = V(0,t) (4 s.e. of a Gaussian sample variance) at 20y.
        const std::size_t k = 40;
        test::Stats si;
        for (std::size_t p = 0; p < sc.n_paths; ++p)
            si.add(m.curve().log_df(sc.grid[k]) - 0.5 * m.V(0.0, sc.grid[k]) - sc.log_disc[sc.index(k, p)]);
        const double v = m.V(0.0, sc.grid[k]);
        EXPECT_NEAR(si.var(), v, 4.0 * v * std::sqrt(2.0 / (cfg.n_paths - 1.0)));
    }
}

TEST(Simulator, DiscountedFutureBondIsMartingale) {
    // E[D(0,t) P(t,T | x_t, y_t)] = P(0,T).
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const G2ppSimulator simr(m, {0.0, 1.0, 5.0, 10.0});
    SimConfig cfg;
    cfg.n_paths = 50000;
    cfg.seed = 12;
    const auto sc = simr.simulate(cfg);
    for (std::size_t k = 1; k < sc.n_dates(); ++k) {
        for (double dT : {0.5, 3.0, 20.0}) {
            const double T = sc.grid[k] + dT;
            const auto zc = m.zcb_coeffs(sc.grid[k], T);
            test::Stats st;
            for (std::size_t p = 0; p < sc.n_paths; ++p) st.add(sc.disc_at(k, p) * zc(sc.x_at(k, p), sc.y_at(k, p)));
            EXPECT_NEAR(st.mean(), curve.df(T), 4.0 * st.se()) << sc.grid[k] << " -> " << T; // 4 s.e.
        }
    }
}

TEST(Simulator, MomentsMatchClosedForms) {
    // Spec 4: Var I(t) = V(0,t); Var x = sigma^2 B(2a,t); Var y = eta^2 B(2b,t);
    // Cov(x,y) = rho sigma eta B(a+b,t); E x = E y = E I = 0 (risk-neutral, x(0) = y(0) = 0).
    const auto p = test::typical_params();
    const G2pp m(test::sample_curve(), p);
    const G2ppSimulator simr(m, regular_grid(20.0, 80));
    SimConfig cfg;
    cfg.n_paths = 50000;
    cfg.seed = 13;
    const auto sc = simr.simulate(cfg);
    const double n = static_cast<double>(sc.n_paths);
    for (std::size_t k : {4u, 20u, 40u, 80u}) {
        const double t = sc.grid[k];
        test::Stats sx, sy, si;
        double cxy = 0.0;
        for (std::size_t q = 0; q < sc.n_paths; ++q) {
            const double x = sc.x_at(k, q), y = sc.y_at(k, q), I = I_at(m, sc, k, q);
            sx.add(x);
            sy.add(y);
            si.add(I);
            cxy += x * y;
        }
        cxy = cxy / n - sx.mean() * sy.mean();
        const double vx = p.sigma * p.sigma * model::B(2 * p.a, t);
        const double vy = p.eta * p.eta * model::B(2 * p.b, t);
        const double vi = m.V(0.0, t);
        const double c = p.rho * p.sigma * p.eta * model::B(p.a + p.b, t);
        // Gaussian sample variance has s.e. v sqrt(2/(n-1)); sample covariance s.e.
        // sqrt((vx vy + c^2)/n); means have s.e. sqrt(v/n). All at 4 s.e.
        EXPECT_NEAR(sx.var(), vx, 4.0 * vx * std::sqrt(2.0 / (n - 1))) << t;
        EXPECT_NEAR(sy.var(), vy, 4.0 * vy * std::sqrt(2.0 / (n - 1))) << t;
        EXPECT_NEAR(si.var(), vi, 4.0 * vi * std::sqrt(2.0 / (n - 1))) << t;
        EXPECT_NEAR(cxy, c, 4.0 * std::sqrt((vx * vy + c * c) / n)) << t;
        EXPECT_NEAR(sx.mean(), 0.0, 4.0 * std::sqrt(vx / n)) << t;
        EXPECT_NEAR(sy.mean(), 0.0, 4.0 * std::sqrt(vy / n)) << t;
        EXPECT_NEAR(si.mean(), 0.0, 4.0 * std::sqrt(vi / n)) << t;
    }
}

TEST(Simulator, StepCovarianceIsPositiveDefiniteAndMatchesV) {
    const auto p = test::typical_params();
    const G2pp m(test::sample_curve(), p);
    for (double dt : {1.0 / 365, 0.25, 5.0}) {
        const auto c = G2ppSimulator::step_covariance(p, dt);
        EXPECT_NEAR(c[8], m.V(2.0, 2.0 + dt), 1e-16); // Var dI = V(s, t) (same formula, rounding)
        // Leading minors positive.
        EXPECT_GT(c[0], 0.0);
        EXPECT_GT(c[0] * c[4] - c[1] * c[1], 0.0);
        const double det = c[0] * (c[4] * c[8] - c[5] * c[7]) - c[1] * (c[3] * c[8] - c[5] * c[6]) +
                           c[2] * (c[3] * c[7] - c[4] * c[6]);
        EXPECT_GT(det, 0.0) << dt;
    }
}

TEST(Simulator, CoarseAndFineGridsGiveSameDistribution) {
    // Spec 4: exact transitions -> the law at a common date does not depend on the grid.
    // Compare a single 7y step with 84 monthly steps (independent seeds): means, variances and
    // x-I covariance of (x, y, I) at 7y, and E[D], within 4 combined s.e.
    const auto p = test::typical_params();
    const G2pp m(test::sample_curve(), p);
    const G2ppSimulator coarse(m, {0.0, 7.0}), fine(m, regular_grid(7.0, 84));
    SimConfig cfg;
    cfg.n_paths = 40000;
    cfg.seed = 21;
    const auto a = coarse.simulate(cfg);
    cfg.seed = 22;
    const auto b = fine.simulate(cfg);
    const std::size_t ka = 1, kb = 84;
    auto collect = [&](const sim::ScenarioSet& sc, std::size_t k, int what) {
        test::Stats st;
        for (std::size_t q = 0; q < sc.n_paths; ++q) {
            const double x = sc.x_at(k, q), y = sc.y_at(k, q), I = I_at(m, sc, k, q);
            const double v[] = {x, y, I, x * x, y * y, I * I, x * I, y * I, sc.disc_at(k, q)};
            st.add(v[what]);
        }
        return st;
    };
    for (int what = 0; what < 9; ++what) {
        const auto sa = collect(a, ka, what), sb = collect(b, kb, what);
        // Independent samples: s.e. of the difference sqrt(se_a^2 + se_b^2); 4 s.e.
        EXPECT_NEAR(sa.mean(), sb.mean(), 4.0 * std::hypot(sa.se(), sb.se())) << "statistic " << what;
    }
}

TEST(Simulator, BitIdenticalForAnyThreadCount) {
    // Spec 9: output independent of the thread count (seeded per path block).
    const G2pp m(test::sample_curve(), test::typical_params());
    const G2ppSimulator simr(m, regular_grid(10.0, 40));
    for (auto kind : {sim::RngKind::Pseudo, sim::RngKind::Sobol}) {
        for (bool anti : {false, true}) {
            SimConfig cfg;
            cfg.n_paths = 3000; // not a multiple of the block size: exercises the partial last block
            cfg.rng = kind;
            cfg.antithetic = anti;
            cfg.n_threads = 1;
            const auto s1 = simr.simulate(cfg);
            cfg.n_threads = 7;
            const auto s7 = simr.simulate(cfg);
            ASSERT_EQ(s1.x.size(), s7.x.size());
            EXPECT_EQ(std::memcmp(s1.x.data(), s7.x.data(), s1.x.size() * sizeof(double)), 0);
            EXPECT_EQ(std::memcmp(s1.y.data(), s7.y.data(), s1.y.size() * sizeof(double)), 0);
            EXPECT_EQ(std::memcmp(s1.log_disc.data(), s7.log_disc.data(), s1.log_disc.size() * sizeof(double)), 0);
        }
    }
}

TEST(Simulator, AntitheticPairsAreExactMirrors) {
    const G2pp m(test::sample_curve(), test::typical_params());
    const G2ppSimulator simr(m, regular_grid(5.0, 20));
    SimConfig cfg;
    cfg.n_paths = 1000;
    cfg.antithetic = true;
    const auto sc = simr.simulate(cfg);
    for (std::size_t k = 1; k < sc.n_dates(); ++k) {
        for (std::size_t q = 0; q < sc.n_paths; q += 2) {
            // The transition is linear in the normals, so sign flips propagate exactly.
            ASSERT_EQ(sc.x_at(k, q), -sc.x_at(k, q + 1));
            ASSERT_EQ(sc.y_at(k, q), -sc.y_at(k, q + 1));
        }
    }
}

TEST(Simulator, SobolMartingaleWithRandomisedShifts) {
    // RQMC: 16 independent digital shifts x 2048 points; the s.e. is that of the 16 batch means.
    const auto curve = test::sample_curve();
    const G2pp m(curve, test::typical_params());
    const G2ppSimulator simr(m, regular_grid(30.0, 60));
    std::vector<test::Stats> per_date(61);
    for (std::uint64_t shift = 1; shift <= 16; ++shift) {
        SimConfig cfg;
        cfg.n_paths = 2048;
        cfg.rng = sim::RngKind::Sobol;
        cfg.seed = shift;
        const auto sc = simr.simulate(cfg);
        for (std::size_t k = 1; k < sc.n_dates(); ++k) {
            double s = 0.0;
            for (std::size_t q = 0; q < sc.n_paths; ++q) s += sc.disc_at(k, q);
            per_date[k].add(s / static_cast<double>(sc.n_paths));
        }
    }
    for (std::size_t k = 1; k < per_date.size(); ++k) {
        // 16 batches: t-distribution with 15 dof; 4.5 s.e. ~ 4 s.e. normal-equivalent tail (p ~ 4e-4).
        EXPECT_NEAR(per_date[k].mean(), curve.df(30.0 * k / 60), 4.5 * per_date[k].se()) << k;
    }
}

TEST(Simulator, InvalidInputsThrow) {
    const G2pp m(test::sample_curve(), test::typical_params());
    EXPECT_THROW(G2ppSimulator(m, {0.0, 1.0, 1.0}), std::invalid_argument);   // non-increasing grid
    EXPECT_THROW(G2ppSimulator(m, {0.0, 2.0, 1.0}), std::invalid_argument);   // decreasing grid
    EXPECT_THROW(G2ppSimulator(m, {0.5, 1.0}), std::invalid_argument);        // grid[0] != 0
    EXPECT_THROW(G2ppSimulator(m, {0.0}), std::invalid_argument);             // no step
    const G2ppSimulator simr(m, {0.0, 1.0});
    SimConfig cfg;
    cfg.n_paths = 0;
    EXPECT_THROW((void)simr.simulate(cfg), std::invalid_argument);
    cfg.n_paths = 101;
    cfg.antithetic = true;
    EXPECT_THROW((void)simr.simulate(cfg), std::invalid_argument);
}
