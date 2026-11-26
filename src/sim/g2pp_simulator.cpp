#include "ccr/sim/g2pp_simulator.hpp"

#include "ccr/math/brownian_bridge.hpp"
#include "ccr/math/normal.hpp"
#include "ccr/math/sobol.hpp"

#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace ccr::sim {

// =============================================================================================
// Exact transition of (x, y, I) over a step [s, t], dt = t - s.
//
// Under the risk-neutral measure x and y are OU processes, so for u in [s, t]
//   x_u = x_s e^{-a(u-s)} + sigma int_s^u e^{-a(u-v)} dW1(v)                         (1)
// and the same for y with (b, eta, W2). Integrating (1) over u in [s, t] and swapping the order of
// integration (Fubini for the stochastic integral, int_v^t e^{-a(u-v)} du = B(a, t - v)):
//   int_s^t x_u du = B(a, dt) x_s + sigma int_s^t B(a, t - v) dW1(v).                (2)
// Hence, with I(t) = int_0^t (x + y) du,
//   x_t       = e^{-a dt} x_s + sigma int_s^t e^{-a(t-v)} dW1(v)
//   y_t       = e^{-b dt} y_s + eta   int_s^t e^{-b(t-v)} dW2(v)
//   I_t - I_s = B(a,dt) x_s + B(b,dt) y_s + sigma int_s^t B(a,t-v) dW1(v) + eta int_s^t B(b,t-v) dW2(v)
// The noise terms are jointly Gaussian with mean 0 and independent of F_s. By the Ito isometry
// (with d<W1,W2> = rho dt and the substitution w = t - v in [0, dt]):
//   Var x      = sigma^2 int e^{-2aw} dw                               = sigma^2 B(2a, dt)
//   Var y      = eta^2   int e^{-2bw} dw                               = eta^2 B(2b, dt)
//   Cov(x, y)  = rho sigma eta int e^{-(a+b)w} dw                      = rho sigma eta B(a+b, dt)
//   Cov(x, dI) = sigma^2 int e^{-aw} B(a,w) dw + rho sigma eta int e^{-aw} B(b,w) dw
//              = sigma^2 E(a,a,dt) + rho sigma eta E(a,b,dt)
//   Cov(y, dI) = eta^2 E(b,b,dt) + rho sigma eta E(b,a,dt)
//   Var dI     = sigma^2 C(a,a,dt) + eta^2 C(b,b,dt) + 2 rho sigma eta C(a,b,dt) = V(s, t)
// where E(p,q,dt) = int_0^dt e^{-pw} B(q,w) dw = (B(p,dt) - B(p+q,dt)) / q and
//       C(p,q,dt) = int_0^dt B(p,w) B(q,w) dw = (dt - B(p,dt) - B(q,dt) + B(p+q,dt)) / (p q)
// (evaluated with series for small rates x dt, see g2pp.cpp). The covariance depends only on dt,
// so it is Cholesky-factorised once per step and every path uses 3 standard normals per step:
//   (noise_x, noise_y, noise_I) = L (z0, z1, z2).
// Because the transition is exact, the joint law of (x, y, I) on the grid has no discretisation
// error and does not depend on how finely the grid is refined.
//
// Path discount factor: r = x + y + phi with phi fitted to the curve gives
//   D(0,t) = exp(-int_0^t r) = P(0,t) exp(-V(0,t)/2 - I(t))   (Brigo-Mercurio eq. 4.13).
// =============================================================================================

std::vector<double> G2ppSimulator::step_covariance(const model::G2ppParams& p, double dt) {
    using model::B;
    using model::g2_C;
    using model::g2_E;
    const double rse = p.rho * p.sigma * p.eta;
    const double vxx = p.sigma * p.sigma * B(2.0 * p.a, dt);
    const double vyy = p.eta * p.eta * B(2.0 * p.b, dt);
    const double vxy = rse * B(p.a + p.b, dt);
    const double vxi = p.sigma * p.sigma * g2_E(p.a, p.a, dt) + rse * g2_E(p.a, p.b, dt);
    const double vyi = p.eta * p.eta * g2_E(p.b, p.b, dt) + rse * g2_E(p.b, p.a, dt);
    const double vii = p.sigma * p.sigma * g2_C(p.a, p.a, dt) + p.eta * p.eta * g2_C(p.b, p.b, dt) +
                       2.0 * rse * g2_C(p.a, p.b, dt);
    return {vxx, vxy, vxi, vxy, vyy, vyi, vxi, vyi, vii};
}

G2ppSimulator::G2ppSimulator(const model::G2pp& model, std::vector<double> grid)
    : model_(model), grid_(std::move(grid)) {
    if (grid_.size() < 2) throw std::invalid_argument("G2ppSimulator: grid needs at least two points (0 and t_1).");
    if (grid_[0] != 0.0) throw std::invalid_argument("G2ppSimulator: grid[0] must be 0.");
    for (std::size_t k = 1; k < grid_.size(); ++k) {
        if (!std::isfinite(grid_[k]) || !(grid_[k] > grid_[k - 1]))
            throw std::invalid_argument("G2ppSimulator: grid must be finite and strictly increasing (index " +
                                        std::to_string(k) + ").");
    }
    const auto& p = model_.params();
    steps_.resize(grid_.size() - 1);
    for (std::size_t k = 1; k < grid_.size(); ++k) {
        const double dt = grid_[k] - grid_[k - 1];
        const auto c = step_covariance(p, dt);
        Step& s = steps_[k - 1];
        s.ea = std::exp(-p.a * dt);
        s.eb = std::exp(-p.b * dt);
        s.ba = model::B(p.a, dt);
        s.bb = model::B(p.b, dt);
        // 3x3 Cholesky; |rho| < 1 makes the matrix positive definite, the clip only absorbs rounding.
        s.l00 = std::sqrt(c[0]);
        s.l10 = c[1] / s.l00;
        s.l11 = std::sqrt(std::max(c[4] - s.l10 * s.l10, 0.0));
        s.l20 = c[2] / s.l00;
        s.l21 = s.l11 > 0.0 ? (c[5] - s.l20 * s.l10) / s.l11 : 0.0;
        s.l22 = std::sqrt(std::max(c[8] - s.l20 * s.l20 - s.l21 * s.l21, 0.0));
        s.log_det_drift = model_.curve().log_df(grid_[k]) - 0.5 * model_.V(0.0, grid_[k]);
    }
}

namespace {
std::uint64_t splitmix64(std::uint64_t x) {
    x += 0x9E3779B97F4A7C15ull;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
    return x ^ (x >> 31);
}
} // namespace

ScenarioSet G2ppSimulator::simulate(const SimConfig& cfg) const {
    if (cfg.n_paths == 0) throw std::invalid_argument("SimConfig: n_paths must be > 0.");
    if (cfg.block_size == 0) throw std::invalid_argument("SimConfig: block_size must be > 0.");
    if (cfg.antithetic && (cfg.n_paths % 2 != 0 || cfg.block_size % 2 != 0))
        throw std::invalid_argument("SimConfig: antithetic sampling needs even n_paths and block_size.");
    if (cfg.n_threads < 0) throw std::invalid_argument("SimConfig: n_threads must be >= 0.");
    const std::size_t n_rep = cfg.rqmc_replicates;
    if (n_rep == 0) throw std::invalid_argument("SimConfig: rqmc_replicates must be >= 1.");
    if (n_rep > 1) {
        if (cfg.rng != RngKind::Sobol)
            throw std::invalid_argument("SimConfig: rqmc_replicates > 1 needs RngKind::Sobol.");
        if (cfg.n_paths % n_rep != 0)
            throw std::invalid_argument("SimConfig: n_paths must be a multiple of rqmc_replicates.");
        if (cfg.antithetic && (cfg.n_paths / n_rep) % 2 != 0)
            throw std::invalid_argument("SimConfig: antithetic sampling needs an even number of paths per replicate.");
    }

    const std::size_t n_steps = steps_.size();
    const std::size_t n_dates = grid_.size();
    const std::size_t np = cfg.n_paths;
    const std::size_t dims = 3 * n_steps;
    ScenarioSet out;
    out.grid = grid_;
    out.n_paths = np;
    out.rng = cfg.rng;
    out.antithetic = cfg.antithetic;
    out.n_replicates = n_rep;
    out.x.assign(n_dates * np, 0.0);
    out.y.assign(n_dates * np, 0.0);
    out.log_disc.assign(n_dates * np, 0.0);

    // Replicate groups of g paths (g = np for a single sequence), each cut into blocks of
    // block_size paths (the last block of a group may be shorter). Global block b = r * blocks_per_group + j.
    const std::size_t group = np / n_rep;
    const std::size_t blocks_per_group = (group + cfg.block_size - 1) / cfg.block_size;
    const std::size_t n_blocks = n_rep * blocks_per_group;
    const std::uint64_t sobol_shift_seed = splitmix64(cfg.seed) | 1u; // never 0: always shifted
    const std::vector<double> bridge_times(grid_.begin() + 1, grid_.end());

#ifdef _OPENMP
    const int n_threads = cfg.n_threads > 0 ? cfg.n_threads : omp_get_max_threads();
#pragma omp parallel for schedule(dynamic, 1) num_threads(n_threads)
#endif
    for (std::ptrdiff_t bi = 0; bi < static_cast<std::ptrdiff_t>(n_blocks); ++bi) {
        const auto b = static_cast<std::size_t>(bi);
        const std::size_t rep = b / blocks_per_group;
        const std::size_t group_start = rep * group;
        const std::size_t p0 = group_start + (b % blocks_per_group) * cfg.block_size;
        const std::size_t p1 = std::min(group_start + group, p0 + cfg.block_size);
        const std::size_t bsz = p1 - p0;
        const std::size_t n_base = cfg.antithetic ? (bsz + 1) / 2 : bsz; // independent draws in block

        // z[j * dims + 3 i + c]: normal for base draw j, step i, component c.
        std::vector<double> z(n_base * dims);
        if (cfg.rng == RngKind::Pseudo) {
            std::mt19937_64 rng(splitmix64(cfg.seed ^ splitmix64(0xB10C0000ull + b)));
            constexpr double kScale = 1.0 / 9007199254740992.0; // 2^-53
            for (double& v : z) v = math::inv_norm_cdf((static_cast<double>(rng() >> 11) + 0.5) * kScale);
        } else {
            // One digitally shifted Sobol sequence per replicate group (the whole run when there is
            // one replicate); a block starts at the point index of its first base draw within its
            // group. Point dimension 3 i + c feeds the Brownian bridge of component c at importance
            // rank i (coarse path shape on the best dimensions).
            const std::uint64_t shift_seed =
                rep == 0 ? sobol_shift_seed : (splitmix64(sobol_shift_seed ^ splitmix64(0xA11CE000ull + rep)) | 1u);
            math::SobolSequence seq(dims, shift_seed);
            const std::size_t local0 = p0 - group_start;
            const std::size_t first_point = cfg.antithetic ? local0 / 2 : local0;
            seq.skip_to(first_point);
            const math::BrownianBridge bridge(bridge_times);
            std::vector<double> u(dims), zin(n_steps), zout(n_steps);
            for (std::size_t j = 0; j < n_base; ++j) {
                seq.next(u);
                for (std::size_t c = 0; c < 3; ++c) {
                    for (std::size_t i = 0; i < n_steps; ++i) zin[i] = math::inv_norm_cdf(u[3 * i + c]);
                    bridge.transform(zin, zout);
                    for (std::size_t i = 0; i < n_steps; ++i) z[j * dims + 3 * i + c] = zout[i];
                }
            }
        }

        std::vector<double> xs(bsz, 0.0), ys(bsz, 0.0), is(bsz, 0.0);
        for (std::size_t k = 1; k < n_dates; ++k) {
            const Step& s = steps_[k - 1];
            double* xr = out.x.data() + k * np + p0;
            double* yr = out.y.data() + k * np + p0;
            double* lr = out.log_disc.data() + k * np + p0;
            const std::size_t off = 3 * (k - 1);
            for (std::size_t q = 0; q < bsz; ++q) {
                const std::size_t j = cfg.antithetic ? q / 2 : q;
                const double sign = (cfg.antithetic && (q & 1u)) ? -1.0 : 1.0;
                const double* zz = z.data() + j * dims + off;
                const double z0 = sign * zz[0], z1 = sign * zz[1], z2 = sign * zz[2];
                const double x0 = xs[q], y0 = ys[q];
                const double xn = s.ea * x0 + s.l00 * z0;
                const double yn = s.eb * y0 + s.l10 * z0 + s.l11 * z1;
                const double in = is[q] + s.ba * x0 + s.bb * y0 + s.l20 * z0 + s.l21 * z1 + s.l22 * z2;
                xs[q] = xn;
                ys[q] = yn;
                is[q] = in;
                xr[q] = xn;
                yr[q] = yn;
                lr[q] = s.log_det_drift - in;
            }
        }
    }
    return out;
}

} // namespace ccr::sim
