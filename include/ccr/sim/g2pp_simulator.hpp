#pragma once
#include "ccr/model/g2pp.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace ccr::sim {

enum class RngKind { Pseudo, Sobol };

// Simulated G2++ states on a time grid, date-major: element (k, p) at index k * n_paths + p, so
// one date across all paths is contiguous. grid[0] = 0 with x = y = log_disc = 0.
struct ScenarioSet {
    std::vector<double> grid;
    std::size_t n_paths{};
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> log_disc; // ln D(0, t_k) = -int_0^{t_k} r du along the path

    // How the paths were generated (Phase 3 chooses the standard-error estimator from this):
    //  * Pseudo, antithetic == false: iid paths, plain sample s.e.;
    //  * Pseudo, antithetic == true: path 2j+1 mirrors 2j, s.e. over the pair means;
    //  * Sobol, n_replicates >= 2: the paths are n_replicates equal contiguous groups, each an
    //    independently shifted Sobol sequence, batch-means s.e. over the groups;
    //  * Sobol, n_replicates == 1: one sequence, no honest s.e. is available.
    RngKind rng{RngKind::Pseudo};
    bool antithetic{false};
    std::size_t n_replicates{1}; // > 1 only for Sobol (SimConfig::rqmc_replicates)

    [[nodiscard]] std::size_t n_dates() const noexcept { return grid.size(); }
    [[nodiscard]] std::size_t index(std::size_t k, std::size_t p) const noexcept { return k * n_paths + p; }
    [[nodiscard]] double x_at(std::size_t k, std::size_t p) const { return x[index(k, p)]; }
    [[nodiscard]] double y_at(std::size_t k, std::size_t p) const { return y[index(k, p)]; }
    [[nodiscard]] double disc_at(std::size_t k, std::size_t p) const { return std::exp(log_disc[index(k, p)]); }
    // Pointers to the first path of date k (n_paths contiguous values).
    [[nodiscard]] const double* x_row(std::size_t k) const { return x.data() + k * n_paths; }
    [[nodiscard]] const double* y_row(std::size_t k) const { return y.data() + k * n_paths; }
    [[nodiscard]] const double* log_disc_row(std::size_t k) const { return log_disc.data() + k * n_paths; }
};

struct SimConfig {
    std::size_t n_paths{10000};
    std::uint64_t seed{42};
    RngKind rng{RngKind::Pseudo};
    // Antithetic pairs: path 2j+1 uses the negated normals of path 2j (n_paths must be even).
    bool antithetic{false};
    // Paths per RNG block. Each block has its own generator state (mt19937_64 seeded from
    // (seed, block index); Sobol: one digitally shifted sequence started at the block's first
    // point index), so output depends on block_size but never on the number of threads.
    std::size_t block_size{256};
    int n_threads{0}; // 0 -> OpenMP default
    // Randomised-QMC replicates (Sobol only; > 1 with Pseudo throws). With R > 1 the paths are
    // split into R equal contiguous groups (n_paths % R == 0, else std::invalid_argument; with
    // antithetic sampling n_paths / R must also be even). Group r is an independently digitally
    // shifted Sobol sequence restarting at point 0 (shift seed: the base shift seed for r = 0,
    // splitmix64-derived from (seed, r) for r > 0); blocks inside a group are laid out as for a
    // single sequence of that length. R = 1 is exactly the single-sequence behaviour. Gives
    // an honest batch-means standard error for the exposure profiles (Phase 3).
    std::size_t rqmc_replicates{1};
};

// Exact simulation of (x, y, I), I(t) = int_0^t (x + y) du, under the risk-neutral (bank-account)
// measure. The transition over each step is the exact Gaussian one (see g2pp_simulator.cpp for
// the covariance derivation); D(0,t) = P(0,t) exp(-V(0,t)/2 - I(t)).
class G2ppSimulator {
public:
    // grid: grid[0] == 0, strictly increasing, finite.
    G2ppSimulator(const model::G2pp& model, std::vector<double> grid);

    [[nodiscard]] ScenarioSet simulate(const SimConfig& cfg) const;

    // Per-step transition data (step k covers [grid[k-1], grid[k]], k >= 1; index k - 1 here).
    struct Step {
        double ea, eb;   // exp(-a dt), exp(-b dt)
        double ba, bb;   // B(a, dt), B(b, dt): contribution of x_s, y_s to I_t - I_s
        double l00, l10, l11, l20, l21, l22; // Cholesky factor of Cov(dx, dy, dI)
        double log_det_drift; // ln P(0, t_k) - V(0, t_k) / 2
    };
    [[nodiscard]] const std::vector<Step>& steps() const noexcept { return steps_; }
    [[nodiscard]] const std::vector<double>& grid() const noexcept { return grid_; }

    // Exact conditional covariance of (x_t, y_t, I_t - I_s) given F_s for a step dt (row-major 3x3).
    [[nodiscard]] static std::vector<double> step_covariance(const model::G2ppParams& p, double dt);

private:
    model::G2pp model_;
    std::vector<double> grid_;
    std::vector<Step> steps_;
};

} // namespace ccr::sim
