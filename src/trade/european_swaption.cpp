#include "ccr/trade/european_swaption.hpp"

#include "ccr/sim/grid.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>

namespace ccr::trade {

namespace {

using sim::kTimeTol;
constexpr double kPi = 3.14159265358979323846;
constexpr int kMaxNodes = 128;     // largest entry of kTableNodeCounts (stack buffers)
constexpr int kCheckPoints = 24;   // per dimension: 576 check points in all
constexpr double kEdgeSlack = 1e-9; // scaled-coordinate slack before a path is priced directly instead
constexpr double kTailAccept = 1e-7; // per unit notional: coefficients this small need no stage-2 check

// Run f(i) for i in [0, count) on `threads` threads. Every f(i) is independent, so the result does
// not depend on the thread count; the first exception thrown is rethrown afterwards.
template <class F>
void parallel_for(std::size_t count, int threads, F&& f) {
    std::exception_ptr err;
    const long n = static_cast<long>(count);
#pragma omp parallel for schedule(dynamic, 4) num_threads(threads)
    for (long i = 0; i < n; ++i) {
        try {
            f(static_cast<std::size_t>(i));
        } catch (...) {
#pragma omp critical(ccr_swaption_parallel_for)
            if (!err) err = std::current_exception();
        }
    }
    if (err) std::rethrow_exception(err);
}

// T_0..T_{n-1} at s (three-term recurrence).
inline void cheb_basis(double s, int n, double* T) {
    T[0] = 1.0;
    if (n > 1) T[1] = s;
    for (int k = 2; k < n; ++k) T[k] = 2.0 * s * T[k - 1] - T[k - 2];
}

double eval_poly(const std::vector<double>& coef, int n, double sx, double sy) {
    double tx[kMaxNodes], ty[kMaxNodes];
    cheb_basis(sx, n, tx);
    cheb_basis(sy, n, ty);
    double acc = 0.0;
    for (int a = 0; a < n; ++a) {
        const double* row = coef.data() + static_cast<std::size_t>(a) * static_cast<std::size_t>(n);
        double r = 0.0;
        for (int b = 0; b < n; ++b) r += row[b] * ty[b];
        acc += tx[a] * r;
    }
    return acc;
}

// Chebyshev coefficients (index a * n + b) of the interpolant of f[i * n + j] given at the
// first-kind nodes s_i = cos(pi (i + 1/2) / n) in both variables.
std::vector<double> cheb_coefficients(const std::vector<double>& f, int n) {
    const std::size_t N = static_cast<std::size_t>(n);
    std::vector<double> T(N * N); // T[a * n + i] = T_a(s_i)
    std::vector<double> col(N);
    for (int i = 0; i < n; ++i) {
        cheb_basis(std::cos(kPi * (i + 0.5) / n), n, col.data());
        for (int a = 0; a < n; ++a) T[static_cast<std::size_t>(a) * N + static_cast<std::size_t>(i)] = col[static_cast<std::size_t>(a)];
    }
    // g[a * n + j] = sum_i f[i, j] T_a(s_i);  c[a * n + b] = sum_j g[a, j] T_b(s_j), then the DCT scaling.
    std::vector<double> g(N * N, 0.0), c(N * N, 0.0);
    for (std::size_t a = 0; a < N; ++a)
        for (std::size_t i = 0; i < N; ++i) {
            const double t = T[a * N + i];
            for (std::size_t j = 0; j < N; ++j) g[a * N + j] += f[i * N + j] * t;
        }
    for (std::size_t a = 0; a < N; ++a)
        for (std::size_t b = 0; b < N; ++b) {
            double s = 0.0;
            for (std::size_t j = 0; j < N; ++j) s += g[a * N + j] * T[b * N + j];
            s *= 4.0 / (static_cast<double>(N) * static_cast<double>(N));
            if (a == 0) s *= 0.5;
            if (b == 0) s *= 0.5;
            c[a * N + b] = s;
        }
    return c;
}

} // namespace

double EuropeanSwaption::DateTable::eval_scaled(double sx, double sy) const { return eval_poly(coef, n, sx, sy); }

double EuropeanSwaption::DateTable::eval(double x, double y) const {
    const double sx = (x - xmid) / xhalf, sy = (y - ymid) / yhalf;
    if (!(std::abs(sx) <= 1.0 + kEdgeSlack) || !(std::abs(sy) <= 1.0 + kEdgeSlack))
        return std::numeric_limits<double>::quiet_NaN();
    return eval_poly(coef, n, sx, sy);
}

EuropeanSwaption::EuropeanSwaption(std::string trade_id, std::string netting_set_id, InterestRateSwap underlying,
                                   double expiry, bool long_position)
    : Trade(std::move(trade_id), std::move(netting_set_id)),
      underlying_(std::move(underlying)),
      expiry_(expiry),
      long_(long_position) {
    if (this->trade_id().empty()) throw std::invalid_argument("EuropeanSwaption: trade_id must not be empty.");
    if (this->netting_set_id().empty())
        throw std::invalid_argument("EuropeanSwaption " + this->trade_id() + ": netting_set_id must not be empty.");
    const std::string who = "EuropeanSwaption " + this->trade_id() + ": ";
    if (!std::isfinite(expiry_) || !(expiry_ > 0.0))
        throw std::invalid_argument(who + "expiry must be finite and > 0 (seasoned swaptions are not supported).");
    const SwapSpec& sp = underlying_.spec();
    if (!(sp.fixed_rate >= 0.0)) throw std::invalid_argument(who + "underlying fixed_rate must be >= 0 (the G2++ swaption formula needs a non-negative strike).");
    if (sp.float_spread != 0.0) throw std::invalid_argument(who + "underlying float_spread must be 0 (floating leg at par at expiry).");
    if (std::abs(underlying_.fixed_periods().front().accrual_start - expiry_) > kTimeTol ||
        std::abs(underlying_.float_periods().front().accrual_start - expiry_) > kTimeTol)
        throw std::invalid_argument(who + "the underlying's fixed and floating legs must both start at the expiry.");
    if (!(underlying_.last_date() > expiry_)) throw std::invalid_argument(who + "underlying maturity must be after the expiry.");

    unit_spec_.expiry = expiry_;
    unit_spec_.strike = sp.fixed_rate;
    unit_spec_.payer = sp.payer_fixed;
    unit_spec_.notional = 1.0;
    for (const auto& p : underlying_.fixed_periods()) {
        unit_spec_.pay_times.push_back(p.pay);
        unit_spec_.accruals.push_back(p.yf);
    }
    spec_ = unit_spec_;
    spec_.notional = sp.notional;
}

void EuropeanSwaption::required_times(double horizon, std::vector<double>& out) const {
    if (expiry_ <= horizon + kTimeTol) out.push_back(expiry_);
    underlying_.required_times(horizon, out);
}

void EuropeanSwaption::zcb_times(std::vector<double>& out) const { underlying_.zcb_times(out); }

void EuropeanSwaption::zcb_requests(std::vector<ZcbRequest>& out) const {
    underlying_.zcb_requests(out);
    underlying_.value_zcb_requests(expiry_, out);
}

std::shared_ptr<const void> EuropeanSwaption::prepare(const PricingContext& ctx, std::span<const char> is_exposure) const {
    using Clock = std::chrono::steady_clock;
    const std::size_t n_dates = ctx.n_dates();
    if (!is_exposure.empty() && is_exposure.size() != n_dates)
        throw std::invalid_argument("EuropeanSwaption " + trade_id() + ": is_exposure has the wrong size.");
    if (ctx.path_offset() != 0 || ctx.n_paths() != ctx.scenarios().n_paths)
        throw std::invalid_argument("EuropeanSwaption " + trade_id() + ": prepare needs the full path context.");
    auto tabs = std::make_shared<Tables>();
    tabs->by_date.resize(n_dates);
    const model::G2pp& m = ctx.model();
    const std::size_t n_paths = ctx.n_paths();
    const int threads = ctx.n_threads();
    const auto t_all = Clock::now();

    for (std::size_t k = 0; k < n_dates; ++k) {
        const double t = ctx.time(k);
        if (t >= expiry_ - kTimeTol) break;
        if (!is_exposure.empty() && is_exposure[k] == 0) continue;
        const auto t0 = Clock::now();
        DateTable& dt = tabs->by_date[k];
        dt.valid = true;

        // Box: min / max over all paths, padded by 1% of the range on each side.
        const double* xr = ctx.x(k);
        const double* yr = ctx.y(k);
        const auto [xlo, xhi] = std::minmax_element(xr, xr + n_paths);
        const auto [ylo, yhi] = std::minmax_element(yr, yr + n_paths);
        auto box = [](double lo, double hi, double& mid, double& half) {
            const double pad = 0.01 * (hi - lo);
            mid = 0.5 * (lo + hi);
            half = std::max(0.5 * (hi - lo) + pad, 1e-6);
        };
        box(*xlo, *xhi, dt.xmid, dt.xhalf);
        box(*ylo, *yhi, dt.ymid, dt.yhalf);

        // Off-node check points (scaled coordinates), shared by every n: a kCheckPoints^2 lattice
        // whose every third line forms the quick stage-1 subset (8 x 8), the rest being stage 2.
        // The direct values are computed lazily, once per date.
        std::array<double, kCheckPoints> cs{};
        for (int a = 0; a < kCheckPoints; ++a) cs[static_cast<std::size_t>(a)] = std::cos(kPi * (a + 0.37) / kCheckPoints);
        std::vector<double> truth(static_cast<std::size_t>(kCheckPoints * kCheckPoints));
        std::vector<std::size_t> stage1, stage2;
        for (int a = 0; a < kCheckPoints; ++a)
            for (int b = 0; b < kCheckPoints; ++b)
                (a % 3 == 1 && b % 3 == 1 ? stage1 : stage2).push_back(static_cast<std::size_t>(a * kCheckPoints + b));
        bool truth1 = false, truth2 = false;
        auto fill_truth = [&](const std::vector<std::size_t>& list) {
            parallel_for(list.size(), threads, [&](std::size_t i) {
                const std::size_t idx = list[i];
                const double sx = cs[idx / kCheckPoints], sy = cs[idx % kCheckPoints];
                truth[idx] = m.swaption(t, dt.xmid + dt.xhalf * sx, dt.ymid + dt.yhalf * sy, unit_spec_, kQuadTol);
            });
        };
        auto check = [&](const std::vector<double>& coef, int n, const std::vector<std::size_t>& list) {
            double err = 0.0;
            for (std::size_t idx : list)
                err = std::max(err, std::abs(eval_poly(coef, n, cs[idx / kCheckPoints], cs[idx % kCheckPoints]) - truth[idx]));
            return err;
        };

        dt.direct = true;
        for (int n : kTableNodeCounts) {
            if (static_cast<std::size_t>(n) * static_cast<std::size_t>(n) > n_paths) break; // direct is cheaper
            const std::size_t N = static_cast<std::size_t>(n);
            std::vector<double> f(N * N);
            parallel_for(N * N, threads, [&](std::size_t idx) {
                const double sx = std::cos(kPi * (static_cast<double>(idx / N) + 0.5) / n);
                const double sy = std::cos(kPi * (static_cast<double>(idx % N) + 0.5) / n);
                f[idx] = m.swaption(t, dt.xmid + dt.xhalf * sx, dt.ymid + dt.yhalf * sy, unit_spec_, kQuadTol);
            });
            std::vector<double> coef = cheb_coefficients(f, n);
            if (!truth1) {
                fill_truth(stage1);
                truth1 = true;
            }
            double err = check(coef, n, stage1);
            dt.max_check_error = err;
            if (err > kBuildCheckTol) continue;
            // Stage 2 (the full lattice) unless the coefficients have decayed to nothing: the
            // largest coefficient among the last three degrees bounds the truncation error of a
            // smooth function to within a small factor.
            double tail = 0.0;
            for (std::size_t a = 0; a < N; ++a)
                for (std::size_t b = 0; b < N; ++b)
                    if (a + 3 >= N || b + 3 >= N) tail = std::max(tail, std::abs(coef[a * N + b]));
            if (tail > kTailAccept) {
                if (!truth2) {
                    fill_truth(stage2);
                    truth2 = true;
                }
                err = std::max(err, check(coef, n, stage2));
                dt.max_check_error = err;
                if (err > kBuildCheckTol) continue;
            }
            dt.direct = false;
            dt.n = n;
            dt.coef = std::move(coef);
            break;
        }
        dt.build_seconds = std::chrono::duration<double>(Clock::now() - t0).count();
    }
    tabs->build_seconds = std::chrono::duration<double>(Clock::now() - t_all).count();
    return tabs;
}

void EuropeanSwaption::value_from_expiry(const PricingContext& ctx, std::span<double> state, std::size_t k,
                                         std::span<double> out) const {
    const std::size_t n = ctx.n_paths();
    const std::span<double> swst = state.subspan(n + 1);
    underlying_.value(ctx, swst, k, nullptr, out); // value of the underlying to the holder; also stores its fixings
    if (std::abs(ctx.time(k) - expiry_) <= kTimeTol) {
        for (std::size_t p = 0; p < n; ++p) state[p] = out[p] > 0.0 ? 1.0 : 0.0;
        state[n] = 1.0;
    } else if (state[n] != 1.0) {
        throw std::logic_error("EuropeanSwaption " + trade_id() + ": no exercise decision stored (the expiry " +
                               std::to_string(expiry_) + " y must be a grid point).");
    }
    for (std::size_t p = 0; p < n; ++p) {
        const double v = state[p] != 0.0 ? out[p] : 0.0;
        out[p] = long_ ? v : -v;
    }
}

void EuropeanSwaption::advance(const PricingContext& ctx, std::span<double> state, std::size_t k,
                               const void* /*prepared*/) const {
    const double t = ctx.time(k);
    if (t < expiry_ - kTimeTol) return; // nothing is carried before the expiry
    const std::size_t n = ctx.n_paths();
    if (t > expiry_ + kTimeTol) {
        if (state[n] != 1.0)
            throw std::logic_error("EuropeanSwaption " + trade_id() + ": no exercise decision stored (the expiry " +
                                   std::to_string(expiry_) + " y must be a grid point).");
        underlying_.advance(ctx, state.subspan(n + 1), k, nullptr);
        return;
    }
    std::vector<double> tmp(n);
    value_from_expiry(ctx, state, k, tmp);
}

void EuropeanSwaption::value(const PricingContext& ctx, std::span<double> state, std::size_t k, const void* prepared,
                             std::span<double> out) const {
    const double t = ctx.time(k);
    if (t >= expiry_ - kTimeTol) {
        value_from_expiry(ctx, state, k, out);
        return;
    }
    const auto* tabs = static_cast<const Tables*>(prepared);
    if (tabs == nullptr || k >= tabs->by_date.size() || !tabs->by_date[k].valid)
        throw std::logic_error("EuropeanSwaption " + trade_id() + ": no table prepared for grid index " + std::to_string(k) +
                               " (value() was called on a date that was not flagged as an exposure date).");
    const DateTable& dt = tabs->by_date[k];
    const double scale = (long_ ? 1.0 : -1.0) * spec_.notional;
    const double* xr = ctx.x(k);
    const double* yr = ctx.y(k);
    const model::G2pp& m = ctx.model();
    double* o = out.data();
    ctx.parallel_chunks([&](std::size_t b, std::size_t e) {
        for (std::size_t p = b; p < e; ++p) {
            double price = dt.direct ? std::numeric_limits<double>::quiet_NaN() : dt.eval(xr[p], yr[p]);
            if (std::isnan(price)) price = m.swaption(t, xr[p], yr[p], unit_spec_, kQuadTol); // direct date or outside the box
            o[p] = scale * std::max(price, 0.0);                                              // the price is >= 0
        }
    });
}

} // namespace ccr::trade
