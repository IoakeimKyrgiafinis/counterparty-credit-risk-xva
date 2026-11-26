#include "ccr/trade/interest_rate_swap.hpp"

#include "ccr/sim/grid.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace ccr::trade {

namespace {

using sim::kTimeTol;

// Index of the first period whose payment is strictly after t (ex-coupon: pay <= t + tol is gone).
std::size_t first_alive(const std::vector<Period>& ps, double t) {
    const auto it = std::partition_point(ps.begin(), ps.end(), [t](const Period& p) { return p.pay <= t + kTimeTol; });
    return static_cast<std::size_t>(it - ps.begin());
}

struct Term {
    model::ZcbCoeffs c;
    double w;
};

} // namespace

InterestRateSwap::InterestRateSwap(SwapSpec spec) : Trade(spec.trade_id, spec.netting_set_id), spec_(std::move(spec)) {
    if (spec_.trade_id.empty()) throw std::invalid_argument("InterestRateSwap: trade_id must not be empty.");
    if (spec_.netting_set_id.empty())
        throw std::invalid_argument("InterestRateSwap " + spec_.trade_id + ": netting_set_id must not be empty.");
    const std::string who = "InterestRateSwap " + spec_.trade_id + ": ";
    if (!(spec_.notional > 0.0) || !std::isfinite(spec_.notional))
        throw std::invalid_argument(who + "notional must be finite and > 0.");
    if (!std::isfinite(spec_.fixed_rate)) throw std::invalid_argument(who + "fixed_rate must be finite.");
    if (!std::isfinite(spec_.float_spread)) throw std::invalid_argument(who + "float_spread must be finite.");
    if (!(spec_.maturity > 0.0)) throw std::invalid_argument(who + "maturity must be > 0 (a matured swap has no value).");
    try {
        fixed_ = make_schedule(spec_.start, spec_.maturity, spec_.fixed_freq);
        float_ = make_schedule(spec_.start, spec_.maturity, spec_.float_freq);
    } catch (const std::invalid_argument& e) {
        throw std::invalid_argument(who + e.what());
    }
}

void InterestRateSwap::required_times(double horizon, std::vector<double>& out) const {
    for (const auto& p : float_)
        if (p.reset > kTimeTol && p.reset <= horizon + kTimeTol) out.push_back(p.reset);
}

void InterestRateSwap::zcb_times(std::vector<double>& out) const {
    for (const auto& p : fixed_) out.push_back(p.pay);
    for (const auto& p : float_) {
        out.push_back(p.reset);
        out.push_back(p.pay);
    }
}

void InterestRateSwap::zcb_requests(std::vector<ZcbRequest>& out) const {
    for (const auto& p : float_)
        if (p.reset >= -kTimeTol) out.push_back({p.reset, p.pay});
}

void InterestRateSwap::value_zcb_requests(double t, std::vector<ZcbRequest>& out) const {
    if (t >= spec_.maturity - kTimeTol) return;
    for (std::size_t i = first_alive(fixed_, t); i < fixed_.size(); ++i) out.push_back({t, fixed_[i].pay});
    const std::size_t j0 = first_alive(float_, t);
    for (std::size_t j = j0; j < float_.size(); ++j) out.push_back({t, float_[j].pay});
    if (float_[j0].reset >= t - kTimeTol) out.push_back({t, float_[j0].reset});
}

void InterestRateSwap::advance(const PricingContext& ctx, std::span<double> state, std::size_t k,
                               const void* /*prepared*/) const {
    const double t = ctx.time(k);
    if (t >= spec_.maturity - kTimeTol) return;
    const std::size_t n = ctx.n_paths();

    // Seasoned trade: the fixing of the period accruing at valuation comes from the history.
    if (k == 0) {
        const std::size_t j0 = first_alive(float_, t);
        if (j0 < float_.size() && float_[j0].reset < -kTimeTol) {
            const double fix = ctx.fixings().get(spec_.trade_id, float_[j0].reset); // throws if missing
            std::fill(state.begin(), state.begin() + static_cast<std::ptrdiff_t>(n), fix);
            state[n] = 1.0;
            state[n + 1] = float_[j0].reset;
            return;
        }
    }

    // Reset on the grid at t: store the fixing L = (1 / P(t, e | x, y) - 1) / yf on every path.
    const auto it = std::partition_point(float_.begin(), float_.end(),
                                         [t](const Period& p) { return p.reset < t - kTimeTol; });
    if (it == float_.end() || it->reset > t + kTimeTol) return;
    const model::ZcbCoeffs c = ctx.zcb(k, ctx.time_id(it->pay));
    const double inv_yf = 1.0 / it->yf;
    const double* xr = ctx.x(k);
    const double* yr = ctx.y(k);
    double* fix = state.data();
    ctx.parallel_chunks([&](std::size_t b, std::size_t e) {
        for (std::size_t p = b; p < e; ++p) fix[p] = std::expm1(-(c.log_A - c.Ba * xr[p] - c.Bb * yr[p])) * inv_yf;
    });
    state[n] = 1.0;
    state[n + 1] = it->reset;
}

void InterestRateSwap::value(const PricingContext& ctx, std::span<double> state, std::size_t k,
                             const void* prepared, std::span<double> out) const {
    advance(ctx, state, k, prepared);
    const double t = ctx.time(k);
    const std::size_t n = ctx.n_paths();
    if (t >= spec_.maturity - kTimeTol) {
        std::fill(out.begin(), out.end(), 0.0); // ex-coupon: nothing left at or after maturity
        return;
    }
    const double sgn = spec_.payer_fixed ? 1.0 : -1.0;
    const double N = spec_.notional;

    // Collect (time id, weight) of every ZCB the value is a linear combination of, then merge
    // equal times (fixed and floating payment dates often coincide).
    std::vector<std::pair<std::size_t, double>> raw;
    raw.reserve(fixed_.size() + float_.size() + 4);
    auto add = [&](double T, double w) { raw.emplace_back(ctx.time_id(T), w); };

    for (std::size_t i = first_alive(fixed_, t); i < fixed_.size(); ++i)
        add(fixed_[i].pay, -sgn * N * spec_.fixed_rate * fixed_[i].yf);

    const std::size_t j0 = first_alive(float_, t); // exists: t < maturity
    const Period& p0 = float_[j0];
    const bool fixed_now = p0.reset < t - kTimeTol; // period already fixed on the path
    // Telescoped floating leg: sum_{j >= j0} (P(t, s_j) - P(t, e_j)) = P(t, s_j0) - P(t, e_last).
    add(float_.back().pay, -sgn * N);
    std::size_t first_spread = j0;
    bool use_fix = false;
    std::size_t fix_id = 0;
    double fix_w0 = 0.0, fix_wl = 0.0;
    if (!fixed_now) {
        add(p0.reset, sgn * N);
    } else {
        if (!(state[n] == 1.0) || std::abs(state[n + 1] - p0.reset) > kTimeTol)
            throw std::logic_error("InterestRateSwap " + spec_.trade_id + ": no stored fixing for the period reset at " +
                                   std::to_string(p0.reset) + " y (reset times must be grid points).");
        // (L + z) yf P(t, e) + [P(t, e) - P(t, e_last)] from the later periods' telescoping sum.
        use_fix = true;
        fix_id = ctx.time_id(p0.pay);
        fix_w0 = sgn * N * (1.0 + spec_.float_spread * p0.yf);
        fix_wl = sgn * N * p0.yf;
        first_spread = j0 + 1;
    }
    if (spec_.float_spread != 0.0)
        for (std::size_t j = first_spread; j < float_.size(); ++j)
            add(float_[j].pay, sgn * N * spec_.float_spread * float_[j].yf);

    std::sort(raw.begin(), raw.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    std::vector<Term> terms;
    terms.reserve(raw.size());
    for (std::size_t i = 0; i < raw.size();) {
        double w = 0.0;
        std::size_t j = i;
        for (; j < raw.size() && raw[j].first == raw[i].first; ++j) w += raw[j].second;
        terms.push_back({ctx.zcb(k, raw[i].first), w});
        i = j;
    }
    const model::ZcbCoeffs cfix = use_fix ? ctx.zcb(k, fix_id) : model::ZcbCoeffs{};

    const double* xr = ctx.x(k);
    const double* yr = ctx.y(k);
    const double* fix = state.data();
    double* o = out.data();
    ctx.parallel_chunks([&](std::size_t b, std::size_t e) {
        double acc[PricingContext::kChunk];
        const std::size_t m = e - b;
        if (use_fix) {
            for (std::size_t i = 0; i < m; ++i) {
                const double pe = std::exp(cfix.log_A - cfix.Ba * xr[b + i] - cfix.Bb * yr[b + i]);
                acc[i] = pe * (fix_w0 + fix_wl * fix[b + i]);
            }
        } else {
            for (std::size_t i = 0; i < m; ++i) acc[i] = 0.0;
        }
        for (const Term& tm : terms)
            for (std::size_t i = 0; i < m; ++i)
                acc[i] += tm.w * std::exp(tm.c.log_A - tm.c.Ba * xr[b + i] - tm.c.Bb * yr[b + i]);
        for (std::size_t i = 0; i < m; ++i) o[b + i] = acc[i];
    });
}

} // namespace ccr::trade
