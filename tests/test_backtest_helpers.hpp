#pragma once
// Synthetic history generated from the G2++ model itself (Phase 6 self-consistency tests).
#include "ccr/backtest/history.hpp"
#include "ccr/curve/discount_curve.hpp"
#include "ccr/market/dates.hpp"
#include "ccr/math/normal.hpp"
#include "ccr/model/g2pp.hpp"

#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

namespace ccr::test {

// Trading calendar with about 252 days per year: Monday-Friday, dropping every 29th weekday (~9
// "holidays" a year). Rows are therefore 1 or 3 calendar days apart (and occasionally more), so the
// average spacing is 365 / 252 days, the convention behind the pipeline's dt = 1 / 252.
inline std::vector<market::CivilDate> trading_calendar(const market::CivilDate& start, int n_days) {
    std::vector<market::CivilDate> out;
    long day = market::days_from_civil(start);
    int weekdays = 0;
    while (static_cast<int>(out.size()) < n_days) {
        const long wd = ((day % 7) + 7 + 3) % 7; // 1970-01-01 was a Thursday: 0 = Monday
        if (wd < 5) {
            if (weekdays++ % 29 != 28) out.push_back(market::civil_from_days(day));
        }
        ++day;
    }
    return out;
}

// Initial curve P0 of the synthetic world: zero rate 7% rising to 9% (high enough that the simulated
// short rate does not go negative over 15 years, which the DiscountCurve rejects).
inline curve::DiscountCurve synthetic_initial_curve() {
    std::vector<double> t, z;
    for (int m = 1; m <= 144; ++m) t.push_back(m / 12.0); // monthly to 12y
    for (int y = 13; y <= 60; ++y) t.push_back(static_cast<double>(y));
    for (double x : t) z.push_back(0.07 + 0.02 * (1.0 - std::exp(-x / 5.0)));
    return curve::DiscountCurve::from_zero_rates(t, z);
}

// Daily history of the G2++ curve P(t, t + s) = zcb_0(t, t + s | x_t, y_t) on `grid` (years), where
// (x, y) follow the exact OU transition over the actual ACT/365F gap between consecutive dates. The
// curves are time-consistent (phi from the initial curve), so a risk-neutral forecast built on
// any day's curve with the true parameters is exact in law.
inline backtest::CurveHistory synthetic_g2pp_history(const model::G2ppParams& p, const std::vector<market::CivilDate>& dates,
                                                     const std::vector<double>& grid, std::uint64_t seed) {
    const model::G2pp model(synthetic_initial_curve(), p);
    std::mt19937_64 g(seed);
    std::uniform_real_distribution<double> u(1e-12, 1.0 - 1e-12);
    double x = 0.0, y = 0.0;
    std::vector<std::vector<double>> yields;
    yields.reserve(dates.size());
    for (std::size_t k = 0; k < dates.size(); ++k) {
        const double t = market::act365f(dates.front(), dates[k]);
        if (k > 0) {
            const double dt = market::act365f(dates[k - 1], dates[k]);
            const double ea = std::exp(-p.a * dt), eb = std::exp(-p.b * dt);
            const double vx = p.sigma * p.sigma * model::B(2 * p.a, dt);
            const double vy = p.eta * p.eta * model::B(2 * p.b, dt);
            const double cxy = p.rho * p.sigma * p.eta * model::B(p.a + p.b, dt);
            const double z1 = math::inv_norm_cdf(u(g)), z2 = math::inv_norm_cdf(u(g));
            const double sx = std::sqrt(vx), l10 = cxy / sx, l11 = std::sqrt(vy - l10 * l10);
            x = ea * x + sx * z1;
            y = eb * y + l10 * z1 + l11 * z2;
        }
        std::vector<double> z;
        z.reserve(grid.size());
        for (double s : grid) {
            const auto c = model.zcb_coeffs(t, t + s);
            z.push_back((-c.log_A + c.Ba * x + c.Bb * y) / s);
        }
        yields.push_back(std::move(z));
    }
    return backtest::CurveHistory::from_zero_yields(dates, grid, yields);
}

inline std::vector<double> dense_grid() {
    std::vector<double> t;
    for (int m = 1; m <= 144; ++m) t.push_back(m / 12.0); // monthly to 12y: swap dates and 2/3/5/7/10y are pillars
    for (int y = 13; y <= 31; ++y) t.push_back(static_cast<double>(y));
    return t;
}

} // namespace ccr::test
