#include "ccr/backtest/pit.hpp"

#include "ccr/math/normal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <random>
#include <stdexcept>
#include <tuple>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace ccr::backtest {

using market::CivilDate;

const char* to_string(DriftVariant v) noexcept { return v == DriftVariant::RnDrift ? "rn_drift" : "no_drift"; }

calib::HistoricalFitOptions default_backtest_fit_options() {
    calib::HistoricalFitOptions f;
    f.extra_starts = {
        {0.30, 0.030, 0.010, 0.008, -0.60},
        {0.15, 0.050, 0.010, 0.010, -0.90},
        {0.80, 0.080, 0.010, 0.010, -0.80},
        {0.28, 0.180, 0.090, 0.090, -0.95}, // fast-b / high-vol basin the 2013-14 fits otherwise miss
    };
    return f;
}

std::string horizon_label(int d) {
    switch (d) {
    case 7: return "1w";
    case 14: return "2w";
    case 30: return "1m";
    case 91: return "3m";
    case 182: return "6m";
    case 365: return "1y";
    default: return std::to_string(d) + "d";
    }
}

std::size_t horizon_stride(int horizon_days, int spacing_days) {
    if (horizon_days <= 0 || spacing_days <= 0)
        throw std::invalid_argument("horizon_stride: horizon and spacing must be positive.");
    return std::max<std::size_t>(1, static_cast<std::size_t>((horizon_days + spacing_days - 1) / spacing_days));
}

namespace {

void validate_options(const BacktestOptions& o) {
    if (o.horizons_days.empty()) throw std::invalid_argument("BacktestOptions: no horizons.");
    for (std::size_t i = 0; i < o.horizons_days.size(); ++i) {
        if (o.horizons_days[i] <= 0) throw std::invalid_argument("BacktestOptions: horizons must be positive days.");
        for (std::size_t j = 0; j < i; ++j)
            if (o.horizons_days[i] == o.horizons_days[j])
                throw std::invalid_argument("BacktestOptions: duplicate horizon.");
        if (!o.swap_tenors.empty() && o.horizons_days[i] > 365)
            throw std::invalid_argument("BacktestOptions: the swap backtest supports horizons up to 365 days.");
    }
    if (o.spacing_days <= 0) throw std::invalid_argument("BacktestOptions: spacing_days must be positive.");
    if (o.lookback_days <= 0) throw std::invalid_argument("BacktestOptions: lookback_days must be positive.");
    if (o.fit_tenors.size() < 3) throw std::invalid_argument("BacktestOptions: need at least 3 fit tenors.");
    for (double t : o.fit_tenors)
        if (!(t > 0.0) || !std::isfinite(t)) throw std::invalid_argument("BacktestOptions: fit tenors must be > 0.");
    for (double t : o.yield_tenors)
        if (!(t > 0.0) || !std::isfinite(t)) throw std::invalid_argument("BacktestOptions: yield tenors must be > 0.");
    for (int t : o.swap_tenors)
        if (t < 2) throw std::invalid_argument("BacktestOptions: swap tenors are whole years >= 2.");
    if (o.variants.empty()) throw std::invalid_argument("BacktestOptions: no drift variants.");
    if (o.yield_tenors.empty() && o.swap_tenors.empty())
        throw std::invalid_argument("BacktestOptions: nothing to backtest (no yield and no swap tenors).");
    if (!o.swap_tenors.empty() && o.n_paths < 10) throw std::invalid_argument("BacktestOptions: n_paths must be >= 10.");
    if (!(o.vol_scale > 0.0) || !std::isfinite(o.vol_scale))
        throw std::invalid_argument("BacktestOptions: vol_scale must be finite and > 0.");
    if (o.min_test_obs < 2) throw std::invalid_argument("BacktestOptions: min_test_obs must be >= 2.");
}

std::uint64_t splitmix64(std::uint64_t z) {
    z += 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

std::string tenor_name(double t) {
    if (t == std::floor(t)) return std::to_string(static_cast<long>(t)) + "y";
    std::string s = std::to_string(t);
    while (s.back() == '0') s.pop_back();
    return s + "y";
}

CivilDate add_days(const CivilDate& d, long n) { return market::civil_from_days(market::days_from_civil(d) + n); }

struct Keyed {
    std::size_t vi, si, hi;
    PitRow row;
};
struct DateResult {
    FitRecord fit;
    std::vector<Keyed> rows;
};

} // namespace

StateCov state_covariance(const model::G2ppParams& p, double h) {
    return {p.sigma * p.sigma * model::B(2.0 * p.a, h), p.eta * p.eta * model::B(2.0 * p.b, h),
            p.rho * p.sigma * p.eta * model::B(p.a + p.b, h)};
}

NormalForecast zero_yield_forecast(const model::G2pp& model, DriftVariant variant, double h, double tau) {
    if (!(h > 0.0) || !(tau > 0.0)) throw std::invalid_argument("zero_yield_forecast: h and tau must be > 0.");
    const auto& p = model.params();
    const double ba = model::B(p.a, tau), bb = model::B(p.b, tau);
    const auto c = state_covariance(p, h);
    NormalForecast f;
    f.sd = std::sqrt(ba * ba * c.vxx + bb * bb * c.vyy + 2.0 * ba * bb * c.vxy) / tau;
    f.mean = variant == DriftVariant::RnDrift ? -model.zcb_coeffs(h, h + tau).log_A / tau
                                              : -model.curve().log_df(tau) / tau;
    return f;
}

double mc_pit(std::size_t less, std::size_t equal, std::size_t n) {
    if (n == 0 || less + equal > n) throw std::invalid_argument("mc_pit: need n > 0 and less + equal <= n.");
    return (static_cast<double>(less) + 0.5 * static_cast<double>(equal) + 0.5) / (static_cast<double>(n) + 1.0);
}

double par_swap_rate(const curve::DiscountCurve& c, int tenor_years) {
    if (tenor_years < 1) throw std::invalid_argument("par_swap_rate: tenor must be >= 1 year.");
    double annuity = 0.0;
    for (int i = 1; i <= tenor_years; ++i) annuity += c.df(static_cast<double>(i));
    return (1.0 - c.df(static_cast<double>(tenor_years))) / annuity;
}

double payer_swap_value(const std::vector<double>& dfs, int i0, int T, double K, double df0_1) {
    if (i0 < 1 || i0 > T || static_cast<int>(dfs.size()) != T - i0 + 1)
        throw std::invalid_argument("payer_swap_value: dfs must cover payments i0..T.");
    double fixed = 0.0;
    for (double d : dfs) fixed += d;
    const double flt = (i0 == 1 ? dfs[0] / df0_1 : 1.0) - dfs.back();
    return flt - K * fixed;
}

std::vector<std::size_t> forecast_date_indices(const CurveHistory& h, const BacktestOptions& o) {
    validate_options(o);
    std::vector<std::size_t> out;
    if (h.size() == 0) return out;
    CivilDate nominal0 = add_days(h.dates.front(), o.lookback_days);
    if (o.first_forecast_date && market::days_from_civil(*o.first_forecast_date) > market::days_from_civil(nominal0))
        nominal0 = *o.first_forecast_date;
    for (long k = 0;; ++k) {
        const std::size_t idx = h.first_on_or_after(add_days(nominal0, k * o.spacing_days));
        if (idx >= h.size()) break;
        if (out.empty() || idx > out.back()) out.push_back(idx);
    }
    return out;
}

calib::HistoricalFitResult fit_point_in_time(const CurveHistory& h, std::size_t index, const BacktestOptions& o) {
    if (index >= h.size()) throw std::invalid_argument("fit_point_in_time: index out of range.");
    const long start = market::days_from_civil(h.dates[index]) - o.lookback_days;
    std::size_t i0 = index;
    while (i0 > 0 && market::days_from_civil(h.dates[i0 - 1]) >= start) --i0;
    market::ZeroYieldHistory zh;
    zh.tenors = o.fit_tenors;
    for (std::size_t i = i0; i <= index; ++i) {
        std::vector<double> z;
        z.reserve(o.fit_tenors.size());
        for (double t : o.fit_tenors) z.push_back(-std::log(h.curves[i].df(t)) / t);
        zh.dates.push_back(h.dates[i]);
        zh.yields.push_back(std::move(z));
    }
    zh.rows_in_window = zh.dates.size();
    return calib::fit_g2pp_history(zh, o.fit);
}

namespace {

DateResult process_date(const CurveHistory& h, const BacktestOptions& o, const std::vector<std::size_t>& fidx,
                        std::size_t j) {
    DateResult res;
    const std::size_t idx = fidx[j];
    const CivilDate d = h.dates[idx];
    res.fit.date = d;
    res.fit.date_index = idx;
    model::G2ppParams params;
    try {
        const auto fit = fit_point_in_time(h, idx, o);
        res.fit.params = fit.params;
        res.fit.rmse_corr = fit.rmse_corr;
        res.fit.n_obs = fit.n_obs;
        res.fit.status = fit.status;
        params = fit.params;
        params.sigma *= o.vol_scale;
        params.eta *= o.vol_scale;
        params.validate();
    } catch (const std::exception& e) {
        res.fit.error = e.what();
        return res;
    }
    const model::G2pp model(h.curves[idx], params);
    const auto& c0 = h.curves[idx];
    res.fit.ok = true;

    for (std::size_t hi = 0; hi < o.horizons_days.size(); ++hi) {
        const int hd = o.horizons_days[hi];
        const CivilDate target = add_days(d, hd);
        const std::size_t ih = h.first_on_or_after(target);
        if (ih >= h.size()) continue; // horizon date beyond the data
        const CivilDate hdate = h.dates[ih];
        const double hy = market::act365f(d, hdate);
        const auto& ch = h.curves[ih];
        const auto cov = state_covariance(params, hy);

        auto emit = [&](std::size_t vi, std::size_t si, const std::string& subject, double realised, double pit,
                         bool saturated = false) {
            Keyed k;
            k.vi = vi;
            k.si = si;
            k.hi = hi;
            k.row = {o.variants[vi], subject, hd, j, d, hdate, hy, realised, pit, j % horizon_stride(hd, o.spacing_days) == 0, saturated};
            res.rows.push_back(std::move(k));
        };

        // Risk-factor PITs: exact normal cdf of the realised zero yield.
        for (std::size_t vi = 0; vi < o.variants.size(); ++vi)
            for (std::size_t ti = 0; ti < o.yield_tenors.size(); ++ti) {
                const double tau = o.yield_tenors[ti];
                const auto f = zero_yield_forecast(model, o.variants[vi], hy, tau);
                const double z = -std::log(ch.df(tau)) / tau;
                emit(vi, ti, "zero_" + tenor_name(tau), z, math::norm_cdf((z - f.mean) / f.sd));
            }

        if (o.swap_tenors.empty()) continue;

        // Portfolio PITs: N draws of (x(h), y(h)), seeded by (seed, date index, horizon index) only.
        std::mt19937_64 gen(splitmix64(o.seed ^ splitmix64(static_cast<std::uint64_t>(j) * 64 + hi + 1)));
        std::vector<double> xs(o.n_paths), ys(o.n_paths);
        const double sx = std::sqrt(cov.vxx), l10 = cov.vxy / sx, l11 = std::sqrt(cov.vyy - l10 * l10);
        for (std::size_t p = 0; p < o.n_paths; ++p) {
            // (r >> 11 + 0.5) 2^-53 in (0, 1): inverse-cdf normals, independent of the standard library's distributions.
            const double z1 = math::inv_norm_cdf((static_cast<double>(gen() >> 11) + 0.5) * 0x1.0p-53);
            const double z2 = math::inv_norm_cdf((static_cast<double>(gen() >> 11) + 0.5) * 0x1.0p-53);
            xs[p] = sx * z1;
            ys[p] = l10 * z1 + l11 * z2;
        }
        const int i0 = static_cast<int>(std::floor(hy)) + 1; // first payment strictly after h (ex-coupon)
        const double df0_1 = c0.df(1.0);
        const double ba_a = model.params().a, ba_b = model.params().b;
        for (std::size_t si = 0; si < o.swap_tenors.size(); ++si) {
            const int T = o.swap_tenors[si];
            if (i0 > T) continue;
            const std::size_t m = static_cast<std::size_t>(T - i0 + 1);
            const double K = par_swap_rate(c0, T);
            // realised value: same swap on the curve of the horizon date
            std::vector<double> dfs(m);
            for (std::size_t k = 0; k < m; ++k) dfs[k] = ch.df(static_cast<double>(i0 + static_cast<int>(k)) - hy);
            const double realised = payer_swap_value(dfs, i0, T, K, df0_1);
            for (std::size_t vi = 0; vi < o.variants.size(); ++vi) {
                std::vector<model::ZcbCoeffs> zc(m);
                std::vector<double> p0(m), ba(m), bb(m);
                for (std::size_t k = 0; k < m; ++k) {
                    const double t = static_cast<double>(i0 + static_cast<int>(k));
                    if (o.variants[vi] == DriftVariant::RnDrift) zc[k] = model.zcb_coeffs(hy, t);
                    else {
                        p0[k] = c0.df(t - hy);
                        ba[k] = model::B(ba_a, t - hy);
                        bb[k] = model::B(ba_b, t - hy);
                    }
                }
                std::size_t less = 0, equal = 0;
                for (std::size_t p = 0; p < o.n_paths; ++p) {
                    if (o.variants[vi] == DriftVariant::RnDrift)
                        for (std::size_t k = 0; k < m; ++k) dfs[k] = zc[k](xs[p], ys[p]);
                    else
                        for (std::size_t k = 0; k < m; ++k) dfs[k] = p0[k] * std::exp(-ba[k] * xs[p] - bb[k] * ys[p]);
                    const double v = payer_swap_value(dfs, i0, T, K, df0_1);
                    if (v < realised) ++less;
                    else if (v == realised) ++equal;
                }
                // Mid-rank PIT (mc_pit): strictly inside (0, 1), so a realised value outside all N draws gives
                // 0.5/(N+1) or 1 - 0.5/(N+1) rather than exactly 0 or 1, which the Anderson-Darling log terms
                // would turn into a -34.5 contribution from a single row. Such rows are flagged `saturated`.
                const double pit = mc_pit(less, equal, o.n_paths);
                const bool saturated = (less == 0 && equal == 0) || less == o.n_paths;
                emit(vi, o.yield_tenors.size() + si, "payer_" + std::to_string(T) + "y", realised, pit, saturated);
            }
        }
    }
    return res;
}

} // namespace

BacktestResult run_backtest(const CurveHistory& history, const BacktestOptions& options) {
    validate_options(options);
    BacktestResult out;
    const auto fidx = forecast_date_indices(history, options);
    for (auto i : fidx) out.forecast_dates.push_back(history.dates[i]);

    std::vector<DateResult> results(fidx.size());
#ifdef _OPENMP
    const int nt = options.n_threads > 0 ? options.n_threads : omp_get_max_threads();
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt)
#endif
    for (long j = 0; j < static_cast<long>(fidx.size()); ++j)
        results[static_cast<std::size_t>(j)] = process_date(history, options, fidx, static_cast<std::size_t>(j));

    if (!results.empty() &&
        std::none_of(results.begin(), results.end(), [](const DateResult& r) { return r.fit.ok; }))
        throw std::invalid_argument("run_backtest: all " + std::to_string(results.size()) +
                                    " point-in-time fits failed (first error: " + results.front().fit.error +
                                    "); the history or lookback_days is too short for any fit.");

    std::vector<Keyed> all;
    for (auto& r : results) {
        out.fits.push_back(std::move(r.fit));
        for (auto& k : r.rows) all.push_back(std::move(k));
    }
    std::stable_sort(all.begin(), all.end(), [](const Keyed& a, const Keyed& b) {
        return std::tie(a.vi, a.si, a.hi, a.row.forecast_index) < std::tie(b.vi, b.si, b.hi, b.row.forecast_index);
    });

    for (std::size_t s = 0; s < all.size();) {
        std::size_t e = s;
        std::vector<double> u;
        std::size_t n_sat = 0;
        while (e < all.size() && all[e].vi == all[s].vi && all[e].si == all[s].si && all[e].hi == all[s].hi) {
            if (all[e].row.in_test) {
                u.push_back(all[e].row.pit);
                if (all[e].row.saturated) ++n_sat;
            }
            ++e;
        }
        StatRow st;
        st.variant = all[s].row.variant;
        st.subject = all[s].row.subject;
        st.horizon_days = all[s].row.horizon_days;
        st.n_all = e - s;
        st.stride = horizon_stride(st.horizon_days, options.spacing_days);
        st.n = u.size();
        st.n_saturated = n_sat;
        const double nan = std::numeric_limits<double>::quiet_NaN();
        if (u.size() >= options.min_test_obs) {
            st.ad = anderson_darling_test(u);
            st.ks = ks_test(u);
            st.cvm = cramer_von_mises_test(u);
            st.lower = lower_exceedance_test(u);
            st.upper = upper_exceedance_test(u);
            st.light = traffic_light(st.ad.p_value);
        } else {
            st.ad = st.ks = st.cvm = {nan, nan, u.size()};
            st.lower = st.upper = {u.size(), 0, static_cast<double>(u.size()) * 0.01, nan};
            st.light = Light::NotTested;
        }
        out.stats.push_back(std::move(st));
        s = e;
    }
    for (auto& k : all) out.pits.push_back(std::move(k.row));
    return out;
}

Score score(const std::vector<StatRow>& stats, DriftVariant variant, const std::string& prefix) {
    Score s;
    for (const auto& r : stats) {
        if (r.variant != variant || r.subject.compare(0, prefix.size(), prefix) != 0) continue;
        switch (r.light) {
        case Light::Green: ++s.green; break;
        case Light::Amber: ++s.amber; break;
        case Light::Red: ++s.red; break;
        case Light::NotTested: ++s.not_tested; break;
        }
    }
    return s;
}

} // namespace ccr::backtest
