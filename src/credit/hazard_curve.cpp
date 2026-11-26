#include "ccr/credit/hazard_curve.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace ccr::credit {

namespace {

constexpr double kPremiumPeriod = 0.25;     // years between premium dates
constexpr double kProtectionStep = 1.0 / 52; // longest protection sub-step, years
constexpr double kRepriceTol = 1e-10;        // of notional
constexpr double kLambdaMax = 50.0;          // upper end of the bootstrap bracket (5000% hazard)

std::string num(double v) {
    std::ostringstream o;
    o << v;
    return o.str();
}

// Brent's method on [a, b] with f(a) <= 0 <= f(b); returns when |f| < ftol or the bracket is below xtol.
template <class F>
double brent(F&& f, double a, double b, double fa, double fb, double ftol, double xtol) {
    if (std::abs(fa) < ftol) return a;
    if (std::abs(fb) < ftol) return b;
    double c = a, fc = fa, d = b - a, e = d;
    for (int it = 0; it < 200; ++it) {
        if ((fb > 0.0) == (fc > 0.0)) {
            c = a;
            fc = fa;
            d = e = b - a;
        }
        if (std::abs(fc) < std::abs(fb)) {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        const double tol = 2.0 * std::numeric_limits<double>::epsilon() * std::abs(b) + 0.5 * xtol;
        const double m = 0.5 * (c - b);
        if (std::abs(m) <= tol || std::abs(fb) < ftol) return b;
        if (std::abs(e) < tol || std::abs(fa) <= std::abs(fb)) {
            d = e = m; // bisection
        } else {
            double p, q;
            const double s = fb / fa;
            if (a == c) { // secant
                p = 2.0 * m * s;
                q = 1.0 - s;
            } else { // inverse quadratic
                const double qq = fa / fc, r = fb / fc;
                p = s * (2.0 * m * qq * (qq - r) - (b - a) * (r - 1.0));
                q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if (p > 0.0) q = -q;
            p = std::abs(p);
            if (2.0 * p < std::min(3.0 * m * q - std::abs(tol * q), std::abs(e * q))) {
                e = d;
                d = p / q;
            } else {
                d = e = m;
            }
        }
        a = b;
        fa = fb;
        b += std::abs(d) > tol ? d : (m > 0.0 ? tol : -tol);
        fb = f(b);
    }
    return b;
}

} // namespace

// ---- HazardCurve ---------------------------------------------------------------------------------

HazardCurve::HazardCurve() : times_{1.0}, hazards_{0.0}, cum_{0.0} {}

HazardCurve::HazardCurve(std::vector<double> times, std::vector<double> hazards, double recovery)
    : times_(std::move(times)), hazards_(std::move(hazards)), recovery_(recovery) {
    if (times_.empty() || times_.size() != hazards_.size())
        throw std::invalid_argument("HazardCurve: times and hazards must be non-empty and of the same size.");
    double prev = 0.0;
    for (std::size_t k = 0; k < times_.size(); ++k) {
        if (!(std::isfinite(times_[k]) && times_[k] > prev))
            throw std::invalid_argument("HazardCurve: times must be finite, > 0 and strictly increasing (index " +
                                        std::to_string(k) + ").");
        if (!(std::isfinite(hazards_[k]) && hazards_[k] >= 0.0))
            throw std::invalid_argument("HazardCurve: hazards must be finite and >= 0 (index " + std::to_string(k) + ").");
        prev = times_[k];
    }
    if (!(std::isfinite(recovery_) && recovery_ >= 0.0 && recovery_ <= 1.0))
        throw std::invalid_argument("HazardCurve: recovery must be in [0, 1].");
    cum_.resize(times_.size());
    double h = 0.0, t = 0.0;
    for (std::size_t k = 0; k < times_.size(); ++k) {
        h += hazards_[k] * (times_[k] - t);
        t = times_[k];
        cum_[k] = h;
    }
}

HazardCurve HazardCurve::flat(double hazard, double recovery) { return HazardCurve({1.0}, {hazard}, recovery); }

double HazardCurve::cum_hazard(double t) const {
    if (!(std::isfinite(t) && t >= 0.0)) throw std::invalid_argument("HazardCurve: time must be finite and >= 0.");
    const std::size_t m = times_.size();
    const std::size_t k = static_cast<std::size_t>(std::lower_bound(times_.begin(), times_.end(), t) - times_.begin());
    if (k == m) return cum_.back() + hazards_.back() * (t - times_.back());
    const double prev_t = k == 0 ? 0.0 : times_[k - 1];
    const double prev_h = k == 0 ? 0.0 : cum_[k - 1];
    return prev_h + hazards_[k] * (t - prev_t);
}

double HazardCurve::survival(double t) const { return std::exp(-cum_hazard(t)); }

double HazardCurve::default_prob(double t1, double t2) const {
    if (!(t1 <= t2)) throw std::invalid_argument("HazardCurve::default_prob: t1 must be <= t2.");
    return survival(t1) - survival(t2);
}

double HazardCurve::hazard(double t) const {
    if (!(std::isfinite(t) && t >= 0.0)) throw std::invalid_argument("HazardCurve: time must be finite and >= 0.");
    const std::size_t k = static_cast<std::size_t>(std::upper_bound(times_.begin(), times_.end(), t) - times_.begin());
    return k == times_.size() ? hazards_.back() : hazards_[k];
}

// ---- CDS pricing ----------------------------------------------------------------------------------

CdsLegs cds_legs(const curve::DiscountCurve& disc, const HazardCurve& hz, double tenor) {
    if (!(std::isfinite(tenor) && tenor > 0.0)) throw std::invalid_argument("cds_legs: tenor must be finite and > 0.");
    const std::size_t n = static_cast<std::size_t>(std::ceil(tenor / kPremiumPeriod - 1e-9));
    double annuity = 0.0, protection = 0.0;
    double t0 = 0.0, s0 = 1.0;
    for (std::size_t i = 1; i <= std::max<std::size_t>(n, 1); ++i) {
        const double t1 = std::min(kPremiumPeriod * static_cast<double>(i), tenor);
        const double alpha = t1 - t0;
        const double s1 = hz.survival(t1);
        annuity += alpha * disc.df(t1) * s1 + 0.5 * alpha * disc.df(0.5 * (t0 + t1)) * (s0 - s1);
        const std::size_t m = std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(alpha / kProtectionStep - 1e-9)));
        const double du = alpha / static_cast<double>(m);
        double u0 = t0, su0 = s0;
        for (std::size_t j = 1; j <= m; ++j) {
            const double u1 = j == m ? t1 : t0 + du * static_cast<double>(j);
            const double su1 = j == m ? s1 : hz.survival(u1);
            protection += disc.df(0.5 * (u0 + u1)) * (su0 - su1);
            u0 = u1;
            su0 = su1;
        }
        t0 = t1;
        s0 = s1;
    }
    return {(1.0 - hz.recovery()) * protection, annuity};
}

double cds_value(const curve::DiscountCurve& disc, const HazardCurve& hz, double tenor, double spread) {
    const auto l = cds_legs(disc, hz, tenor);
    return l.protection - spread * l.annuity;
}

double cds_par_spread(const curve::DiscountCurve& disc, const HazardCurve& hz, double tenor) {
    const auto l = cds_legs(disc, hz, tenor);
    return l.protection / l.annuity;
}

// ---- bootstrap -------------------------------------------------------------------------------------

HazardCurve bootstrap_hazard_curve(const curve::DiscountCurve& disc, std::span<const CdsQuote> quotes, double recovery) {
    if (disc.empty()) throw std::invalid_argument("bootstrap_hazard_curve: empty discount curve.");
    if (quotes.empty()) throw std::invalid_argument("bootstrap_hazard_curve: no CDS quotes.");
    if (!(std::isfinite(recovery) && recovery >= 0.0 && recovery < 1.0))
        throw std::invalid_argument("bootstrap_hazard_curve: recovery must be in [0, 1).");
    double prev = 0.0;
    for (const auto& q : quotes) {
        if (!(std::isfinite(q.tenor) && q.tenor > prev))
            throw std::invalid_argument("bootstrap_hazard_curve: tenors must be finite, > 0 and strictly increasing (tenor " +
                                        num(q.tenor) + "y).");
        if (!std::isfinite(q.spread_bp))
            throw std::invalid_argument("bootstrap_hazard_curve: non-finite spread at tenor " + num(q.tenor) + "y.");
        prev = q.tenor;
    }

    std::vector<double> times, hazards;
    for (const auto& q : quotes) {
        const double s = q.spread_bp * 1e-4;
        times.push_back(q.tenor);
        hazards.push_back(0.0);
        const auto value = [&](double lambda) {
            hazards.back() = lambda;
            return cds_value(disc, HazardCurve(times, hazards, recovery), q.tenor, s);
        };
        const double f0 = value(0.0);
        if (f0 > kRepriceTol)
            throw std::invalid_argument("bootstrap_hazard_curve: no non-negative hazard rate reprices the " + num(q.tenor) +
                                        "y CDS (spread " + num(q.spread_bp) +
                                        " bp): the protection leg is already worth more than the premium at zero hazard "
                                        "on this interval (negative spread or an inverted spread curve: arbitrage).");
        double lambda = 0.0;
        if (f0 < -kRepriceTol) {
            const double fmax = value(kLambdaMax);
            if (fmax < 0.0)
                throw std::invalid_argument("bootstrap_hazard_curve: the " + num(q.tenor) + "y CDS (spread " +
                                            num(q.spread_bp) + " bp) needs a hazard rate above " + num(kLambdaMax) + ".");
            lambda = brent(value, 0.0, kLambdaMax, f0, fmax, 1e-14, 1e-15);
        }
        const double err = std::abs(value(lambda));
        if (err > kRepriceTol)
            throw std::runtime_error("bootstrap_hazard_curve: the " + num(q.tenor) + "y CDS does not reprice (error " +
                                     num(err) + " of notional).");
        hazards.back() = lambda;
    }
    return HazardCurve(std::move(times), std::move(hazards), recovery);
}

double max_reprice_error(const curve::DiscountCurve& disc, const HazardCurve& hz, std::span<const CdsQuote> quotes) {
    double e = 0.0;
    for (const auto& q : quotes) e = std::max(e, std::abs(cds_value(disc, hz, q.tenor, q.spread_bp * 1e-4)));
    return e;
}

std::vector<CdsQuote> bump_quotes(std::span<const CdsQuote> quotes, std::size_t index, double bump_bp) {
    std::vector<CdsQuote> out(quotes.begin(), quotes.end());
    for (std::size_t k = 0; k < out.size(); ++k)
        if (index >= out.size() || k == index) out[k].spread_bp += bump_bp;
    return out;
}

} // namespace ccr::credit
