#pragma once
#include "ccr/curve/discount_curve.hpp"

#include <map>
#include <span>
#include <string>
#include <vector>

namespace ccr::credit {

// Piecewise-constant hazard rate curve. The hazard is lambda_k on (T_{k-1}, T_k], T_0 = 0, for the
// right ends T_1 < ... < T_m given at construction, and lambda_m is extended flat beyond T_m. The
// survival probability is S(t) = exp(-H(t)), H(t) = int_0^t lambda (continuous, piecewise linear).
// The curve also carries the recovery rate R used for the loss given default 1 - R.
class HazardCurve {
public:
    // Zero hazard (S = 1), recovery 0.4.
    HazardCurve();
    // times: strictly increasing, finite, all > 0 (right ends of the intervals). hazards: finite, >= 0,
    // same size as times (and non-empty). recovery in [0, 1]. Throws std::invalid_argument naming the input.
    HazardCurve(std::vector<double> times, std::vector<double> hazards, double recovery = 0.4);
    // Constant hazard h >= 0.
    [[nodiscard]] static HazardCurve flat(double hazard, double recovery = 0.4);

    // Survival probability P(tau > t), t >= 0 (S(0) = 1). Throws std::invalid_argument for t < 0 or non-finite t.
    [[nodiscard]] double survival(double t) const;
    // P(t1 < tau <= t2) = S(t1) - S(t2), 0 <= t1 <= t2.
    [[nodiscard]] double default_prob(double t1, double t2) const;
    // Hazard rate at t, right-continuous (at a right end T_k it returns lambda_{k+1}).
    [[nodiscard]] double hazard(double t) const;
    // Cumulative hazard H(t) = -ln S(t).
    [[nodiscard]] double cum_hazard(double t) const;

    [[nodiscard]] double recovery() const noexcept { return recovery_; }
    [[nodiscard]] const std::vector<double>& times() const noexcept { return times_; }
    [[nodiscard]] const std::vector<double>& hazards() const noexcept { return hazards_; }

private:
    std::vector<double> times_;   // right ends T_k
    std::vector<double> hazards_; // lambda_k on (T_{k-1}, T_k]
    std::vector<double> cum_;     // H(T_k)
    double recovery_{0.4};
};

// A par CDS quote: tenor in years (ACT/365F year fractions from the valuation date), par spread in basis points.
struct CdsQuote {
    double tenor{};
    double spread_bp{};
};

// ---- CDS pricing (conventions of Phase 5, E1) ---------------------------------------------------------
//
// A CDS of the given tenor with unit notional. Premium dates every 0.25 y up to the tenor (a shorter last
// period if the tenor is not a multiple of 0.25). With P the discount curve, S the survival function,
// periods i = 1..n with accrual alpha_i = t_i - t_{i-1}, midpoint t_i*:
//   risky annuity  A  = sum_i alpha_i P(t_i) S(t_i) + sum_i (alpha_i / 2) P(t_i*) [S(t_{i-1}) - S(t_i)]
//                       (premium paid at the end of the period, plus accrual on default, mid-period approx.);
//   protection leg Pr = (1 - R) sum_j P(u_j*) [S(u_{j-1}) - S(u_j)]
//                       over sub-steps u_j of at most 1/52 y inside each premium period, u_j* the sub-step midpoint.
// Value to the protection buyer: Pr - s A (s the running spread, decimal). The par spread is Pr / A.
struct CdsLegs {
    double protection{}; // Pr
    double annuity{};    // A (risky annuity, accrual on default included)
};
[[nodiscard]] CdsLegs cds_legs(const curve::DiscountCurve& disc, const HazardCurve& hz, double tenor);
// Pr - spread * A, spread a decimal (0.01 = 100 bp).
[[nodiscard]] double cds_value(const curve::DiscountCurve& disc, const HazardCurve& hz, double tenor, double spread);
// Pr / A as a decimal.
[[nodiscard]] double cds_par_spread(const curve::DiscountCurve& disc, const HazardCurve& hz, double tenor);

// Sequential bootstrap of a hazard curve from par CDS quotes. One constant hazard per tenor interval
// (T_{k-1}, T_k], solved with a bracketed root finder on [0, lambda_max] so that the k-th quote reprices to
// zero (|value| <= 1e-10 of notional; checked, std::runtime_error otherwise); the hazard is flat after the
// last tenor. Tenors must be strictly increasing and > 0, spreads finite, recovery in [0, 1).
// Throws std::invalid_argument naming the tenor when no hazard >= 0 reprices a quote (arbitrage: the
// protection leg at zero hazard on the interval already is worth more than the premium, i.e. the spread
// term structure is too steeply inverted or the spread is negative) or the spread needs a hazard above lambda_max.
[[nodiscard]] HazardCurve bootstrap_hazard_curve(const curve::DiscountCurve& disc, std::span<const CdsQuote> quotes,
                                                 double recovery = 0.4);

// Largest absolute value of cds_value over the quotes (decimal, per unit notional): the repricing error.
[[nodiscard]] double max_reprice_error(const curve::DiscountCurve& disc, const HazardCurve& hz,
                                       std::span<const CdsQuote> quotes);

// Quotes with the spread of quote `index` raised by `bump_bp` basis points (index >= quotes.size() bumps all).
[[nodiscard]] std::vector<CdsQuote> bump_quotes(std::span<const CdsQuote> quotes, std::size_t index, double bump_bp);

// CSV loader for CDS quotes. Header `name,tenor_years,par_spread_bp` (the format of the Phase 1b proxy
// file); blank lines and lines starting with '#' are skipped. Returns name -> quotes sorted by tenor.
// Throws std::invalid_argument on a missing file, wrong header, malformed row (message names file and
// line), a non-finite or non-positive tenor / non-finite spread, a duplicated (name, tenor) or no rows.
[[nodiscard]] std::map<std::string, std::vector<CdsQuote>> load_cds_spreads_csv(const std::string& path);

} // namespace ccr::credit
