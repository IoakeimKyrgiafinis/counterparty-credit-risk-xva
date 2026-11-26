#pragma once
#include <cmath>
#include <stdexcept>
#include <string>

namespace ccr::collateral {

// One business day in years (ACT/365F calendar year of 252 business days): the unit of the MPoR and of
// the remargining period.
inline constexpr double kBusinessDay = 1.0 / 252.0;

// Credit support annex terms of one netting set (variation margin only). Amounts are in currency units.
// Sign convention: V > 0 means the counterparty owes us; a collateral balance C > 0 means we hold collateral.
struct Csa {
    double threshold_cpty{0.0};  // H_cpty: exposure to the counterparty we accept uncollateralised (>= 0)
    double threshold_own{0.0};   // H_own: exposure the counterparty accepts to us (>= 0), used if two_way
    double mta{0.0};             // minimum transfer amount (>= 0): smaller calls are not made
    double independent_amount{0.0}; // IA, signed: > 0 received (we hold it), < 0 posted; no threshold / MTA / rounding
    double rounding{0.0};        // transfer amounts are rounded to a multiple of this (0 = no rounding)
    double mpor_years{10.0 * kBusinessDay};            // margin period of risk (>= 0), default 10 business days
    double margin_frequency_years{kBusinessDay};       // remargining period (>= 0), default daily
    bool two_way{true};          // false: we never post (one-way CSA, only the counterparty posts)
};

// Throws std::invalid_argument naming the offending field unless every amount and time is finite
// (IA may be negative) and thresholds, MTA, rounding, MPoR and margin frequency are >= 0.
inline void validate_csa(const Csa& c) {
    const auto nonneg = [](double v, const char* name) {
        if (!(std::isfinite(v) && v >= 0.0))
            throw std::invalid_argument(std::string("Csa: ") + name + " must be finite and >= 0.");
    };
    nonneg(c.threshold_cpty, "threshold_cpty");
    nonneg(c.threshold_own, "threshold_own");
    nonneg(c.mta, "mta");
    nonneg(c.rounding, "rounding");
    nonneg(c.mpor_years, "mpor_years");
    nonneg(c.margin_frequency_years, "margin_frequency_years");
    if (!std::isfinite(c.independent_amount))
        throw std::invalid_argument("Csa: independent_amount must be finite.");
}

} // namespace ccr::collateral
