#pragma once
#include <string>

namespace ccr::market {

// Proleptic Gregorian calendar date (no time zone, no holiday calendar).
struct CivilDate {
    int year{};
    int month{}; // 1..12
    int day{};   // 1..days_in_month

    friend bool operator==(const CivilDate&, const CivilDate&) = default;
};

[[nodiscard]] bool is_leap_year(int year) noexcept;
[[nodiscard]] int days_in_month(int year, int month); // throws std::invalid_argument for month outside 1..12

// Throw std::invalid_argument (message names the input) when a field is out of range.
void validate(const CivilDate& d);

// Parsers: strict, the whole string must match; 1-2 digit month/day accepted for the US format.
// Throw std::invalid_argument naming the offending input.
[[nodiscard]] CivilDate parse_iso_date(const std::string& s); // "YYYY-MM-DD"
[[nodiscard]] CivilDate parse_us_date(const std::string& s);  // "MM/DD/YYYY" (Eris files)
[[nodiscard]] std::string to_iso(const CivilDate& d);

// Days since 1970-01-01 (Howard Hinnant's days_from_civil / civil_from_days algorithms).
[[nodiscard]] long days_from_civil(const CivilDate& d);
[[nodiscard]] CivilDate civil_from_days(long days);

// d1 - d0 in days (negative when d1 is before d0).
[[nodiscard]] long days_between(const CivilDate& d0, const CivilDate& d1);
// ACT/365F year fraction from d0 to d1: days / 365 (leap days count as ordinary days).
[[nodiscard]] double act365f(const CivilDate& d0, const CivilDate& d1);

} // namespace ccr::market
