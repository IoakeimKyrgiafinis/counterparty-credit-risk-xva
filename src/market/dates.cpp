#include "ccr/market/dates.hpp"

#include <cctype>
#include <stdexcept>

namespace ccr::market {

namespace {

// Parse a run of min_digits..max_digits digits starting at pos and advance pos. Returns -1 when
// fewer than min_digits digits are present.
int read_digits(const std::string& s, std::size_t& pos, std::size_t min_digits, std::size_t max_digits) {
    std::size_t n = 0;
    int v = 0;
    while (pos < s.size() && n < max_digits && std::isdigit(static_cast<unsigned char>(s[pos]))) {
        v = v * 10 + (s[pos] - '0');
        ++pos;
        ++n;
    }
    return n >= min_digits ? v : -1;
}

[[noreturn]] void bad(const std::string& what, const std::string& s) {
    throw std::invalid_argument("Invalid " + what + " date: '" + s + "'");
}

} // namespace

bool is_leap_year(int y) noexcept { return (y % 4 == 0 && y % 100 != 0) || y % 400 == 0; }

int days_in_month(int year, int month) {
    static constexpr int dim[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    if (month < 1 || month > 12) throw std::invalid_argument("Invalid month: " + std::to_string(month));
    return month == 2 && is_leap_year(year) ? 29 : dim[month - 1];
}

void validate(const CivilDate& d) {
    if (d.month < 1 || d.month > 12 || d.day < 1 || d.day > days_in_month(d.year, d.month))
        throw std::invalid_argument("Invalid date: " + std::to_string(d.year) + "-" + std::to_string(d.month) + "-" +
                                    std::to_string(d.day));
}

CivilDate parse_iso_date(const std::string& s) {
    std::size_t pos = 0;
    const int y = read_digits(s, pos, 4, 4);
    if (y < 0 || pos >= s.size() || s[pos++] != '-') bad("ISO (YYYY-MM-DD)", s);
    const int m = read_digits(s, pos, 2, 2);
    if (m < 0 || pos >= s.size() || s[pos++] != '-') bad("ISO (YYYY-MM-DD)", s);
    const int d = read_digits(s, pos, 2, 2);
    if (d < 0 || pos != s.size()) bad("ISO (YYYY-MM-DD)", s);
    const CivilDate out{y, m, d};
    try {
        validate(out);
    } catch (const std::invalid_argument&) {
        bad("ISO (YYYY-MM-DD)", s);
    }
    return out;
}

CivilDate parse_us_date(const std::string& s) {
    std::size_t pos = 0;
    const int m = read_digits(s, pos, 1, 2);
    if (m < 0 || pos >= s.size() || s[pos++] != '/') bad("US (MM/DD/YYYY)", s);
    const int d = read_digits(s, pos, 1, 2);
    if (d < 0 || pos >= s.size() || s[pos++] != '/') bad("US (MM/DD/YYYY)", s);
    const int y = read_digits(s, pos, 4, 4);
    if (y < 0 || pos != s.size()) bad("US (MM/DD/YYYY)", s);
    const CivilDate out{y, m, d};
    try {
        validate(out);
    } catch (const std::invalid_argument&) {
        bad("US (MM/DD/YYYY)", s);
    }
    return out;
}

std::string to_iso(const CivilDate& d) {
    auto pad = [](int v, std::size_t w) {
        std::string t = std::to_string(v);
        return std::string(t.size() < w ? w - t.size() : 0, '0') + t;
    };
    return pad(d.year, 4) + "-" + pad(d.month, 2) + "-" + pad(d.day, 2);
}

long days_from_civil(const CivilDate& d) {
    validate(d);
    const long y = d.year - (d.month <= 2 ? 1 : 0);
    const long era = (y >= 0 ? y : y - 399) / 400;
    const long yoe = y - era * 400;                                                  // [0, 399]
    const long doy = (153 * (d.month + (d.month > 2 ? -3 : 9)) + 2) / 5 + d.day - 1; // [0, 365]
    const long doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;                          // [0, 146096]
    return era * 146097 + doe - 719468;
}

CivilDate civil_from_days(long z) {
    z += 719468;
    const long era = (z >= 0 ? z : z - 146096) / 146097;
    const long doe = z - era * 146097;                                      // [0, 146096]
    const long yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365; // [0, 399]
    const long y = yoe + era * 400;
    const long doy = doe - (365 * yoe + yoe / 4 - yoe / 100); // [0, 365]
    const long mp = (5 * doy + 2) / 153;                      // [0, 11]
    const long d = doy - (153 * mp + 2) / 5 + 1;              // [1, 31]
    const long m = mp + (mp < 10 ? 3 : -9);                   // [1, 12]
    return {static_cast<int>(y + (m <= 2 ? 1 : 0)), static_cast<int>(m), static_cast<int>(d)};
}

long days_between(const CivilDate& d0, const CivilDate& d1) { return days_from_civil(d1) - days_from_civil(d0); }

double act365f(const CivilDate& d0, const CivilDate& d1) { return static_cast<double>(days_between(d0, d1)) / 365.0; }

} // namespace ccr::market
