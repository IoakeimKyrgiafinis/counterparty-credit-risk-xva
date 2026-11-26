#include "ccr/market/treasury_history.hpp"

#include "ccr/curve/discount_curve.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace ccr::market {

namespace {

// Treasury column label -> tenor in years.
double tenor_of_label(const std::string& s) {
    static const std::map<std::string, double> k{
        {"1M", 1.0 / 12}, {"2M", 2.0 / 12}, {"3M", 3.0 / 12}, {"4M", 4.0 / 12}, {"6M", 6.0 / 12},
        {"1Y", 1.0},      {"2Y", 2.0},      {"3Y", 3.0},      {"5Y", 5.0},      {"7Y", 7.0},
        {"10Y", 10.0},    {"20Y", 20.0},    {"30Y", 30.0}};
    const auto it = k.find(s);
    return it == k.end() ? -1.0 : it->second;
}

std::vector<std::string> split(const std::string& line) {
    std::vector<std::string> out;
    std::stringstream ss(line);
    std::string cell;
    while (std::getline(ss, cell, ',')) out.push_back(cell);
    if (!line.empty() && line.back() == ',') out.emplace_back();
    return out;
}

} // namespace

ZeroYieldHistory load_treasury_zero_history(const std::string& path, const std::vector<double>& tenors,
                                            const CivilDate& from, const CivilDate& to) {
    if (tenors.empty()) throw std::invalid_argument("load_treasury_zero_history: no tenors requested.");
    for (double t : tenors)
        if (!(t > 0.0) || !std::isfinite(t))
            throw std::invalid_argument("load_treasury_zero_history: tenors must be finite and > 0.");
    const double t_max = *std::max_element(tenors.begin(), tenors.end());
    const long d_from = days_from_civil(from), d_to = days_from_civil(to);

    std::ifstream in(path);
    if (!in) throw std::invalid_argument("Cannot open Treasury history file: " + path);
    std::string line;
    int line_no = 0;
    int date_col = -1;
    std::vector<std::pair<int, double>> tenor_cols; // (column, tenor years)
    ZeroYieldHistory out;
    out.tenors = tenors;
    while (std::getline(in, line)) {
        ++line_no;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.find_first_not_of(" \t") == std::string::npos) continue;
        const auto cells = split(line);
        if (date_col < 0) { // header
            for (int c = 0; c < static_cast<int>(cells.size()); ++c) {
                if (cells[c] == "date") date_col = c;
                else if (const double t = tenor_of_label(cells[c]); t > 0.0) tenor_cols.emplace_back(c, t);
            }
            if (date_col < 0) throw std::invalid_argument(path + ": no 'date' column in the header.");
            std::sort(tenor_cols.begin(), tenor_cols.end(), [](auto& x, auto& y) { return x.second < y.second; });
            continue;
        }
        const auto where = path + ":" + std::to_string(line_no);
        if (date_col >= static_cast<int>(cells.size())) throw std::invalid_argument(where + ": missing date.");
        CivilDate d;
        try {
            d = parse_iso_date(cells[date_col]);
        } catch (const std::invalid_argument&) {
            throw std::invalid_argument(where + ": bad date '" + cells[date_col] + "'.");
        }
        const long dn = days_from_civil(d);
        if (dn < d_from || dn > d_to) continue;
        ++out.rows_in_window;
        std::vector<double> ts, ys;
        for (const auto& [c, t] : tenor_cols) {
            if (c >= static_cast<int>(cells.size())) continue;
            const auto& s = cells[c];
            if (s.find_first_not_of(" \t") == std::string::npos) continue; // missing tenor
            try {
                std::size_t pos = 0;
                const double v = std::stod(s, &pos);
                if (s.find_first_not_of(" \t", pos) != std::string::npos || !std::isfinite(v))
                    throw std::invalid_argument("trailing");
                ts.push_back(t);
                ys.push_back(v / 100.0);
            } catch (const std::exception&) {
                throw std::invalid_argument(where + ": not a number: '" + s + "'.");
            }
        }
        if (ts.empty() || ts.back() + 1e-9 < t_max) {
            ++out.rows_skipped;
            continue;
        }
        try {
            const auto curve = curve::bootstrap_par_curve(ts, ys, 2);
            std::vector<double> z;
            z.reserve(tenors.size());
            for (double t : tenors) z.push_back(-std::log(curve.df(t)) / t);
            if (!out.dates.empty() && !(days_from_civil(out.dates.back()) < dn))
                throw std::invalid_argument(where + ": dates are not strictly ascending.");
            out.dates.push_back(d);
            out.yields.push_back(std::move(z));
        } catch (const std::invalid_argument& e) {
            if (std::string(e.what()).find("ascending") != std::string::npos) throw;
            ++out.rows_skipped; // bootstrap rejected the row (e.g. negative bill yield)
        }
    }
    if (date_col < 0) throw std::invalid_argument(path + ": empty file.");
    return out;
}

} // namespace ccr::market
