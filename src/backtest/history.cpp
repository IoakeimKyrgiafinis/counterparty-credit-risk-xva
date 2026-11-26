#include "ccr/backtest/history.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace ccr::backtest {

using market::CivilDate;

namespace {

// Same column labels and CSV splitting as market::load_treasury_zero_history (kept private there).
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

market::ZeroYieldHistory CurveHistory::zero_yields(const std::vector<double>& tenors) const {
    if (tenors.empty()) throw std::invalid_argument("CurveHistory::zero_yields: no tenors.");
    for (double t : tenors)
        if (!(t > 0.0) || !std::isfinite(t))
            throw std::invalid_argument("CurveHistory::zero_yields: tenors must be finite and > 0.");
    market::ZeroYieldHistory h;
    h.dates = dates;
    h.tenors = tenors;
    h.rows_in_window = dates.size();
    h.yields.reserve(dates.size());
    for (const auto& c : curves) {
        std::vector<double> z;
        z.reserve(tenors.size());
        for (double t : tenors) z.push_back(-std::log(c.df(t)) / t);
        h.yields.push_back(std::move(z));
    }
    return h;
}

std::size_t CurveHistory::first_on_or_after(const CivilDate& d) const {
    const long dn = market::days_from_civil(d);
    const auto it = std::lower_bound(dates.begin(), dates.end(), dn, [](const CivilDate& a, long v) {
        return market::days_from_civil(a) < v;
    });
    return static_cast<std::size_t>(it - dates.begin());
}

CurveHistory CurveHistory::from_zero_yields(const std::vector<CivilDate>& dates, const std::vector<double>& grid_tenors,
                                            const std::vector<std::vector<double>>& yields) {
    if (dates.size() != yields.size())
        throw std::invalid_argument("CurveHistory::from_zero_yields: dates and yields differ in length.");
    if (grid_tenors.empty()) throw std::invalid_argument("CurveHistory::from_zero_yields: empty tenor grid.");
    for (std::size_t k = 0; k < grid_tenors.size(); ++k) {
        if (!(grid_tenors[k] > 0.0) || !std::isfinite(grid_tenors[k]) || (k > 0 && !(grid_tenors[k] > grid_tenors[k - 1])))
            throw std::invalid_argument("CurveHistory::from_zero_yields: tenors must be finite, > 0, strictly increasing.");
    }
    CurveHistory out;
    out.dates = dates;
    out.curves.reserve(dates.size());
    for (std::size_t i = 0; i < dates.size(); ++i) {
        market::validate(dates[i]);
        if (i > 0 && !(market::days_from_civil(dates[i - 1]) < market::days_from_civil(dates[i])))
            throw std::invalid_argument("CurveHistory::from_zero_yields: dates must be strictly ascending (row " +
                                        std::to_string(i) + ").");
        if (yields[i].size() != grid_tenors.size())
            throw std::invalid_argument("CurveHistory::from_zero_yields: row " + std::to_string(i) +
                                        " has the wrong number of tenors.");
        try {
            out.curves.push_back(curve::DiscountCurve::from_zero_rates(grid_tenors, yields[i]));
        } catch (const std::invalid_argument& e) {
            throw std::invalid_argument("CurveHistory::from_zero_yields: row " + std::to_string(i) + " (" +
                                        market::to_iso(dates[i]) + "): " + e.what());
        }
    }
    out.rows_in_window = dates.size();
    return out;
}

CurveHistory load_curve_history(const std::string& path, const CivilDate& from, const CivilDate& to,
                                double min_longest_tenor) {
    if (!(min_longest_tenor > 0.0) || !std::isfinite(min_longest_tenor))
        throw std::invalid_argument("load_curve_history: min_longest_tenor must be finite and > 0.");
    const long d_from = market::days_from_civil(from), d_to = market::days_from_civil(to);

    std::ifstream in(path);
    if (!in) throw std::invalid_argument("Cannot open Treasury history file: " + path);
    std::string line;
    int line_no = 0;
    int date_col = -1;
    std::vector<std::pair<int, double>> tenor_cols;
    CurveHistory out;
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
            d = market::parse_iso_date(cells[date_col]);
        } catch (const std::invalid_argument&) {
            throw std::invalid_argument(where + ": bad date '" + cells[date_col] + "'.");
        }
        const long dn = market::days_from_civil(d);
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
        if (!out.dates.empty() && !(market::days_from_civil(out.dates.back()) < dn))
            throw std::invalid_argument(where + ": dates are not strictly ascending.");
        if (ts.empty() || ts.back() + 1e-9 < min_longest_tenor) {
            ++out.rows_skipped;
            continue;
        }
        try {
            auto curve = curve::bootstrap_par_curve(ts, ys, 2);
            out.dates.push_back(d);
            out.curves.push_back(std::move(curve));
        } catch (const std::invalid_argument&) {
            ++out.rows_skipped; // bootstrap rejected the row (e.g. negative bill yield)
        }
    }
    if (date_col < 0) throw std::invalid_argument(path + ": empty file.");
    return out;
}

} // namespace ccr::backtest
