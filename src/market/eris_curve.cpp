#include "ccr/market/eris_curve.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace ccr::market {

namespace {

std::vector<std::string> split_csv_line(const std::string& line) {
    std::vector<std::string> cells;
    std::string cell;
    std::stringstream ss(line);
    while (std::getline(ss, cell, ',')) cells.push_back(cell);
    if (!line.empty() && line.back() == ',') cells.emplace_back();
    return cells;
}

std::string trim(const std::string& s) {
    const auto a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return {};
    const auto b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

} // namespace

ErisCurve load_eris_discount_factors(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::invalid_argument("Cannot open Eris discount factor file: " + path);
    auto err = [&](int line_no, const std::string& msg) {
        return std::invalid_argument(path + ":" + std::to_string(line_no) + ": " + msg);
    };

    ErisCurve out;
    std::string line;
    int line_no = 0;
    bool header_seen = false;
    std::size_t date_col = 0, df_col = 0;
    bool have_first = false;
    long prev_days = 0, first_days = 0;

    while (std::getline(in, line)) {
        ++line_no;
        if (trim(line).empty()) continue;
        const auto cells = split_csv_line(line);
        if (!header_seen) {
            header_seen = true;
            bool found_date = false, found_df = false;
            for (std::size_t i = 0; i < cells.size(); ++i) {
                const auto name = trim(cells[i]);
                if (name == "Date") {
                    date_col = i;
                    found_date = true;
                } else if (name == "DiscountFactor") {
                    df_col = i;
                    found_df = true;
                }
            }
            if (!found_date || !found_df) throw err(line_no, "header must contain columns 'Date' and 'DiscountFactor'");
            continue;
        }
        const std::size_t need = std::max(date_col, df_col) + 1;
        if (cells.size() < need) throw err(line_no, "expected at least " + std::to_string(need) + " columns");

        CivilDate d;
        try {
            d = parse_us_date(trim(cells[date_col]));
        } catch (const std::invalid_argument& e) {
            throw err(line_no, e.what());
        }
        double df = 0.0;
        const std::string df_text = trim(cells[df_col]);
        try {
            std::size_t pos = 0;
            df = std::stod(df_text, &pos);
            if (pos != df_text.size()) throw std::invalid_argument("trailing");
        } catch (const std::exception&) {
            throw err(line_no, "DiscountFactor is not a number: '" + df_text + "'");
        }
        if (!(df > 0.0) || !std::isfinite(df)) throw err(line_no, "DiscountFactor must be > 0, got '" + df_text + "'");

        const long days = days_from_civil(d);
        if (!have_first) {
            if (std::fabs(df - 1.0) > 1e-9)
                throw err(line_no, "first row must be the valuation date with DiscountFactor 1, got '" + df_text + "'");
            have_first = true;
            out.valuation_date = d;
            first_days = prev_days = days;
            continue;
        }
        if (days <= prev_days)
            throw err(line_no, "dates must be strictly increasing, got '" + trim(cells[date_col]) + "'");
        prev_days = days;
        out.times.push_back(static_cast<double>(days - first_days) / 365.0);
        out.dfs.push_back(df);
    }
    if (out.times.empty()) throw std::invalid_argument("No discount factor rows after the valuation date in: " + path);
    return out;
}

} // namespace ccr::market
