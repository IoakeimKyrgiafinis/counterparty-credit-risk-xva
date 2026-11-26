#include "ccr/credit/hazard_curve.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace ccr::credit {

namespace {

std::string trim(const std::string& s) {
    const auto a = s.find_first_not_of(" \t");
    if (a == std::string::npos) return {};
    const auto b = s.find_last_not_of(" \t");
    return s.substr(a, b - a + 1);
}

double parse_number(const std::string& cell, const std::string& where) {
    try {
        std::size_t pos = 0;
        const double v = std::stod(cell, &pos);
        if (cell.find_first_not_of(" \t", pos) != std::string::npos) throw std::invalid_argument("trailing");
        return v;
    } catch (const std::exception&) {
        throw std::invalid_argument(where + ": not a number: '" + cell + "'");
    }
}

} // namespace

std::map<std::string, std::vector<CdsQuote>> load_cds_spreads_csv(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::invalid_argument("Cannot open CDS spread file: " + path);
    std::map<std::string, std::vector<CdsQuote>> out;
    std::string line;
    bool header_seen = false;
    int line_no = 0;
    while (std::getline(in, line)) {
        ++line_no;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const auto first = line.find_first_not_of(" \t");
        if (first == std::string::npos || line[first] == '#') continue;
        const std::string where = path + ":" + std::to_string(line_no);
        std::vector<std::string> cells;
        std::stringstream ss(line);
        std::string cell;
        while (std::getline(ss, cell, ',')) cells.push_back(trim(cell));
        if (!header_seen) {
            header_seen = true;
            if (cells.size() < 3 || cells[0] != "name" || cells[1] != "tenor_years" || cells[2] != "par_spread_bp")
                throw std::invalid_argument(where + ": the header must start with name,tenor_years,par_spread_bp.");
            continue;
        }
        if (cells.size() != 3) throw std::invalid_argument(where + ": expected 3 columns.");
        if (cells[0].empty()) throw std::invalid_argument(where + ": empty name.");
        const double tenor = parse_number(cells[1], where);
        const double spread = parse_number(cells[2], where);
        if (!(std::isfinite(tenor) && tenor > 0.0)) throw std::invalid_argument(where + ": tenor must be finite and > 0.");
        if (!std::isfinite(spread)) throw std::invalid_argument(where + ": spread must be finite.");
        out[cells[0]].push_back({tenor, spread});
    }
    if (out.empty()) throw std::invalid_argument("No data rows in CDS spread file: " + path);
    for (auto& [name, q] : out) {
        std::stable_sort(q.begin(), q.end(), [](const CdsQuote& a, const CdsQuote& b) { return a.tenor < b.tenor; });
        for (std::size_t k = 1; k < q.size(); ++k)
            if (q[k].tenor == q[k - 1].tenor)
                throw std::invalid_argument(path + ": duplicate tenor " + std::to_string(q[k].tenor) + " for '" + name + "'.");
    }
    return out;
}

} // namespace ccr::credit
