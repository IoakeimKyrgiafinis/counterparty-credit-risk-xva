#pragma once
#include <vector>

namespace ccr::trade {

// One accrual period of a leg, in ACT/365F year fractions from the valuation date.
struct Period {
    double accrual_start{};
    double accrual_end{};
    double pay{};   // payment time (= accrual_end)
    double reset{}; // reset (fixing) time (= accrual_start)
    double yf{};    // accrual year fraction (= accrual_end - accrual_start)
};

// Periods from start to maturity with `freq` regular periods per year, generated backward from
// maturity (boundaries maturity - i / freq, i = 1, 2, ...) so the irregular period, if any, is a
// short front stub. A stub shorter than 1e-10 y (sim::kTimeTol) is dropped, i.e. that boundary is
// treated as the start. Consecutive periods share boundaries exactly: period[i].accrual_end ==
// period[i+1].accrual_start as doubles.
//
// Works for forward-starting (start > 0) and seasoned (start < 0, already running at valuation)
// legs. Throws std::invalid_argument unless start and maturity are finite, maturity > start and
// freq >= 1.
[[nodiscard]] std::vector<Period> make_schedule(double start, double maturity, int freq);

} // namespace ccr::trade
