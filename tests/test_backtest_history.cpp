#include "ccr/backtest/history.hpp"
#include "ccr/curve/discount_curve.hpp"
#include "ccr/market/treasury_history.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ccr;
using backtest::CurveHistory;
using market::CivilDate;

namespace {
const std::string kFixture = CCR_FIXTURE_DIR "/treasury_sample.csv";
const CivilDate kFrom{1990, 1, 1}, kTo{2100, 1, 1};

// Independent read of one CSV row: (tenor years, par yield decimal) for the non-empty cells. Columns of the
// fixture are date,1M,2M,3M,4M,6M,1Y,2Y,3Y,5Y,7Y,10Y,20Y,30Y.
std::vector<std::pair<double, double>> quoted_row(const std::string& date) {
    const std::vector<double> tenor{1.0 / 12, 2.0 / 12, 0.25, 4.0 / 12, 0.5, 1, 2, 3, 5, 7, 10, 20, 30};
    std::ifstream in(kFixture);
    std::string line;
    while (std::getline(in, line)) {
        if (line.compare(0, date.size(), date) != 0) continue;
        std::vector<std::string> cells;
        std::size_t pos = 0;
        for (;;) {
            const auto c = line.find(',', pos);
            cells.push_back(line.substr(pos, c == std::string::npos ? std::string::npos : c - pos));
            if (c == std::string::npos) break;
            pos = c + 1;
        }
        std::vector<std::pair<double, double>> out;
        for (std::size_t k = 1; k < cells.size(); ++k)
            if (!cells[k].empty()) out.emplace_back(tenor[k - 1], std::stod(cells[k]) / 100.0);
        return out;
    }
    return {};
}

std::string write_temp(const std::string& name, const std::string& body) {
    const auto p = std::filesystem::temp_directory_path() / name;
    std::ofstream(p) << body;
    return p.string();
}

std::string message_of(const std::string& path) {
    try {
        (void)backtest::load_curve_history(path, kFrom, kTo);
    } catch (const std::invalid_argument& e) {
        return e.what();
    }
    return "";
}
} // namespace

// ---- 5. the loader handles missing tenors and non-trading days ---------------------------------

TEST(BacktestHistory, LoadsFixtureWithGapsAndNonTradingDays) {
    const auto h = backtest::load_curve_history(kFixture, kFrom, kTo);
    EXPECT_EQ(h.rows_in_window, 436u);
    EXPECT_EQ(h.rows_skipped, 1u); // 2019-06-12 quotes nothing beyond 7Y
    EXPECT_EQ(h.size(), 435u);
    EXPECT_EQ(h.curves.size(), h.dates.size());
    EXPECT_EQ(h.dates.front(), (CivilDate{2018, 9, 4}));

    std::size_t weekend = 0, gap3 = 0, holiday_gap = 0;
    for (std::size_t i = 0; i < h.size(); ++i) {
        const long dn = market::days_from_civil(h.dates[i]);
        const long wd = ((dn % 7) + 7 + 3) % 7; // 0 = Monday
        if (wd >= 5) ++weekend;
        if (i > 0) {
            const long gap = dn - market::days_from_civil(h.dates[i - 1]);
            ASSERT_GT(gap, 0);
            if (gap == 3) ++gap3;
            if (gap >= 4 && wd == 1) ++holiday_gap; // a Monday holiday: Friday -> Tuesday
        }
    }
    EXPECT_EQ(weekend, 0u);
    EXPECT_GT(gap3, 50u); // Friday -> Monday
    EXPECT_GT(holiday_gap, 3u);
    // 2019-01-21 (a Monday holiday) and the skipped 2019-06-12 are absent, their neighbours present
    auto has = [&](CivilDate d) { return h.first_on_or_after(d) < h.size() && h.dates[h.first_on_or_after(d)] == d; };
    EXPECT_FALSE(has({2019, 1, 21}));
    EXPECT_TRUE(has({2019, 1, 18}) && has({2019, 1, 22}));
    EXPECT_FALSE(has({2019, 6, 12}));
    EXPECT_TRUE(has({2019, 6, 11}) && has({2019, 6, 13}));
}

// Every quoted par instrument is repriced to 1 by the curve of its row, including rows with missing 2M / 4M /
// 20Y / 30Y; tolerance 1e-10 (documented exactness of the sequential bootstrap, rounding only).
TEST(BacktestHistory, CurvesRepriceTheQuotedInstruments) {
    const auto h = backtest::load_curve_history(kFixture, kFrom, kTo);
    for (const char* date : {"2018-09-04" /* no 2M, 20Y */, "2018-10-24" /* no 20Y */, "2019-03-06" /* no 30Y */,
                             "2019-11-14" /* full */}) {
        const auto row = quoted_row(date);
        ASSERT_FALSE(row.empty()) << date;
        const auto i = h.first_on_or_after(market::parse_iso_date(date));
        ASSERT_LT(i, h.size());
        ASSERT_EQ(h.dates[i], market::parse_iso_date(date));
        for (const auto& [t, y] : row) EXPECT_NEAR(curve::par_instrument_price(h.curves[i], t, y), 1.0, 1e-10) << date << " " << t;
    }
    // sanity of the gaps themselves: 2018-09-04 has 10 quoted tenors (no 2M, 4M, 20Y)
    EXPECT_EQ(quoted_row("2018-09-04").size(), 10u);
    EXPECT_EQ(quoted_row("2019-03-06").size(), 11u);
}

TEST(BacktestHistory, WindowAndMinimumTenor) {
    const auto q1 = backtest::load_curve_history(kFixture, {2019, 1, 1}, {2019, 3, 31});
    ASSERT_GT(q1.size(), 40u);
    EXPECT_EQ(q1.rows_in_window, q1.size());
    EXPECT_GE(market::days_from_civil(q1.dates.front()), market::days_from_civil({2019, 1, 1}));
    EXPECT_LE(market::days_from_civil(q1.dates.back()), market::days_from_civil({2019, 3, 31}));
    // 30Y is missing 2019-03-04..15: a row without 10Y+ is not the case there, but min_longest_tenor = 30 skips it
    const auto strict = backtest::load_curve_history(kFixture, {2019, 3, 1}, {2019, 3, 31}, 30.0);
    EXPECT_EQ(strict.rows_in_window - strict.rows_skipped, strict.size());
    EXPECT_EQ(strict.rows_skipped, 10u); // 2019-03-04 .. 2019-03-15 are ten trading days
    // allowing a 7Y longest tenor keeps the otherwise skipped row (rows with only 1M-7Y bootstrap fine)
    const auto loose = backtest::load_curve_history(kFixture, kFrom, kTo, 5.0);
    EXPECT_EQ(loose.rows_skipped, 0u);
    EXPECT_EQ(loose.size(), 436u);
    EXPECT_TRUE(backtest::load_curve_history(kFixture, {2030, 1, 1}, {2031, 1, 1}).dates.empty());
}

TEST(BacktestHistory, AgreesWithTheMarketLoaderAndGivesZeroYields) {
    const std::vector<double> tenors{2, 5, 10};
    const auto h = backtest::load_curve_history(kFixture, kFrom, kTo);
    const auto ref = market::load_treasury_zero_history(kFixture, tenors, kFrom, kTo);
    const auto z = h.zero_yields(tenors);
    ASSERT_EQ(z.dates.size(), ref.dates.size());
    for (std::size_t i = 0; i < z.dates.size(); ++i) {
        EXPECT_EQ(z.dates[i], ref.dates[i]);
        for (std::size_t k = 0; k < tenors.size(); ++k) EXPECT_DOUBLE_EQ(z.yields[i][k], ref.yields[i][k]);
    }
    EXPECT_THROW((void)h.zero_yields({}), std::invalid_argument);
    EXPECT_THROW((void)h.zero_yields({0.0}), std::invalid_argument);
}

TEST(BacktestHistory, SnapsToTheFirstTradingDayOnOrAfter) {
    const auto h = backtest::load_curve_history(kFixture, kFrom, kTo);
    auto at = [&](CivilDate d) { return h.dates[h.first_on_or_after(d)]; };
    EXPECT_EQ(at({2019, 1, 18}), (CivilDate{2019, 1, 18}));           // trading day
    EXPECT_EQ(at({2019, 1, 19}), (CivilDate{2019, 1, 22}));           // Saturday -> over Sunday and the Monday holiday
    EXPECT_EQ(at({2019, 1, 21}), (CivilDate{2019, 1, 22}));           // the holiday itself
    EXPECT_EQ(at({2019, 6, 12}), (CivilDate{2019, 6, 13}));           // a skipped row
    EXPECT_EQ(at({2001, 1, 1}), h.dates.front());                     // before the data
    EXPECT_EQ(h.first_on_or_after({2030, 1, 1}), h.size());           // after the data
}

// ---- synthetic constructor -----------------------------------------------------------------------

TEST(BacktestHistory, SyntheticConstructorRoundTripsZeroYields) {
    const std::vector<CivilDate> d{{2020, 1, 2}, {2020, 1, 3}, {2020, 1, 6}};
    const std::vector<double> grid{1, 2, 5, 10};
    const std::vector<std::vector<double>> y{{0.01, 0.015, 0.02, 0.025}, {0.011, 0.016, 0.021, 0.026}, {0.0, 0.0, 0.0, 0.0}};
    const auto h = CurveHistory::from_zero_yields(d, grid, y);
    ASSERT_EQ(h.size(), 3u);
    const auto z = h.zero_yields(grid);
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t k = 0; k < grid.size(); ++k) EXPECT_NEAR(z.yields[i][k], y[i][k], 1e-15); // exp / log round trip
    EXPECT_NEAR(h.curves[0].zero_rate(2.0), 0.015, 1e-15);
}

TEST(BacktestHistory, SyntheticConstructorValidates) {
    const std::vector<CivilDate> d{{2020, 1, 2}, {2020, 1, 3}};
    const std::vector<double> grid{1, 2};
    const std::vector<std::vector<double>> ok{{0.01, 0.02}, {0.01, 0.02}};
    EXPECT_NO_THROW((void)CurveHistory::from_zero_yields(d, grid, ok));
    EXPECT_THROW((void)CurveHistory::from_zero_yields(d, grid, {{0.01, 0.02}}), std::invalid_argument);       // size
    EXPECT_THROW((void)CurveHistory::from_zero_yields(d, grid, {{0.01, 0.02}, {0.01}}), std::invalid_argument); // row length
    EXPECT_THROW((void)CurveHistory::from_zero_yields({d[1], d[0]}, grid, ok), std::invalid_argument);       // order
    EXPECT_THROW((void)CurveHistory::from_zero_yields({d[0], d[0]}, grid, ok), std::invalid_argument);       // duplicate
    EXPECT_THROW((void)CurveHistory::from_zero_yields(d, {2, 1}, ok), std::invalid_argument);               // grid order
    EXPECT_THROW((void)CurveHistory::from_zero_yields(d, {}, ok), std::invalid_argument);
    EXPECT_THROW((void)CurveHistory::from_zero_yields({{2020, 2, 30}, d[1]}, grid, ok), std::invalid_argument); // bad date
    try { // negative zero rate: the DiscountCurve rejects it; the message names the row
        (void)CurveHistory::from_zero_yields(d, grid, {{0.01, 0.02}, {-0.01, 0.02}});
        FAIL() << "expected a throw";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("row 1"), std::string::npos) << e.what();
    }
}

// ---- loader input validation -----------------------------------------------------------------------

TEST(BacktestHistory, LoaderErrors) {
    EXPECT_THROW((void)backtest::load_curve_history("no_such_file.csv", kFrom, kTo), std::invalid_argument);
    EXPECT_THROW((void)backtest::load_curve_history(kFixture, kFrom, kTo, 0.0), std::invalid_argument);
    const std::string head = "date,1M,3M,6M,1Y,2Y,5Y,10Y\n";
    const auto no_date = write_temp("ccr_bt_nodate.csv", "day,1M,3M\n2020-01-02,1,2\n");
    EXPECT_NE(message_of(no_date).find("no 'date' column"), std::string::npos);
    const auto bad_num = write_temp("ccr_bt_badnum.csv", head + "2020-01-02,1.5,1.6,1.7,1.8,1.9,2.0,2.1\n2020-01-03,1.5,x,1.7,1.8,1.9,2.0,2.1\n");
    const auto m1 = message_of(bad_num);
    EXPECT_NE(m1.find(":3:"), std::string::npos) << m1; // names the file line
    EXPECT_NE(m1.find("not a number"), std::string::npos) << m1;
    const auto bad_date = write_temp("ccr_bt_baddate.csv", head + "2020-13-02,1.5,1.6,1.7,1.8,1.9,2.0,2.1\n");
    EXPECT_NE(message_of(bad_date).find("bad date"), std::string::npos);
    const auto order = write_temp("ccr_bt_order.csv", head + "2020-01-03,1.5,1.6,1.7,1.8,1.9,2.0,2.1\n2020-01-02,1.5,1.6,1.7,1.8,1.9,2.0,2.1\n");
    EXPECT_NE(message_of(order).find("ascending"), std::string::npos);
    // a negative bill yield below -100 * 1 / T makes the bootstrap throw: the row is skipped, not fatal
    const auto neg = write_temp("ccr_bt_neg.csv", head + "2020-01-02,-500,1.6,1.7,1.8,1.9,2.0,2.1\n2020-01-03,1.5,1.6,1.7,1.8,1.9,2.0,2.1\n");
    const auto hn = backtest::load_curve_history(neg, kFrom, kTo);
    EXPECT_EQ(hn.rows_in_window, 2u);
    EXPECT_EQ(hn.size() + hn.rows_skipped, 2u);
    for (const char* f : {"ccr_bt_nodate.csv", "ccr_bt_badnum.csv", "ccr_bt_baddate.csv", "ccr_bt_order.csv", "ccr_bt_neg.csv"})
        std::filesystem::remove(std::filesystem::temp_directory_path() / f);
}
