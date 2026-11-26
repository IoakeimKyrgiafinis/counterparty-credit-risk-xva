#include "ccr/market/dates.hpp"

#include <gtest/gtest.h>

#include <stdexcept>

using namespace ccr::market;

TEST(Dates, LeapYears) {
    EXPECT_TRUE(is_leap_year(2024));
    EXPECT_TRUE(is_leap_year(2000)); // divisible by 400
    EXPECT_FALSE(is_leap_year(1900)); // divisible by 100 but not 400
    EXPECT_FALSE(is_leap_year(2027));
    EXPECT_EQ(days_in_month(2028, 2), 29);
    EXPECT_EQ(days_in_month(2027, 2), 28);
    EXPECT_EQ(days_in_month(2027, 4), 30);
    EXPECT_EQ(days_in_month(2027, 12), 31);
    EXPECT_THROW((void)days_in_month(2027, 13), std::invalid_argument);
}

TEST(Dates, ParseIsoAndUs) {
    const CivilDate iso = parse_iso_date("2028-02-29");
    EXPECT_EQ(iso, (CivilDate{2028, 2, 29}));
    EXPECT_EQ(parse_us_date("02/29/2028"), iso);
    EXPECT_EQ(parse_us_date("2/9/2028"), (CivilDate{2028, 2, 9})); // unpadded month/day tolerated
    EXPECT_EQ(to_iso(CivilDate{2028, 2, 9}), "2028-02-09");
    EXPECT_EQ(to_iso(parse_us_date("12/31/1999")), "1999-12-31");
}

TEST(Dates, BadDatesThrowNamingInput) {
    const char* bad_iso[] = {"2027-02-29", "2027-13-01", "2027-00-10", "2027-04-31", "27-01-01", "2027/01/01", "2027-1-1", "2027-01-01x", "", "abc"};
    for (const char* s : bad_iso) {
        try {
            (void)parse_iso_date(s);
            ADD_FAILURE() << "no throw for '" << s << "'";
        } catch (const std::invalid_argument& e) {
            EXPECT_NE(std::string(e.what()).find(std::string("'") + s + "'"), std::string::npos) << e.what();
        }
    }
    const char* bad_us[] = {"02/29/2027", "13/01/2027", "00/10/2027", "04/31/2027", "2027-01-01", "1/1/27", "01/01/2027 ", "//", ""};
    for (const char* s : bad_us) EXPECT_THROW((void)parse_us_date(s), std::invalid_argument) << s;
}

TEST(Dates, DaysFromCivilKnownValues) {
    EXPECT_EQ(days_from_civil({1970, 1, 1}), 0);
    EXPECT_EQ(days_from_civil({1970, 1, 2}), 1);
    EXPECT_EQ(days_from_civil({1969, 12, 31}), -1);
    EXPECT_EQ(days_from_civil({2000, 3, 1}), 11017);
    EXPECT_EQ(days_from_civil({2028, 3, 1}), 21244);
    EXPECT_EQ(days_from_civil({1900, 3, 1}), -25508); // 1900 is not a leap year
}

TEST(Dates, RoundTripEveryDayAcrossCenturies) {
    // Every day from 1899-12-01 to 2101-03-31 round-trips and increments by exactly one day.
    long prev = days_from_civil({1899, 12, 1}) - 1;
    for (long z = prev + 1; z <= days_from_civil({2101, 3, 31}); ++z) {
        const CivilDate d = civil_from_days(z);
        ASSERT_EQ(days_from_civil(d), z) << to_iso(d);
        ASSERT_LE(d.day, days_in_month(d.year, d.month));
    }
}

TEST(Dates, MonthEndsAndLeapDay) {
    EXPECT_EQ(days_between({2028, 2, 28}, {2028, 3, 1}), 2);  // leap year: 28 -> 29 -> 1
    EXPECT_EQ(days_between({2027, 2, 28}, {2027, 3, 1}), 1);
    EXPECT_EQ(days_between({2027, 12, 31}, {2028, 1, 1}), 1);
    EXPECT_EQ(days_between({2027, 1, 31}, {2027, 3, 1}), 29); // 31 (Jan) -> 28 (Feb) + 1
    EXPECT_EQ(civil_from_days(days_from_civil({2027, 2, 28}) + 1), (CivilDate{2027, 3, 1}));
    EXPECT_EQ(civil_from_days(days_from_civil({2028, 2, 28}) + 1), (CivilDate{2028, 2, 29}));
    EXPECT_EQ(civil_from_days(days_from_civil({2100, 2, 28}) + 1), (CivilDate{2100, 3, 1})); // 2100 not leap
    EXPECT_THROW((void)days_from_civil({2027, 2, 29}), std::invalid_argument);
}

TEST(Dates, Act365fHandComputed) {
    // 2027-02-27 -> 2028-02-27: 365 days (Feb 29, 2028 not yet reached).
    EXPECT_DOUBLE_EQ(act365f({2027, 2, 27}, {2028, 2, 27}), 365.0 / 365.0);
    // 2027-02-27 -> 2029-02-27 spans the 2028 leap day: 365 + 366 = 731 days, ACT/365F gives 731/365.
    EXPECT_DOUBLE_EQ(act365f({2027, 2, 27}, {2029, 2, 27}), 731.0 / 365.0);
    // 2027-02-27 -> 2037-02-27: 10 * 365 + 3 leap days (2028, 2032, 2036) = 3653.
    EXPECT_DOUBLE_EQ(act365f({2027, 2, 27}, {2037, 2, 27}), 3653.0 / 365.0);
    EXPECT_DOUBLE_EQ(act365f({2028, 3, 1}, {2027, 2, 27}), -368.0 / 365.0);
    EXPECT_DOUBLE_EQ(act365f({2027, 5, 5}, {2027, 5, 5}), 0.0);
}
