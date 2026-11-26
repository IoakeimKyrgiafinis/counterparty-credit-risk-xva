#include "ccr/market/eris_curve.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

using namespace ccr::market;

namespace {

const char* kHeader = "Date,DiscountFactor,SpotRate (Actual360 Continuous),ForwardRate,ValueDate,MaturityDate\n";

// Writes content to a temp file and returns its path (removed by the guard on destruction).
struct TempFile {
    std::filesystem::path path;
    explicit TempFile(const std::string& name, const std::string& content) {
        path = std::filesystem::temp_directory_path() / ("ccr_test_" + name);
        std::ofstream(path, std::ios::binary) << content;
    }
    ~TempFile() { std::error_code ec; std::filesystem::remove(path, ec); }
    [[nodiscard]] std::string str() const { return path.string(); }
};

// Expects load to throw invalid_argument whose message contains every fragment.
void expect_load_error(const std::string& name, const std::string& content, std::initializer_list<std::string> fragments) {
    TempFile f(name, content);
    try {
        (void)load_eris_discount_factors(f.str());
        ADD_FAILURE() << "no throw for " << name;
    } catch (const std::invalid_argument& e) {
        for (const auto& frag : fragments) EXPECT_NE(std::string(e.what()).find(frag), std::string::npos) << e.what();
    }
}

} // namespace

TEST(ErisLoader, FixtureTimesDfsAndValuationDate) {
    const auto e = load_eris_discount_factors(CCR_FIXTURE_DIR "/eris_sample.csv");
    EXPECT_EQ(e.valuation_date, (CivilDate{2027, 2, 27}));
    // Hand-computed calendar days from 2027-02-27 (t = 0 row dropped): the 2028 leap day is
    // counted as an ordinary day under ACT/365F (365 -> 2028-02-27, 368 -> 2028-03-01, 731 -> 2029-02-27).
    const long days[] = {1, 2, 89, 181, 365, 368, 731, 1826, 3653};
    ASSERT_EQ(e.times.size(), 9u);
    ASSERT_EQ(e.dfs.size(), 9u);
    for (std::size_t i = 0; i < 9; ++i) {
        EXPECT_DOUBLE_EQ(e.times[i], static_cast<double>(days[i]) / 365.0) << i;
        // The fixture was generated as DF = exp(-0.04 * days / 360); the file carries 17 digits.
        EXPECT_NEAR(e.dfs[i], std::exp(-0.04 * static_cast<double>(days[i]) / 360.0), 1e-15) << i;
    }
    EXPECT_DOUBLE_EQ(e.dfs[0], 0.99988889506149981);
    EXPECT_DOUBLE_EQ(e.dfs.back(), 0.66638420600111159);
}

TEST(ErisLoader, CurveReproducesPillars) {
    const auto e = load_eris_discount_factors(CCR_FIXTURE_DIR "/eris_sample.csv");
    const auto c = e.curve();
    for (std::size_t i = 0; i < e.times.size(); ++i) EXPECT_NEAR(c.df(e.times[i]), e.dfs[i], 1e-14);
    EXPECT_DOUBLE_EQ(c.df(0.0), 1.0);
}

TEST(ErisLoader, ToleratesCrlfBlankLinesAndColumnOrder) {
    // Columns located by header name; CRLF line endings and a trailing blank line are fine.
    TempFile f("crlf.csv",
               "SpotRate,DiscountFactor,Date\r\n0.04,1.0,01/05/2027\r\n0.04,0.9990,01/06/2027\r\n\r\n");
    const auto e = load_eris_discount_factors(f.str());
    EXPECT_EQ(e.valuation_date, (CivilDate{2027, 1, 5}));
    ASSERT_EQ(e.times.size(), 1u);
    EXPECT_DOUBLE_EQ(e.times[0], 1.0 / 365.0);
    EXPECT_DOUBLE_EQ(e.dfs[0], 0.9990);
}

TEST(ErisLoader, MissingFileThrowsNamingPath) {
    try {
        (void)load_eris_discount_factors("no/such/eris_file.csv");
        FAIL() << "no throw";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("no/such/eris_file.csv"), std::string::npos);
    }
}

TEST(ErisLoader, MalformedFilesThrowWithFileAndLine) {
    expect_load_error("empty.csv", "", {"ccr_test_empty.csv"});
    expect_load_error("hdr_only.csv", kHeader, {"ccr_test_hdr_only.csv"});
    expect_load_error("one_row.csv", std::string(kHeader) + "01/05/2027,1.0,0.04,,,\n", {"ccr_test_one_row.csv"});
    expect_load_error("nohdr.csv", "Foo,Bar\n01/05/2027,1.0\n", {"ccr_test_nohdr.csv:1", "DiscountFactor"});
    expect_load_error("baddate.csv", std::string(kHeader) + "01/05/2027,1.0,0.04,,,\n13/40/2027,0.99,0.04,,,\n",
                      {"ccr_test_baddate.csv:3", "13/40/2027"});
    expect_load_error("isodate.csv", std::string(kHeader) + "2027-01-05,1.0,0.04,,,\n", {"ccr_test_isodate.csv:2"});
    expect_load_error("baddf.csv", std::string(kHeader) + "01/05/2027,1.0,0.04,,,\n01/06/2027,abc,0.04,,,\n",
                      {"ccr_test_baddf.csv:3", "abc"});
    expect_load_error("negdf.csv", std::string(kHeader) + "01/05/2027,1.0,0.04,,,\n01/06/2027,-0.5,0.04,,,\n",
                      {"ccr_test_negdf.csv:3", "> 0"});
    expect_load_error("zerodf.csv", std::string(kHeader) + "01/05/2027,1.0,0.04,,,\n01/06/2027,0,0.04,,,\n",
                      {"ccr_test_zerodf.csv:3"});
    expect_load_error("emptydf.csv", std::string(kHeader) + "01/05/2027,1.0,0.04,,,\n01/06/2027,,0.04,,,\n",
                      {"ccr_test_emptydf.csv:3"});
    expect_load_error("short.csv", std::string(kHeader) + "01/05/2027,1.0,0.04,,,\n01/06/2027\n",
                      {"ccr_test_short.csv:3", "columns"});
    expect_load_error("first.csv", std::string(kHeader) + "01/05/2027,0.99,0.04,,,\n01/06/2027,0.98,0.04,,,\n",
                      {"ccr_test_first.csv:2", "valuation date"});
    expect_load_error("dup.csv", std::string(kHeader) + "01/05/2027,1.0,0.04,,,\n01/06/2027,0.99,0.04,,,\n01/06/2027,0.98,0.04,,,\n",
                      {"ccr_test_dup.csv:4", "strictly increasing"});
    expect_load_error("back.csv", std::string(kHeader) + "01/05/2027,1.0,0.04,,,\n01/07/2027,0.99,0.04,,,\n01/06/2027,0.98,0.04,,,\n",
                      {"ccr_test_back.csv:4", "strictly increasing"});
}

TEST(ErisLoader, DfAboveOneIsRejectedWhenBuildingTheCurve) {
    // A DF > 1 is positive so the file loads, but DiscountCurve rejects negative zero rates.
    TempFile f("dfgt1.csv", std::string(kHeader) + "01/05/2027,1.0,0.04,,,\n01/06/2027,1.0001,0.04,,,\n");
    const auto e = load_eris_discount_factors(f.str());
    EXPECT_THROW((void)e.curve(), std::invalid_argument);
}
