#include "ccr/market/market_data.hpp"

#include <gtest/gtest.h>

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

using namespace ccr;

namespace {
// Writes a temp CSV and returns its path (removed by the caller's TempFile guard).
struct TempFile {
    std::string path;
    explicit TempFile(const std::string& text) : path((std::filesystem::temp_directory_path() / "ccr_tmp_swaption_vols_test.csv").string()) {
        std::ofstream(path) << text;
    }
    ~TempFile() { std::remove(path.c_str()); }
};
} // namespace

TEST(SwaptionVolsCsv, MissingCellsAndCountColumn) {
    const auto q = market::load_swaption_vols_csv(CCR_FIXTURE_DIR "/swaption_vols_missing.csv");
    // 7 data rows: empty cell, NA and a short row with an empty third cell are skipped -> 4 quotes.
    ASSERT_EQ(q.size(), 4u);
    EXPECT_DOUBLE_EQ(q[0].expiry, 1.0);
    EXPECT_DOUBLE_EQ(q[0].tenor, 1.0);
    EXPECT_DOUBLE_EQ(q[0].normal_vol_bp, 118.5);
    EXPECT_EQ(q[0].count, 12);
    EXPECT_DOUBLE_EQ(q[1].expiry, 2.0);
    EXPECT_DOUBLE_EQ(q[1].normal_vol_bp, 110.25);
    EXPECT_EQ(q[1].count, 7);
    EXPECT_DOUBLE_EQ(q[2].normal_vol_bp, 104.0);
    EXPECT_EQ(q[2].count, 3);
    EXPECT_DOUBLE_EQ(q[3].expiry, 10.0);
    EXPECT_EQ(q[3].count, 41);
}

TEST(SwaptionVolsCsv, SyntheticFixtureLoadsUnchanged) {
    const auto q = market::load_swaption_vols_csv(CCR_MARKET_DIR "/sample_swaption_normal_vols.csv");
    ASSERT_EQ(q.size(), 24u);
    EXPECT_DOUBLE_EQ(q[0].normal_vol_bp, 118.0);
    for (const auto& x : q) EXPECT_EQ(x.count, 0);
}

TEST(SwaptionVolsCsv, MalformedInputThrows) {
    const std::string h = "expiry_years,tenor_years,normal_vol_bp,count\n";
    EXPECT_THROW((void)market::load_swaption_vols_csv(TempFile(h + "1,2,abc,3\n").path), std::invalid_argument);
    EXPECT_THROW((void)market::load_swaption_vols_csv(TempFile(h + "x,2,80,3\n").path), std::invalid_argument);
    EXPECT_THROW((void)market::load_swaption_vols_csv(TempFile(h + "1,2,80,1.5\n").path), std::invalid_argument);
    EXPECT_THROW((void)market::load_swaption_vols_csv(TempFile(h + "1,2,80,n\n").path), std::invalid_argument);
    EXPECT_THROW((void)market::load_swaption_vols_csv(TempFile(h + "1,2\n").path), std::invalid_argument);
    EXPECT_THROW((void)market::load_swaption_vols_csv(TempFile("a,b,c\n1,2,3\n").path), std::invalid_argument);
    EXPECT_THROW((void)market::load_swaption_vols_csv(TempFile(h + "1,2,NA,0\n").path), std::invalid_argument); // no quote left
    EXPECT_THROW((void)market::load_swaption_vols_csv(CCR_FIXTURE_DIR "/does_not_exist.csv"), std::invalid_argument);
}
