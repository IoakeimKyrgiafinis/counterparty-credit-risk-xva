// Phase 5 credit curve tests: hazard curve, CDS bootstrap (acceptance test 1) and the CSV loader.
#include "ccr/credit/hazard_curve.hpp"
#include "test_helpers.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ccr;
using credit::CdsQuote;
using credit::HazardCurve;

namespace {

const std::vector<double> kTenors{0.5, 1, 2, 3, 5, 7, 10};

std::vector<CdsQuote> flat_quotes(double bp) {
    std::vector<CdsQuote> q;
    for (const double t : kTenors) q.push_back({t, bp});
    return q;
}

std::string write_tmp(const std::string& name, const std::string& text) {
    const std::string path = (std::filesystem::temp_directory_path() / name).string();
    std::ofstream(path) << text;
    return path;
}

// Independent CDS legs: continuous-time quadrature of the protection leg, int (1-R) P(u) (-dS(u)), on a much
// finer grid (1/2000 y, midpoint rule) than the library's 1/52 y sub-steps, and the premium annuity with the
// accrual-on-default integral done on the same fine grid: sum over premium periods of
// alpha P(t_i) S(t_i) + int_{period} (u - t_{i-1}) P(u) (-dS(u)).
struct FineLegs {
    double protection, annuity;
};
FineLegs fine_legs(const curve::DiscountCurve& d, const HazardCurve& h, double tenor) {
    constexpr double kStep = 1.0 / 2000;
    const int n = static_cast<int>(std::lround(tenor / kStep));
    double prot = 0.0, accrual = 0.0, annuity = 0.0;
    for (int k = 0; k < n; ++k) {
        const double u0 = k * kStep, u1 = (k + 1) * kStep, um = 0.5 * (u0 + u1);
        const double dpd = h.survival(u0) - h.survival(u1);
        prot += d.df(um) * dpd;
        const double period_start = std::floor(um / 0.25 + 1e-12) * 0.25;
        accrual += (um - period_start) * d.df(um) * dpd;
    }
    for (int i = 1; i <= static_cast<int>(std::lround(tenor / 0.25)); ++i) annuity += 0.25 * d.df(0.25 * i) * h.survival(0.25 * i);
    return {(1.0 - h.recovery()) * prot, annuity + accrual};
}

} // namespace

// ---- HazardCurve -------------------------------------------------------------------------------------

TEST(HazardCurve, SurvivalIsExpOfIntegratedPiecewiseConstantHazard) {
    const HazardCurve h({1.0, 3.0, 5.0}, {0.01, 0.02, 0.04}, 0.4);
    EXPECT_DOUBLE_EQ(h.survival(0.0), 1.0);
    EXPECT_NEAR(h.survival(0.5), std::exp(-0.005), 1e-15);
    EXPECT_NEAR(h.survival(1.0), std::exp(-0.01), 1e-15);
    EXPECT_NEAR(h.survival(2.0), std::exp(-(0.01 + 0.02)), 1e-15);
    EXPECT_NEAR(h.survival(4.0), std::exp(-(0.01 + 0.04 + 0.04)), 1e-15);
    // flat extrapolation of the last hazard
    EXPECT_NEAR(h.survival(8.0), std::exp(-(0.01 + 0.04 + 0.08 + 0.12)), 1e-15);
    EXPECT_NEAR(h.default_prob(2.0, 4.0), std::exp(-0.03) - std::exp(-0.09), 1e-15);
    EXPECT_EQ(h.default_prob(2.0, 2.0), 0.0);
    // hazard() is right-continuous and flat after the last time
    EXPECT_EQ(h.hazard(0.0), 0.01);
    EXPECT_EQ(h.hazard(0.999), 0.01);
    EXPECT_EQ(h.hazard(1.0), 0.02);
    EXPECT_EQ(h.hazard(4.99), 0.04);
    EXPECT_EQ(h.hazard(5.0), 0.04);
    EXPECT_EQ(h.hazard(50.0), 0.04);
    // numerical integral of hazard(): midpoint rule with a step dividing every breakpoint -> exact for a step function
    double integral = 0.0;
    for (int k = 0; k < 800; ++k) integral += h.hazard((k + 0.5) * 0.01) * 0.01;
    EXPECT_NEAR(integral, h.cum_hazard(8.0), 1e-12);
    EXPECT_DOUBLE_EQ(HazardCurve().survival(7.0), 1.0);
    EXPECT_NEAR(HazardCurve::flat(0.03).survival(2.0), std::exp(-0.06), 1e-15);
}

TEST(HazardCurve, ValidatesInputs) {
    EXPECT_THROW(HazardCurve({}, {}, 0.4), std::invalid_argument);
    EXPECT_THROW(HazardCurve({1.0, 2.0}, {0.01}, 0.4), std::invalid_argument);
    EXPECT_THROW(HazardCurve({0.0, 2.0}, {0.01, 0.01}, 0.4), std::invalid_argument);
    EXPECT_THROW(HazardCurve({2.0, 1.0}, {0.01, 0.01}, 0.4), std::invalid_argument);
    EXPECT_THROW(HazardCurve({1.0}, {-0.01}, 0.4), std::invalid_argument);
    EXPECT_THROW(HazardCurve({1.0}, {std::nan("")}, 0.4), std::invalid_argument);
    EXPECT_THROW(HazardCurve({1.0}, {0.01}, 1.1), std::invalid_argument);
    EXPECT_THROW(HazardCurve({1.0}, {0.01}, -0.1), std::invalid_argument);
    EXPECT_NO_THROW(HazardCurve({1.0}, {0.01}, 1.0)); // R = 1 is allowed (zero loss), only the bootstrap needs R < 1
    const HazardCurve h = HazardCurve::flat(0.01);
    EXPECT_THROW((void)h.survival(-1.0), std::invalid_argument);
    EXPECT_THROW((void)h.survival(std::nan("")), std::invalid_argument);
    EXPECT_THROW((void)h.default_prob(2.0, 1.0), std::invalid_argument);
}

// ---- acceptance test 1: bootstrap -------------------------------------------------------------------------

TEST(CdsBootstrap, RepricesEveryInputOfTheSampleFile) {
    const auto disc = test::sample_curve();
    const auto all = credit::load_cds_spreads_csv(CCR_MARKET_DIR "/sample_cds_spreads.csv");
    ASSERT_EQ(all.size(), 4u);
    for (const auto& [name, quotes] : all) {
        ASSERT_EQ(quotes.size(), kTenors.size()) << name;
        const auto h = credit::bootstrap_hazard_curve(disc, quotes, 0.4);
        // Spec: every input CDS reprices to zero within 1e-10 of notional.
        EXPECT_LT(credit::max_reprice_error(disc, h, quotes), 1e-10) << name;
        for (const auto& hz : h.hazards()) EXPECT_GE(hz, 0.0) << name;
        for (const auto& q : quotes)
            EXPECT_NEAR(credit::cds_par_spread(disc, h, q.tenor) * 1e4, q.spread_bp, 1e-6) << name << " " << q.tenor;
        // survival decreasing, probabilities consistent
        double prev = 1.0;
        for (double t = 0.25; t <= 12.0; t += 0.25) {
            EXPECT_LE(h.survival(t), prev);
            prev = h.survival(t);
        }
        EXPECT_NEAR(h.default_prob(0.0, 5.0), 1.0 - h.survival(5.0), 1e-15);
    }
}

TEST(CdsBootstrap, LegsAgreeWithAFineIndependentQuadrature) {
    const auto disc = test::sample_curve();
    const auto quotes = credit::load_cds_spreads_csv(CCR_MARKET_DIR "/sample_cds_spreads.csv").at("counterparty");
    const auto h = credit::bootstrap_hazard_curve(disc, quotes, 0.4);
    for (const double T : {1.0, 3.0, 10.0}) {
        const auto lib = credit::cds_legs(disc, h, T);
        const auto ref = fine_legs(disc, h, T);
        // The library protection leg uses 1/52 y midpoint sub-steps, the reference 1/2000 y: the midpoint rule
        // error is ~ (h^2 / 24) (r + lambda)^2 ~ 1e-8 relative, so 1e-6. The annuity's accrual-on-default is
        // the library's mid-period approximation of an integral of a (nearly linear) kernel against -dS:
        // observed ~1e-5 relative; 1e-4 allows for it.
        EXPECT_NEAR(lib.protection, ref.protection, 1e-6 * ref.protection) << T;
        EXPECT_NEAR(lib.annuity, ref.annuity, 1e-4 * ref.annuity) << T;
    }
}

TEST(CdsBootstrap, CreditTriangleOnAFlatSpread) {
    const auto disc = test::sample_curve();
    for (const double R : {0.2, 0.4, 0.6}) {
        for (const double bp : {50.0, 150.0, 400.0}) {
            const auto h = credit::bootstrap_hazard_curve(disc, flat_quotes(bp), R);
            const double expect = bp * 1e-4 / (1.0 - R);
            for (const double hz : h.hazards()) {
                // lambda = s / (1 - R) holds for continuous premium payment; the quarterly premium with
                // mid-period accrual and the 1/52 y protection grid differ by O(s dt): observed < 0.5%, 1% allowed.
                EXPECT_NEAR(hz, expect, 0.01 * expect) << "R=" << R << " s=" << bp;
            }
            EXPECT_LT(credit::max_reprice_error(disc, h, flat_quotes(bp)), 1e-10);
        }
    }
}

TEST(CdsBootstrap, ZeroSpreadGivesZeroHazardAndRecoveryDoesNotChangeTheSpreadCurve) {
    const auto disc = test::sample_curve();
    const auto h0 = credit::bootstrap_hazard_curve(disc, flat_quotes(0.0), 0.4);
    for (const double hz : h0.hazards()) EXPECT_EQ(hz, 0.0);
    EXPECT_EQ(h0.survival(10.0), 1.0);
    // Both recoveries reprice the same quotes; the lower recovery needs the lower hazard.
    const auto hl = credit::bootstrap_hazard_curve(disc, flat_quotes(100.0), 0.2);
    const auto hh = credit::bootstrap_hazard_curve(disc, flat_quotes(100.0), 0.6);
    EXPECT_LT(hl.hazard(1.0), hh.hazard(1.0));
}

TEST(CdsBootstrap, ShortLastPeriodAndOddTenorsReprice) {
    const auto disc = test::sample_curve();
    const std::vector<CdsQuote> q{{0.3, 90.0}, {1.1, 110.0}, {2.6, 140.0}};
    const auto h = credit::bootstrap_hazard_curve(disc, q, 0.4);
    EXPECT_LT(credit::max_reprice_error(disc, h, q), 1e-10);
}

TEST(CdsBootstrap, RejectsArbitrageAndBadInput) {
    const auto disc = test::sample_curve();
    // Negative spread: no hazard >= 0 reprices it.
    EXPECT_THROW((void)credit::bootstrap_hazard_curve(disc, std::vector<CdsQuote>{{1.0, -10.0}}), std::invalid_argument);
    // Inverted curve: the 5y spread is far below what the 3y spread already implies, the 3-5y forward hazard
    // would be negative. The message names the tenor.
    const std::vector<CdsQuote> inv{{1.0, 100.0}, {3.0, 300.0}, {5.0, 100.0}};
    try {
        (void)credit::bootstrap_hazard_curve(disc, inv);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("5y"), std::string::npos) << e.what();
    }
    EXPECT_THROW((void)credit::bootstrap_hazard_curve(disc, std::vector<CdsQuote>{}), std::invalid_argument);
    EXPECT_THROW((void)credit::bootstrap_hazard_curve(disc, std::vector<CdsQuote>{{2.0, 100.0}, {1.0, 100.0}}), std::invalid_argument);
    EXPECT_THROW((void)credit::bootstrap_hazard_curve(disc, std::vector<CdsQuote>{{1.0, 100.0}, {1.0, 100.0}}), std::invalid_argument);
    EXPECT_THROW((void)credit::bootstrap_hazard_curve(disc, std::vector<CdsQuote>{{0.0, 100.0}}), std::invalid_argument);
    EXPECT_THROW((void)credit::bootstrap_hazard_curve(disc, std::vector<CdsQuote>{{1.0, std::nan("")}}), std::invalid_argument);
    EXPECT_THROW((void)credit::bootstrap_hazard_curve(disc, flat_quotes(100.0), 1.0), std::invalid_argument);
    EXPECT_THROW((void)credit::bootstrap_hazard_curve(disc, flat_quotes(100.0), -0.1), std::invalid_argument);
    EXPECT_THROW((void)credit::bootstrap_hazard_curve(curve::DiscountCurve{}, flat_quotes(100.0)), std::invalid_argument);
    EXPECT_THROW((void)credit::cds_legs(disc, HazardCurve(), 0.0), std::invalid_argument);
}

TEST(CdsBootstrap, BumpQuotes) {
    const auto q = flat_quotes(100.0);
    const auto one = credit::bump_quotes(q, 2, 1.0);
    for (std::size_t k = 0; k < q.size(); ++k) EXPECT_EQ(one[k].spread_bp, k == 2 ? 101.0 : 100.0);
    const auto all = credit::bump_quotes(q, q.size(), 1.0);
    for (const auto& x : all) EXPECT_EQ(x.spread_bp, 101.0);
}

// ---- CSV loader -----------------------------------------------------------------------------------------

TEST(CdsCsv, SampleFileHasTheFourNames) {
    const auto all = credit::load_cds_spreads_csv(CCR_MARKET_DIR "/sample_cds_spreads.csv");
    for (const char* n : {"counterparty", "own", "FUND_B", "CORP_C"}) ASSERT_TRUE(all.count(n)) << n;
    const auto& c = all.at("counterparty");
    EXPECT_EQ(c.front().spread_bp, 80.0);
    EXPECT_EQ(c.back().spread_bp, 180.0);
    EXPECT_EQ(all.at("own").front().spread_bp, 50.0);
    EXPECT_EQ(all.at("own").back().spread_bp, 100.0);
    EXPECT_EQ(all.at("FUND_B").front().spread_bp, 120.0);
    EXPECT_EQ(all.at("FUND_B").back().spread_bp, 260.0);
    EXPECT_EQ(all.at("CORP_C").front().spread_bp, 200.0);
    EXPECT_EQ(all.at("CORP_C").back().spread_bp, 380.0);
}

TEST(CdsCsv, ParsesSortsAndRejectsBadFiles) {
    const auto ok = write_tmp("ccr_tmp_cds_ok.csv",
                              "# comment\n\nname,tenor_years,par_spread_bp\nA,5,150\nA,1,100\r\nB,2,75.5\n");
    const auto m = credit::load_cds_spreads_csv(ok);
    ASSERT_EQ(m.size(), 2u);
    ASSERT_EQ(m.at("A").size(), 2u);
    EXPECT_EQ(m.at("A")[0].tenor, 1.0); // sorted by tenor
    EXPECT_EQ(m.at("A")[1].spread_bp, 150.0);
    EXPECT_EQ(m.at("B")[0].spread_bp, 75.5);

    EXPECT_THROW((void)credit::load_cds_spreads_csv((std::filesystem::temp_directory_path() / "ccr_no_such_cds.csv").string()),
                 std::invalid_argument);
    EXPECT_THROW((void)credit::load_cds_spreads_csv(write_tmp("ccr_tmp_cds_h.csv", "name,tenor,spread\nA,1,100\n")), std::invalid_argument);
    EXPECT_THROW((void)credit::load_cds_spreads_csv(write_tmp("ccr_tmp_cds_e.csv", "name,tenor_years,par_spread_bp\n")), std::invalid_argument);
    EXPECT_THROW((void)credit::load_cds_spreads_csv(write_tmp("ccr_tmp_cds_n.csv", "name,tenor_years,par_spread_bp\nA,1,abc\n")), std::invalid_argument);
    EXPECT_THROW((void)credit::load_cds_spreads_csv(write_tmp("ccr_tmp_cds_c.csv", "name,tenor_years,par_spread_bp\nA,1\n")), std::invalid_argument);
    EXPECT_THROW((void)credit::load_cds_spreads_csv(write_tmp("ccr_tmp_cds_d.csv", "name,tenor_years,par_spread_bp\nA,1,100\nA,1,110\n")), std::invalid_argument);
    EXPECT_THROW((void)credit::load_cds_spreads_csv(write_tmp("ccr_tmp_cds_t.csv", "name,tenor_years,par_spread_bp\nA,0,100\n")), std::invalid_argument);
    EXPECT_THROW((void)credit::load_cds_spreads_csv(write_tmp("ccr_tmp_cds_m.csv", "name,tenor_years,par_spread_bp\n,1,100\n")), std::invalid_argument);
    // the message names file and line
    try {
        (void)credit::load_cds_spreads_csv(write_tmp("ccr_tmp_cds_l.csv", "name,tenor_years,par_spread_bp\nA,1,100\nA,x,100\n"));
        FAIL();
    } catch (const std::invalid_argument& e) {
        EXPECT_NE(std::string(e.what()).find("ccr_tmp_cds_l.csv:3"), std::string::npos) << e.what();
    }
}
