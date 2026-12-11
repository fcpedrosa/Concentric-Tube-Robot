#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "TestRobot.hpp"
#include "detail/Segmentation.hpp"

#include <algorithm>
#include <array>

using namespace ctr;
using Catch::Matchers::WithinAbs;
using ctr::detail::Segmentation;

TEST_CASE("Segmentation of the reference robot at home", "[unit][segmentation]")
{
    const Segmentation seg(testing::makeReferenceTubes(), testing::kHomeConfig.beta);
    const auto S = seg.transitionPoints();

    // distal ends = L + beta = [0.13, 0.10, 0.05]; curved starts = distal - lc = [0.07, 0.02, 0.01]
    REQUIRE(S.size() == 7UL);
    REQUIRE(seg.size() == 6UL);
    CHECK(std::ranges::is_sorted(S));

    constexpr std::array<double, 7UL> expected = {0.0, 0.01, 0.02, 0.05, 0.07, 0.10, 0.13};
    for (std::size_t i = 0; i < expected.size(); ++i)
        CHECK_THAT(S[i], WithinAbs(expected[i], 1e-9));

    CHECK_THAT(seg.distalEnds()[0UL], WithinAbs(0.13, 1e-9));
    CHECK_THAT(seg.distalEnds()[1UL], WithinAbs(0.10, 1e-9));
    CHECK_THAT(seg.distalEnds()[2UL], WithinAbs(0.05, 1e-9));
    CHECK_THAT(seg.curvedSectionStarts()[0UL], WithinAbs(0.07, 1e-9));
}

TEST_CASE("Segmentation clamps transition points to non-negative arc length", "[unit][segmentation]")
{
    // Tube 1 retracted so far that its curved section starts behind the base:
    // curved start = 0.25 - 0.21 - 0.06 = -0.02 -> clamped to 0 and merged with the base.
    const Segmentation seg(testing::makeReferenceTubes(), {-210.0e-3, -100.0e-3, -80.0e-3});
    const auto S = seg.transitionPoints();

    REQUIRE_FALSE(S.empty());
    CHECK(S.front() == 0.0);
    CHECK(std::ranges::all_of(S, [](double s) { return s >= 0.0; }));
    CHECK(std::ranges::is_sorted(S));
    CHECK(std::ranges::adjacent_find(S) == S.end()); // merged: no duplicates
    for (std::size_t i = 0; i < NUM_TUBES; ++i)
        CHECK(seg.distalEnds()[i] >= 0.0);
}

TEST_CASE("Coincident transition points are merged", "[unit][segmentation]")
{
    // Tube 2's distal end (0.20 + beta2) placed exactly on tube 1's curved start (0.07).
    const Segmentation seg(testing::makeReferenceTubes(), {-120.0e-3, -130.0e-3, -80.0e-3});
    const auto S = seg.transitionPoints();
    CHECK(std::ranges::count_if(S, [](double s) { return std::fabs(s - 0.07) < 1e-9; }) == 1);
    CHECK(seg.size() + 1UL == S.size());
}

TEST_CASE("A fully retracted robot has no segment", "[unit][segmentation]")
{
    const Segmentation seg(testing::makeReferenceTubes(), {-1.0, -1.0, -1.0});
    CHECK(seg.size() == 0UL);
    CHECK(seg.transitionPoints().size() == 1UL);
}

TEST_CASE("Segment properties honor tube presence and curved sections", "[unit][segmentation]")
{
    const auto tubes = testing::makeReferenceTubes();
    const Segmentation seg(tubes, testing::kHomeConfig.beta);
    REQUIRE(seg.size() == 6UL);

    // Segments: [0,.01] [.01,.02] [.02,.05] [.05,.07] [.07,.10] [.10,.13]
    for (std::size_t k = 0; k < 6UL; ++k)
    {
        CAPTURE(k);
        const auto &p = seg.segment(k);
        CHECK(p.EI[0UL] == tubes[0UL].bendingStiffness()); // tube 1 spans every segment
        CHECK(p.GJ[0UL] == tubes[0UL].torsionalStiffness());
        CHECK((p.EI[2UL] > 0.0) == (k < 3UL));                         // tube 3 ends at 0.05
        CHECK((p.precurvatureX[0UL] > 0.0) == (k >= 4UL));             // tube 1 curved from 0.07
        CHECK((p.precurvatureX[2UL] > 0.0) == (k == 1UL || k == 2UL)); // tube 3 curved over [0.01, 0.05]
        CHECK(p.precurvatureY[0UL] == 0.0);
    }
}
