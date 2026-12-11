// Golden-value FK regression tests.
//
// The golden data (golden_fk_data.hpp) was captured from cold zero-guess
// solves with the default solver. These tests pin the FK numerics: any change
// that moves a tip beyond the tolerances below must be an intentional,
// documented numerical change with a justified golden re-capture.

#include <catch2/catch_test_macros.hpp>

#include "TestRobot.hpp"
#include "golden_fk_data.hpp"

#include <algorithm>

using namespace ctr;

namespace
{
// Calibrated to cross-compiler / cross-optimization-level floating-point
// variation (FP contraction shifts the Newton stopping point within the BVP
// tolerance; ~4e-10 m in tips between -O0 and -O3). A genuine numerical
// regression moves tips by orders of magnitude more.
constexpr double kTipTol = 5.0e-9;   // [m]
constexpr double kQuatTol = 1.0e-7;  // quaternion components (sign-normalized)
constexpr double kXStarTol = 1.0e-5; // shooting variables [1/m]
} // namespace

TEST_CASE("Golden FK: configuration grid incl. loaded cases", "[regression][golden]")
{
    for (std::size_t i = 0; i < testing::golden::kNumCases; ++i)
    {
        const auto &g = testing::golden::kCases[i];
        CAPTURE(i, g.q[0UL], g.q[3UL], g.q[4UL], g.q[5UL], g.force[1UL], g.moment[1UL]);

        CTR robot = testing::makeReferenceRobot();
        robot.setDistalLoad({.force = g.force, .moment = g.moment});

        const FKResult fk = robot.actuate(JointConfig::fromVector(g.q), ShootingVector{}); // cold, as captured
        REQUIRE(fk);
        CHECK(fk.residual <= testing::kBVPTol);

        const Backbone &bb = robot.backbone();
        CHECK(blaze::linfNorm(bb.tip() - g.tip) < kTipTol);

        // Raw (unnormalized) state quaternion, compared up to global sign.
        const State &yEnd = bb.states().back();
        const Vec4 quat = blaze::subvector<StateIdx::QUAT_W, 4UL>(yEnd);
        CHECK(std::min(blaze::linfNorm(quat - g.quat), blaze::linfNorm(quat + g.quat)) < kQuatTol);

        CHECK(blaze::linfNorm(bb.shootingVector() - g.xStar) < kXStarTol);
    }
}
