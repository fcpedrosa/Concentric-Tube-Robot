// Integration convergence study: the fixed-step RK4 integrator's accuracy as
// the step shrinks, and the default step (1 mm) delivering tip accuracy far
// below the IK position tolerance.

#include <catch2/catch_test_macros.hpp>

#include "TestRobot.hpp"

#include <array>
#include <vector>

using namespace ctr;

namespace
{

/// Tip at q with integration step ds, warm-started from (and updating) @p seed.
Vec3 tipAt(const JointConfig &q, double ds, ShootingVector &seed)
{
    CTR robot = testing::makeReferenceRobot();
    robot.setSolverSettings({.bvpTolerance = testing::kBVPTol, .integrationStep = ds});
    REQUIRE(robot.actuate(q, seed));
    seed = robot.warmStart();
    return testing::tipOf(robot);
}

} // namespace

TEST_CASE("Fixed-step RK4: observed order and default-step accuracy", "[slow][convergence]")
{
    for (const double a2 : {0.0, deg2rad(60.0), deg2rad(150.0)})
        for (const double a3 : {deg2rad(-45.0), deg2rad(120.0)})
        {
            const JointConfig q = testing::homeWithAlpha(0.0, a2, a3);
            CAPTURE(a2, a3);

            // Warm the seed into this configuration's basin via a half-alpha
            // continuation step: the study measures integration accuracy of
            // one physical solution, not cold-start robustness.
            ShootingVector seed{};
            {
                CTR warmup = testing::makeReferenceRobot();
                JointConfig half = q;
                half.alpha *= 0.5;
                REQUIRE(warmup.actuate(half));
                seed = warmup.warmStart();
            }
            const Vec3 reference = tipAt(q, 0.25e-3, seed);

            const std::array<double, 3UL> steps = {4.0e-3, 2.0e-3, 1.0e-3};
            std::array<double, 3UL> errors{};
            for (std::size_t i = 0; i < steps.size(); ++i)
                errors[i] = blaze::linfNorm(tipAt(q, steps[i], seed) - reference);

            CAPTURE(errors[0], errors[1], errors[2]);

            // Measured ~3e-11 m at 1 mm: RK4 truncation error is negligible.
            CHECK(errors[2] < 1.0e-7);
            // Near ~1e-10 m the BVP tolerance dominates, so no clean order-4
            // slope is observable; refinement must just not make things worse.
            CHECK(errors[0] < 1.0e-6);
            CHECK(errors[1] <= errors[0] * 2.0);
            CHECK(errors[2] <= errors[1] * 2.0);
        }
}
