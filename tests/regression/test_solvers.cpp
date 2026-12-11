// Cross-validation of the BVP solver suite on the robot, and loaded cases.

#include <catch2/catch_test_macros.hpp>

#include "TestRobot.hpp"

#include <array>
#include <cmath>
#include <vector>

using namespace ctr;

namespace
{

std::vector<JointConfig> configGrid()
{
    std::vector<JointConfig> grid;
    for (const double a2 : {0.0, deg2rad(60.0), deg2rad(170.0)})
        for (const double a3 : {0.0, deg2rad(-45.0), deg2rad(120.0)})
            grid.push_back(testing::homeWithAlpha(0.0, a2, a3));
    grid.push_back({.beta = {-100.0e-3, -85.0e-3, -70.0e-3}, .alpha = {0.0, deg2rad(90.0), deg2rad(-120.0)}});
    return grid;
}

constexpr std::array<RootFindingMethod, 4UL> kAllMethods = {
    RootFindingMethod::ModifiedNewtonRaphson, RootFindingMethod::LevenbergMarquardt, RootFindingMethod::PowellDogLeg,
    RootFindingMethod::Broyden};

// α = [−30, 100, −160]°: a documented hard cold start. Newton-type iterations
// descend into a non-root local minimum of ‖F‖² (residue ~0.097); Broyden's
// quasi-Newton path escapes it, which is why the default solver's fallback
// cascade tries a zero-restarted Broyden first.
const JointConfig kHard = testing::homeWithAlpha(deg2rad(-30.0), deg2rad(100.0), deg2rad(-160.0));

} // namespace

TEST_CASE("All solvers agree on the converged shooting solution", "[regression][solvers]")
{
    for (const JointConfig &q : configGrid())
    {
        CAPTURE(q.beta[0UL], q.alpha[1UL], q.alpha[2UL]);

        CTR reference = testing::makeReferenceRobot();
        REQUIRE(reference.actuate(q));
        const Vec3 tipRef = testing::tipOf(reference);

        for (const RootFindingMethod method : kAllMethods)
        {
            CAPTURE(static_cast<int>(method));
            CTR robot = testing::makeReferenceRobot(method);
            const FKResult fk = robot.actuate(q);
            REQUIRE(fk);
            CHECK(fk.residual <= testing::kBVPTol);
            CHECK(testing::maxAbsDiff(testing::tipOf(robot), tipRef) < 5.0e-6);
            // Different solvers stop at different points within the tolerance.
            CHECK(blaze::linfNorm(robot.warmStart() - reference.warmStart()) < 1.0e-3);
        }
    }
}

TEST_CASE("Externally loaded robot converges (distal force)", "[regression][solvers][loaded]")
{
    for (const RootFindingMethod method :
         {RootFindingMethod::ModifiedNewtonRaphson, RootFindingMethod::LevenbergMarquardt})
    {
        CAPTURE(static_cast<int>(method));

        CTR robot = testing::makeReferenceRobot(method);
        REQUIRE(robot.actuate(testing::kHomeConfig));
        const Vec3 tipUnloaded = testing::tipOf(robot);

        robot.setDistalLoad({.force = {0.0, 0.02, 0.0}}); // 20 mN lateral tip load
        const FKResult fk = robot.actuate(testing::kHomeConfig, ShootingVector{});
        REQUIRE(fk);
        CHECK(fk.residual <= testing::kBVPTol);
        CHECK(testing::maxAbsDiff(testing::tipOf(robot), tipUnloaded) > 1.0e-4); // visibly deflected
        CHECK(blaze::norm(testing::tipOf(robot)) <= 0.13 + 1e-9);                // still physical
    }
}

TEST_CASE("Loaded robot with distal moment converges", "[regression][solvers][loaded]")
{
    CTR robot = testing::makeReferenceRobot();
    robot.setDistalLoad({.moment = {0.0, 2.0e-3, 0.0}}); // 2 mN·m
    const FKResult fk = robot.actuate(testing::kHomeConfig);
    REQUIRE(fk);
    CHECK(fk.residual <= testing::kBVPTol);
    CHECK(blaze::isfinite(testing::tipOf(robot)));
}

TEST_CASE("Kinematic Jacobian under load", "[regression][solvers][loaded]")
{
    CTR robot = testing::makeReferenceRobot();
    robot.setDistalLoad({.force = {0.01, 0.0, 0.0}});
    REQUIRE(robot.actuate(testing::homeWithAlpha(0.0, deg2rad(60.0), 0.0)));
    const auto J = robot.kinematicJacobian();
    REQUIRE(J.has_value());
    CHECK(blaze::isfinite(*J));
    CHECK(blaze::linfNorm(*J) > 0.0);
}

TEST_CASE("Hard cold-start configuration: honest failure and Broyden escape", "[regression][solvers]")
{
    SECTION("Pure Newton-type solvers fail honestly (no fake convergence, finite residual)")
    {
        for (const RootFindingMethod method : {RootFindingMethod::LevenbergMarquardt, RootFindingMethod::PowellDogLeg})
        {
            CAPTURE(static_cast<int>(method));
            CTR robot = testing::makeReferenceRobot(method);
            const FKResult fk = robot.actuate(kHard);
            CHECK_FALSE(fk);
            CHECK(std::isfinite(fk.residual));
            CHECK(fk.residual > testing::kBVPTol);
        }
    }

    SECTION("The default solver converges via its Broyden fallback stage")
    {
        CTR robot = testing::makeReferenceRobot(RootFindingMethod::ModifiedNewtonRaphson);
        const FKResult fk = robot.actuate(kHard);
        REQUIRE(fk);
        CHECK(fk.residual <= testing::kBVPTol);
    }

    SECTION("Broyden converges cold")
    {
        CTR robot = testing::makeReferenceRobot(RootFindingMethod::Broyden);
        const FKResult fk = robot.actuate(kHard);
        REQUIRE(fk);
        CHECK(fk.residual <= testing::kBVPTol);
    }

    SECTION("Warm-start continuation reaches the configuration")
    {
        CTR robot = testing::makeReferenceRobot();
        bool ok = true;
        for (int step = 1; step <= 4 && ok; ++step)
        {
            JointConfig qi = kHard;
            qi.alpha *= step / 4.0;
            ok = static_cast<bool>(robot.actuate(qi)); // each solve warm-starts from the last
        }
        CHECK(ok);
    }
}

TEST_CASE("Unloaded fast path matches the full 5-unknown solve", "[regression][solvers]")
{
    // Forcing the full 5-unknown path with a numerically negligible distal
    // force must give the same physical solution as the 3-unknown fast path.
    for (const JointConfig &q : configGrid())
    {
        CAPTURE(q.alpha[1UL], q.alpha[2UL]);

        CTR fast = testing::makeReferenceRobot();
        REQUIRE(fast.actuate(q));

        CTR full = testing::makeReferenceRobot();
        full.setDistalLoad({.force = {0.0, 0.0, 1.0e-30}});
        REQUIRE(full.actuate(q));

        CHECK(testing::maxAbsDiff(testing::tipOf(fast), testing::tipOf(full)) < 5.0e-8);
        CHECK(blaze::linfNorm(fast.warmStart() - full.warmStart()) < 1.0e-5);
    }
}

TEST_CASE("Re-actuating at the converged solution is a fixed point", "[regression][solvers]")
{
    // Guards the line-search bookkeeping: the recorded trajectory must belong
    // exactly to the shooting vector the solver returns.
    CTR robot = testing::makeReferenceRobot();
    const JointConfig q = testing::homeWithAlpha(0.0, deg2rad(60.0), deg2rad(120.0));

    REQUIRE(robot.actuate(q));
    const Vec3 tip1 = testing::tipOf(robot);
    const ShootingVector x1 = robot.warmStart();

    const FKResult fk2 = robot.actuate(q);
    REQUIRE(fk2);
    CHECK(fk2.iterations == 0UL);
    CHECK(testing::maxAbsDiff(testing::tipOf(robot), tip1) < 1.0e-12);
    CHECK(blaze::linfNorm(robot.warmStart() - x1) < 1.0e-12);
}
