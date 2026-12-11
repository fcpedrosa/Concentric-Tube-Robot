// Inverse-kinematics regression tests: Jacobian correctness, FK -> IK -> FK
// round trips, convergence budgets, joint limits and honest failure semantics.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "TestRobot.hpp"
#include "detail/TelescopicLimits.hpp"

#include <vector>

using namespace ctr;

namespace
{
constexpr double kPosTol = 5.0e-4; // 0.5 mm, matching the demo

/// Tip reached by FK at q (a reachable target by construction).
Vec3 tipAt(const JointConfig &q)
{
    CTR probe = testing::makeReferenceRobot();
    REQUIRE(probe.actuate(q));
    return testing::tipOf(probe);
}
} // namespace

TEST_CASE("Total kinematic Jacobian matches central differences with full BVP re-solve", "[regression][ik]")
{
    // Reference: d(tip)/dq by central differences where each perturbed
    // configuration is fully RE-SOLVED (warm-started), i.e. the true total
    // derivative along the equilibrium manifold, which is exactly what the
    // IFT-based kinematicJacobian claims to compute.
    const std::vector<JointConfig> configs = {
        testing::kHomeConfig,
        testing::homeWithAlpha(0.0, deg2rad(60.0), deg2rad(120.0)),
        {.beta = {-100.0e-3, -85.0e-3, -70.0e-3}, .alpha = {deg2rad(30.0), deg2rad(-60.0), deg2rad(90.0)}},
    };

    for (const JointConfig &q0 : configs)
    {
        CAPTURE(q0.beta[0UL], q0.alpha[0UL], q0.alpha[1UL], q0.alpha[2UL]);

        CTR robot = testing::makeReferenceRobot();
        REQUIRE(robot.actuate(q0));

        const auto J = robot.kinematicJacobian();
        REQUIRE(J.has_value());
        REQUIRE(blaze::isfinite(*J));

        const Vec6 v0 = q0.toVector();
        for (std::size_t i = 0UL; i < NUM_JOINTS; ++i)
        {
            const double delta = (i < NUM_TUBES) ? 1.0e-4 : 1.0e-3;
            Vec6 vp = v0, vm = v0;
            vp[i] += delta;
            vm[i] -= delta;

            CTR rp = robot, rm = robot; // copies keep the warm start
            REQUIRE(rp.actuate(JointConfig::fromVector(vp)));
            REQUIRE(rm.actuate(JointConfig::fromVector(vm)));

            const Vec3 col = (testing::tipOf(rp) - testing::tipOf(rm)) / (2.0 * delta);
            const double colNorm = blaze::norm(col);
            const double err = blaze::norm(blaze::column(*J, i) - col);

            CAPTURE(i, colNorm, err);
            // The reference carries solver stopping-point noise of ~5e-4
            // absolute (tips resolved to the BVP tolerance, divided by 2δ),
            // so the gate cannot be tighter than ~1e-3 relative.
            if (colNorm > 1.0e-3)
                CHECK(err / colNorm < 2.5e-3);
            else
                CHECK(err < 1.0e-5);
        }
    }
}

TEST_CASE("IK: FK -> IK -> FK round trips", "[regression][ik]")
{
    JointConfig retracted = testing::homeWithAlpha(deg2rad(20.0), 0.0, 0.0);
    retracted.beta[0UL] += 8.0e-3;

    const std::vector<JointConfig> targetConfigs = {
        testing::homeWithAlpha(0.0, deg2rad(30.0), 0.0),
        testing::homeWithAlpha(0.0, deg2rad(75.0), deg2rad(-45.0)),
        retracted,
        {.beta = {-110.0e-3, -95.0e-3, -78.0e-3}, .alpha = {0.0, deg2rad(-60.0), deg2rad(60.0)}},
        testing::homeWithAlpha(deg2rad(45.0), deg2rad(45.0), deg2rad(100.0)),
    };

    std::size_t totalIterations = 0UL;
    for (const JointConfig &qStar : targetConfigs)
    {
        CAPTURE(qStar.beta[0UL], qStar.alpha[0UL], qStar.alpha[1UL], qStar.alpha[2UL]);
        const Vec3 target = tipAt(qStar);

        CTR robot = testing::makeReferenceRobot();
        REQUIRE(robot.actuate(testing::kHomeConfig));

        const IKResult ik = robot.solveIK(target, kPosTol);
        CAPTURE(ik.positionError, ik.iterations);
        CHECK(ik.converged);
        CHECK(ik.positionError <= kPosTol);
        CHECK(ik.iterations <= 30UL);

        // The returned state is self-consistent.
        CHECK(robot.hasSolution());
        CHECK(testing::maxAbsDiff(testing::tipOf(robot), target) <= kPosTol * 2.0);
        CHECK(robot.configuration() == ik.q);

        totalIterations += ik.iterations;
    }
    CAPTURE(totalIterations);
    CHECK(totalIterations <= 100UL);
}

TEST_CASE("IK: reachable target requiring a large telescoping excursion", "[regression][ik]")
{
    // Needs 25/30/45 mm of β and drives the iterate onto the tube-clearance
    // face, where a naive per-coordinate clamp against the neighbours'
    // pre-step β deadlocks (β₁ cannot advance until β₂ has, and vice versa).
    const JointConfig qStar{.beta = {-95.0e-3, -70.0e-3, -35.0e-3}, .alpha = {0.0, deg2rad(60.0), deg2rad(-75.0)}};
    const Vec3 target = tipAt(qStar);

    CTR robot = testing::makeReferenceRobot();
    REQUIRE(robot.actuate(testing::kHomeConfig));

    const IKOptions options{};
    const IKResult ik = robot.solveIK(target, kPosTol, options);
    CAPTURE(ik.positionError, ik.iterations);
    CHECK(ik.converged);
    CHECK(ik.positionError <= kPosTol);
    CHECK(testing::maxAbsDiff(testing::tipOf(robot), target) <= kPosTol * 2.0);
    CHECK(ik.iterations <= 60UL); // the deadlock burned every iteration it was given

    // The returned configuration satisfies the telescoping limits.
    const detail::TelescopicLimits limits(robot.tubes(), options.tubeClearance);
    CAPTURE(ik.q.beta[0UL], ik.q.beta[1UL], ik.q.beta[2UL]);
    CHECK(limits.contains(ik.q.beta));
    CHECK(ik.q.beta[1UL] - ik.q.beta[0UL] >= options.tubeClearance - 1e-9);
    CHECK(ik.q.beta[2UL] - ik.q.beta[1UL] >= options.tubeClearance - 1e-9);
}

TEST_CASE("IK: unreachable target reports failure honestly", "[regression][ik]")
{
    CTR robot = testing::makeReferenceRobot();
    REQUIRE(robot.actuate(testing::kHomeConfig));

    // Far outside the workspace (the backbone is at most 0.13 m long).
    const IKResult ik = robot.solveIK({0.0, 0.0, 0.5}, kPosTol);
    CHECK_FALSE(ik);
    CHECK(std::isfinite(ik.positionError));
    CHECK(ik.positionError > 0.3);

    // The object is left in a consistent, converged FK state.
    CHECK(ik.lastBVPStatus == SolverStatus::Converged);
    CHECK(robot.hasSolution());
    CHECK(blaze::isfinite(testing::tipOf(robot)));
}

TEST_CASE("IK: repeated solves warm-start and remain stable", "[regression][ik]")
{
    CTR robot = testing::makeReferenceRobot();
    REQUIRE(robot.actuate(testing::kHomeConfig));

    Vec3 target = testing::tipOf(robot);
    for (std::size_t i = 1UL; i <= 5UL; ++i)
    {
        target[1UL] += 2.0e-3;
        const IKResult ik = robot.solveIK(target, kPosTol);
        CAPTURE(i, ik.positionError, ik.iterations);
        CHECK(ik.converged);
        CHECK(ik.iterations <= 10UL);
    }
}

TEST_CASE("IK: a larger tube clearance is respected", "[regression][ik]")
{
    CTR robot = testing::makeReferenceRobot();
    REQUIRE(robot.actuate(testing::kHomeConfig));

    // Pull the target in a direction that wants β₁ and β₂ to converge.
    const Vec3 target = tipAt({.beta = {-95.0e-3, -90.0e-3, -80.0e-3}, .alpha = {0.0, 0.0, 0.0}});
    IKOptions options;
    options.tubeClearance = 15.0e-3;
    const IKResult ik = robot.solveIK(target, kPosTol, options);
    CHECK(detail::TelescopicLimits(robot.tubes(), options.tubeClearance).contains(ik.q.beta));
}
