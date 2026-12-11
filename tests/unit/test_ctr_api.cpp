// Semantics of the public CTR / Backbone API: solution state, warm starts,
// validation, value semantics.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "TestRobot.hpp"

#include <limits>
#include <stdexcept>
#include <utility>

using namespace ctr;
using Catch::Matchers::WithinAbs;

TEST_CASE("Version constants match the project version", "[unit][api]")
{
    STATIC_CHECK(kVersionMajor == 4);
    CHECK(std::string(kVersionString).starts_with("4."));
}

TEST_CASE("JointConfig round-trips through its flat form", "[unit][api]")
{
    const JointConfig q{.beta = {-0.1, -0.08, -0.05}, .alpha = {0.1, 0.2, 0.3}};
    const Vec6 v = q.toVector();
    CHECK(v == Vec6{-0.1, -0.08, -0.05, 0.1, 0.2, 0.3});
    CHECK(JointConfig::fromVector(v) == q);
    CHECK_FALSE(JointConfig{} == q);
}

TEST_CASE("A freshly constructed robot holds no solution", "[unit][api]")
{
    const CTR robot = testing::makeReferenceRobot();
    CHECK_FALSE(robot.hasSolution());
    CHECK_FALSE(robot.tipPosition().has_value());
    CHECK(robot.backbone().empty());
    CHECK(robot.warmStart() == ShootingVector(0.0));
    CHECK(robot.configuration() == testing::kHomeConfig);

    const auto J = robot.kinematicJacobian();
    REQUIRE_FALSE(J.has_value());
    CHECK(J.error() == KinematicsError::NotSolved);
}

TEST_CASE("Construction validates nesting and solver settings", "[unit][api]")
{
    SECTION("tubes that do not nest")
    {
        TubeSet tubes = testing::makeReferenceTubes();
        std::swap(tubes[0UL], tubes[2UL]); // outermost first
        CHECK_THROWS_AS(CTR(tubes, testing::kHomeConfig), std::invalid_argument);
    }
    SECTION("invalid settings")
    {
        const auto make = [](const SolverSettings &s)
        { return CTR(testing::makeReferenceTubes(), testing::kHomeConfig, s); };
        CHECK_THROWS_AS(make({.bvpTolerance = 0.0}), std::invalid_argument);
        CHECK_THROWS_AS(make({.bvpTolerance = std::numeric_limits<double>::quiet_NaN()}), std::invalid_argument);
        CHECK_THROWS_AS(make({.integrationStep = 0.1}), std::invalid_argument);
        CHECK_THROWS_AS(make({.integrationStep = 1.0e-7}), std::invalid_argument);
        CHECK_NOTHROW(make({}));
    }
}

TEST_CASE("FK at home converges and reports a sane tip", "[unit][api]")
{
    CTR robot = testing::makeReferenceRobot();
    const FKResult fk = robot.actuate(testing::kHomeConfig);
    REQUIRE(fk);
    CHECK(fk.residual <= testing::kBVPTol);
    CHECK(robot.hasSolution());

    const Vec3 tip = testing::tipOf(robot);
    CHECK(blaze::isfinite(tip));
    CHECK(blaze::norm(tip) <= 0.13 + 1e-9); // the backbone is 0.13 m long at home
    CHECK(blaze::norm(tip) > 0.05);
    CHECK(robot.warmStart() == robot.backbone().shootingVector());
    CHECK(robot.backbone().result().status == SolverStatus::Converged);
}

TEST_CASE("Actuation warm-starts from the previous solution", "[unit][api]")
{
    CTR robot = testing::makeReferenceRobot();
    const JointConfig q = testing::homeWithAlpha(0.0, deg2rad(60.0), deg2rad(120.0));

    const FKResult cold = robot.actuate(q);
    REQUIRE(cold);
    CHECK(cold.iterations > 0UL);

    const FKResult again = robot.actuate(q); // warm: already at the root
    REQUIRE(again);
    CHECK(again.iterations == 0UL);

    const FKResult reseeded = robot.actuate(q, ShootingVector{}); // explicit cold seed
    REQUIRE(reseeded);
    CHECK(reseeded.iterations == cold.iterations);

    robot.resetWarmStart();
    CHECK(robot.warmStart() == ShootingVector(0.0));
}

TEST_CASE("A failed solve keeps the previous warm start", "[unit][api]")
{
    CTR robot = testing::makeReferenceRobot(RootFindingMethod::LevenbergMarquardt);
    REQUIRE(robot.actuate(testing::kHomeConfig));
    const ShootingVector before = robot.warmStart();

    // A documented hard cold start on which pure LM stalls (see test_solvers.cpp).
    const JointConfig hard = testing::homeWithAlpha(deg2rad(-30.0), deg2rad(100.0), deg2rad(-160.0));
    const FKResult fk = robot.actuate(hard, ShootingVector{});
    REQUIRE_FALSE(fk);
    CHECK_FALSE(robot.hasSolution());
    CHECK_FALSE(robot.tipPosition().has_value());
    CHECK(robot.warmStart() == before);
    CHECK_FALSE(robot.backbone().empty()); // the attempted shape is still inspectable
    CHECK_FALSE(robot.backbone().result());
}

TEST_CASE("Modifiers invalidate the solution", "[unit][api]")
{
    CTR robot = testing::makeReferenceRobot();
    REQUIRE(robot.actuate(testing::kHomeConfig));

    SECTION("setConfiguration")
    {
        robot.setConfiguration(testing::homeWithAlpha(0.1, 0.0, 0.0));
    }
    SECTION("setDistalLoad")
    {
        robot.setDistalLoad({.force = {0.0, 0.01, 0.0}});
    }
    SECTION("setSolverSettings")
    {
        robot.setSolverSettings({.integrationStep = 2.0e-3});
    }
    SECTION("setTube")
    {
        robot.setTube(0UL, robot.tubes()[0UL]);
    }

    CHECK_FALSE(robot.hasSolution());
    CHECK_FALSE(robot.kinematicJacobian().has_value());
    CHECK(robot.backbone().result()); // the old shape remains readable
}

TEST_CASE("setTube validates and is all-or-nothing", "[unit][api]")
{
    CTR robot = testing::makeReferenceRobot();
    REQUIRE(robot.actuate(testing::kHomeConfig));
    const Tube original = robot.tubes()[0UL];

    CHECK_THROWS_AS(robot.setTube(NUM_TUBES, original), std::out_of_range);

    TubeParams tooFat = testing::referenceTubeParams(0UL);
    tooFat.outerDiameter = 1.0e-3; // > inner diameter of tube 2 (0.97 mm)
    CHECK_THROWS_AS(robot.setTube(0UL, Tube{tooFat}), std::invalid_argument);
    CHECK(robot.tubes()[0UL].outerDiameter() == original.outerDiameter());
    CHECK(robot.hasSolution()); // unchanged by the failed call

    // A stiffer innermost tube straightens the robot.
    const Vec3 tipBefore = testing::tipOf(robot);
    TubeParams stiffer = testing::referenceTubeParams(0UL);
    stiffer.youngsModulus *= 3.0;
    robot.setTube(0UL, Tube{stiffer});
    REQUIRE(robot.actuate(testing::kHomeConfig));
    CHECK(testing::maxAbsDiff(testing::tipOf(robot), tipBefore) > 1e-5);
}

TEST_CASE("Solver settings are honoured", "[unit][api]")
{
    CTR robot = testing::makeReferenceRobot();
    REQUIRE(robot.actuate(testing::kHomeConfig));
    const std::size_t fine = robot.backbone().size();

    robot.setSolverSettings({.bvpTolerance = testing::kBVPTol, .integrationStep = 4.0e-3});
    CHECK(robot.solverSettings().integrationStep == 4.0e-3);
    REQUIRE(robot.actuate(testing::kHomeConfig));
    CHECK(robot.backbone().size() < fine);

    CHECK_THROWS_AS(robot.setSolverSettings({.bvpTolerance = -1.0}), std::invalid_argument);
    CHECK(robot.solverSettings().integrationStep == 4.0e-3); // unchanged
}

TEST_CASE("Copies are independent", "[unit][api]")
{
    CTR robot = testing::makeReferenceRobot();
    REQUIRE(robot.actuate(testing::kHomeConfig));
    const Vec3 tipBefore = testing::tipOf(robot);

    CTR copy(robot);
    const JointConfig q2 = testing::homeWithAlpha(deg2rad(45.0), 0.0, 0.0);
    REQUIRE(copy.actuate(q2));

    CHECK(testing::maxAbsDiff(testing::tipOf(robot), tipBefore) == 0.0);
    CHECK(robot.configuration() == testing::kHomeConfig);
    CHECK(copy.configuration() == q2);
    CHECK(testing::maxAbsDiff(testing::tipOf(copy), tipBefore) > 1e-6);
}

TEST_CASE("The kinematic Jacobian is a pure query", "[unit][api]")
{
    CTR robot = testing::makeReferenceRobot();
    REQUIRE(robot.actuate(testing::homeWithAlpha(0.0, deg2rad(60.0), deg2rad(120.0))));
    const Vec3 tip = testing::tipOf(robot);
    const ShootingVector warm = robot.warmStart();

    const auto J1 = robot.kinematicJacobian();
    const auto J2 = robot.kinematicJacobian();
    REQUIRE(J1.has_value());
    REQUIRE(J2.has_value());
    CHECK(*J1 == *J2);
    CHECK(testing::tipOf(robot) == tip);
    CHECK(robot.warmStart() == warm);
    CHECK(robot.hasSolution());
}

TEST_CASE("solveIK rejects a non-positive tolerance", "[unit][api]")
{
    CTR robot = testing::makeReferenceRobot();
    CHECK_THROWS_AS(robot.solveIK({0.0, 0.0, 0.1}, 0.0), std::invalid_argument);
    CHECK_THROWS_AS(robot.solveIK({0.0, 0.0, 0.1}, std::numeric_limits<double>::quiet_NaN()), std::invalid_argument);
}

TEST_CASE("Backbone shapes are in meters and consistent", "[unit][backbone]")
{
    CTR robot = testing::makeReferenceRobot();
    REQUIRE(robot.actuate(testing::kHomeConfig));
    const Backbone &bb = robot.backbone();

    const Points backbone = bb.positions();
    REQUIRE(backbone.size() == bb.size());
    CHECK(bb.states().size() == bb.arcLengths().size());
    CHECK(blaze::norm(backbone.front()) < 1e-12);
    CHECK(testing::maxAbsDiff(backbone.back(), bb.tip()) < 1e-12);
    CHECK_THAT(bb.arcLengths().back(), WithinAbs(0.13, 1e-9));
    CHECK_THAT(blaze::norm(bb.tipOrientation()), WithinAbs(1.0, 1e-14));

    const Points t0 = bb.tubeShape(0UL), t1 = bb.tubeShape(1UL), t2 = bb.tubeShape(2UL);
    CHECK(t0.size() == backbone.size());
    CHECK(t0.size() >= t1.size());
    CHECK(t1.size() >= t2.size());
    CHECK(blaze::norm(t1.back()) <= bb.distalEnds()[1UL] + 1e-6);
    CHECK(blaze::norm(t2.back()) <= bb.distalEnds()[2UL] + 1e-6);
    CHECK_THROWS_AS(bb.tubeShape(NUM_TUBES), std::out_of_range);
}

TEST_CASE("A Backbone is an independent snapshot", "[unit][backbone]")
{
    CTR robot = testing::makeReferenceRobot();
    REQUIRE(robot.actuate(testing::kHomeConfig));
    const Backbone snapshot = robot.backbone();
    const Vec3 tip = snapshot.tip();

    REQUIRE(robot.actuate(testing::homeWithAlpha(1.0, 0.0, 0.0)));
    CHECK(snapshot.tip() == tip);
    CHECK(testing::maxAbsDiff(robot.backbone().tip(), tip) > 1e-6);
}

TEST_CASE("An empty Backbone refuses tip queries; mismatched data is rejected", "[unit][backbone]")
{
    const Backbone empty;
    CHECK(empty.empty());
    CHECK(empty.positions().empty());
    CHECK(empty.tubeShape(1UL).empty());
    CHECK_THROWS_AS(empty.tip(), std::logic_error);
    CHECK_THROWS_AS(empty.tipOrientation(), std::logic_error);
    CHECK_THROWS_AS(Backbone({State{}}, {}, Vec3{}, ShootingVector{}, FKResult{}), std::invalid_argument);
}

TEST_CASE("A fully retracted robot degenerates to the base point", "[unit][api]")
{
    CTR robot = testing::makeReferenceRobot();
    const JointConfig retracted{.beta = {-1.0, -1.0, -1.0}, .alpha = {0.0, 0.0, 0.0}};
    REQUIRE(robot.actuate(retracted));
    CHECK(robot.backbone().size() == 1UL);
    CHECK(blaze::norm(testing::tipOf(robot)) == 0.0);
}
