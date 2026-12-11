#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "ctr/Tube.hpp"

#include <limits>
#include <numbers>
#include <stdexcept>

using namespace ctr;
using Catch::Matchers::WithinRel;

namespace
{
TubeParams referenceParams()
{
    return {.outerDiameter = 0.92e-3,
            .innerDiameter = 0.80e-3,
            .youngsModulus = 65.0e9,
            .shearModulus = 24.6e9,
            .straightLength = 190.0e-3,
            .curvedLength = 60.0e-3,
            .precurvature = {25.0, -3.0}};
}
} // namespace

TEST_CASE("Tube stiffness follows the annulus formulas", "[unit][tube]")
{
    const TubeParams p = referenceParams();
    const Tube tube(p);

    const double od4 = std::pow(p.outerDiameter, 4.0);
    const double id4 = std::pow(p.innerDiameter, 4.0);
    CHECK_THAT(tube.bendingStiffness(), WithinRel(p.youngsModulus * std::numbers::pi / 64.0 * (od4 - id4), 1e-12));
    CHECK_THAT(tube.torsionalStiffness(), WithinRel(p.shearModulus * std::numbers::pi / 32.0 * (od4 - id4), 1e-12));
}

TEST_CASE("Tube accessors report the construction parameters", "[unit][tube]")
{
    const TubeParams p = referenceParams();
    const Tube tube(p);

    CHECK(tube.length() == p.straightLength + p.curvedLength);
    CHECK(tube.straightLength() == p.straightLength);
    CHECK(tube.curvedLength() == p.curvedLength);
    CHECK(tube.outerDiameter() == p.outerDiameter);
    CHECK(tube.innerDiameter() == p.innerDiameter);
    CHECK(tube.precurvature() == p.precurvature);

    const TubeParams &back = tube.parameters();
    CHECK(back.youngsModulus == p.youngsModulus);
    CHECK(back.shearModulus == p.shearModulus);
}

TEST_CASE("shearModulusFromPoisson is the isotropic relation", "[unit][tube]")
{
    STATIC_CHECK(shearModulusFromPoisson(2.0, 0.0) == 1.0);
    CHECK_THAT(shearModulusFromPoisson(65.0e9, 0.32), WithinRel(65.0e9 / 2.64, 1e-15));
}

TEST_CASE("Tube construction validates its parameters", "[unit][tube]")
{
    TubeParams p = referenceParams();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();

    SECTION("OD must exceed ID")
    {
        p.outerDiameter = p.innerDiameter;
    }
    SECTION("ID must be positive")
    {
        p.innerDiameter = 0.0;
    }
    SECTION("Young's modulus must be positive")
    {
        p.youngsModulus = 0.0;
    }
    SECTION("shear modulus must be positive")
    {
        p.shearModulus = -1.0;
    }
    SECTION("total length must be positive")
    {
        p.straightLength = 0.0;
        p.curvedLength = 0.0;
    }
    SECTION("negative section length")
    {
        p.curvedLength = -1.0e-3;
    }
    SECTION("NaN is rejected")
    {
        p.youngsModulus = nan;
    }
    SECTION("infinite length is rejected")
    {
        p.straightLength = std::numeric_limits<double>::infinity();
    }
    SECTION("non-finite pre-curvature is rejected")
    {
        p.precurvature[1UL] = nan;
    }

    CHECK_THROWS_AS(Tube(p), std::invalid_argument);
}

TEST_CASE("A purely straight or purely curved tube is valid", "[unit][tube]")
{
    TubeParams p = referenceParams();
    p.curvedLength = 0.0;
    CHECK_NOTHROW(Tube(p));
    p = referenceParams();
    p.straightLength = 0.0;
    CHECK_NOTHROW(Tube(p));
}
