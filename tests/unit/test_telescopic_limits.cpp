#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "TestRobot.hpp"
#include "detail/TelescopicLimits.hpp"

#include <random>

using namespace ctr;
using Catch::Matchers::WithinAbs;
using ctr::detail::TelescopicLimits;

namespace
{
constexpr double kClearance = 5.0e-3;
}

TEST_CASE("The home configuration is feasible; violations of each face kind are not", "[unit][limits]")
{
    const TelescopicLimits limits(testing::makeReferenceTubes(), kClearance);
    CHECK(limits.contains(testing::kHomeConfig.beta));

    CHECK_FALSE(limits.contains({-0.20, -0.10, -0.08}));  // tube 1 pushed out past its straight length (0.19)
    CHECK_FALSE(limits.contains({-0.12, -0.118, -0.08})); // bases of tubes 1 and 2 closer than the clearance
    CHECK_FALSE(limits.contains({-0.12, -0.05, -0.03}));  // tube 2 reaching beyond tube 1
}

TEST_CASE("The clearance is configurable", "[unit][limits]")
{
    // Home has 20 mm between adjacent bases.
    CHECK(TelescopicLimits(testing::makeReferenceTubes(), 19.0e-3).contains(testing::kHomeConfig.beta));
    CHECK_FALSE(TelescopicLimits(testing::makeReferenceTubes(), 21.0e-3).contains(testing::kHomeConfig.beta));
}

TEST_CASE("projectStep never leaves the feasible set", "[unit][limits]")
{
    const TelescopicLimits limits(testing::makeReferenceTubes(), kClearance);
    std::mt19937 rng(12345U); // deterministic
    std::uniform_real_distribution<double> stepDist(-0.03, 0.03);

    Vec3 beta = testing::kHomeConfig.beta;
    for (int i = 0; i < 2000; ++i)
    {
        const Vec3 step{stepDist(rng), stepDist(rng), stepDist(rng)};
        const Vec3 admissible = limits.projectStep(beta, step);
        REQUIRE(limits.contains(beta + admissible));
        CHECK(blaze::norm(admissible) <= blaze::norm(step) + 1e-15);
        beta += admissible; // random walk that keeps hitting faces
    }
}

TEST_CASE("projectStep slides along an active face instead of stopping", "[unit][limits]")
{
    const TelescopicLimits limits(testing::makeReferenceTubes(), kClearance);
    // On the clearance face between tubes 1 and 2: beta1 - beta2 = -clearance.
    const Vec3 beta{-0.105, -0.100, -0.080};
    REQUIRE(limits.contains(beta));

    // Advancing tube 1 alone pushes straight into the face: a per-joint clamp
    // would freeze it. The projection moves both tubes along the face instead.
    const Vec3 admissible = limits.projectStep(beta, {1.0e-3, 0.0, 0.0});
    CHECK_THAT(admissible[0UL], WithinAbs(0.5e-3, 1e-15));
    CHECK_THAT(admissible[1UL], WithinAbs(0.5e-3, 1e-15));
    CHECK_THAT(admissible[2UL], WithinAbs(0.0, 1e-15));
    CHECK(limits.contains(beta + admissible));
}

TEST_CASE("projectStep leaves interior steps untouched", "[unit][limits]")
{
    const TelescopicLimits limits(testing::makeReferenceTubes(), kClearance);
    const Vec3 step{1.0e-3, -0.5e-3, 0.2e-3};
    CHECK(limits.projectStep(testing::kHomeConfig.beta, step) == step);
}
