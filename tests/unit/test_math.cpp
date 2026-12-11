#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "ctr/Angles.hpp"
#include "detail/Rotation.hpp"

#include <cmath>
#include <numbers>

using namespace ctr;
using Catch::Matchers::WithinAbs;

static_assert(__cplusplus > 202002L, "the test suite must be compiled as C++23");

TEST_CASE("deg2rad / rad2deg", "[unit][math]")
{
    STATIC_CHECK(deg2rad(0.0) == 0.0);
    CHECK_THAT(deg2rad(180.0), WithinAbs(std::numbers::pi, 1e-15));
    CHECK_THAT(deg2rad(-90.0), WithinAbs(-std::numbers::pi / 2.0, 1e-15));
    CHECK_THAT(rad2deg(std::numbers::pi), WithinAbs(180.0, 1e-12));
    CHECK_THAT(rad2deg(deg2rad(37.5)), WithinAbs(37.5, 1e-12));
}

TEST_CASE("wrapToPi reduces by exact multiples of 2*pi", "[unit][math]")
{
    constexpr double pi = std::numbers::pi;
    CHECK_THAT(wrapToPi(3.5 * pi), WithinAbs(-0.5 * pi, 1e-12));
    CHECK_THAT(wrapToPi(-3.5 * pi), WithinAbs(0.5 * pi, 1e-12));
    CHECK_THAT(wrapToPi(0.3), WithinAbs(0.3, 1e-15));
    CHECK_THAT(wrapToPi(2.0 * pi), WithinAbs(0.0, 1e-12));
    CHECK_THAT(wrapToPi(100.0), WithinAbs(100.0 - 32.0 * pi, 1e-10));

    for (double a = -20.0; a <= 20.0; a += 0.37)
    {
        const double w = wrapToPi(a);
        CHECK(std::fabs(w) <= pi + 1e-12);
        CHECK_THAT(std::sin(w), WithinAbs(std::sin(a), 1e-12));
        CHECK_THAT(std::cos(w), WithinAbs(std::cos(a), 1e-12));
    }
}

TEST_CASE("Quaternion about z maps to the z rotation matrix", "[unit][math]")
{
    for (const double theta : {0.0, 0.7, -2.1, 3.0})
    {
        CAPTURE(theta);
        const Vec4 h = detail::quaternionAboutZ(theta);
        CHECK_THAT(blaze::norm(h), WithinAbs(1.0, 1e-15));
        CHECK(blaze::linfNorm(detail::rotationFromQuaternion(h) - detail::rotz(theta)) < 1e-14);
    }
}

TEST_CASE("rotationFromQuaternion is self-normalizing and accepts views", "[unit][math]")
{
    const Vec4 h = detail::quaternionAboutZ(1.1);
    const Vec<6UL> padded = {9.0, 9.0, 3.0 * h[0UL], 3.0 * h[1UL], 3.0 * h[2UL], 3.0 * h[3UL]};
    const Mat3 R = detail::rotationFromQuaternion(blaze::subvector<2UL, 4UL>(padded));

    CHECK(blaze::linfNorm(R - detail::rotz(1.1)) < 1e-14);
    CHECK(blaze::linfNorm(blaze::trans(R) * R - blaze::IdentityMatrix<double>(3UL)) < 1e-14);
}
