#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "detail/LinearAlgebra.hpp"

#include <cmath>
#include <limits>

using namespace ctr;
using Catch::Matchers::WithinAbs;

TEST_CASE("solveLinear solves systems that need pivoting", "[unit][linalg]")
{
    // A(0,0) = 0: elimination without pivoting would divide by zero.
    const Mat3 A{{0.0, 2.0, 1.0}, {1.0, -1.0, 0.0}, {3.0, 0.0, 4.0}};
    const Vec3 xTrue{1.0, -2.0, 0.5};
    const Vec3 x = detail::solveLinear<3UL>(A, A * xTrue);
    CHECK(blaze::linfNorm(x - xTrue) < 1e-14);
}

TEST_CASE("solveLinear flags an exactly singular matrix with NaN", "[unit][linalg]")
{
    const Mat3 A{{1.0, 2.0, 3.0}, {2.0, 4.0, 6.0}, {0.0, 1.0, 1.0}};
    const Vec3 x = detail::solveLinear<3UL>(A, Vec3{1.0, 1.0, 1.0});
    CHECK_FALSE(blaze::isfinite(x));
}

TEST_CASE("invertMatrix inverts a well-conditioned matrix", "[unit][linalg]")
{
    const Mat<5UL, 5UL> A{{4, 1, 0, 0, 0}, {1, 4, 1, 0, 0}, {0, 1, 4, 1, 0}, {0, 0, 1, 4, 1}, {0, 0, 0, 1, 4}};
    const Mat<5UL, 5UL> AinvA = detail::invertMatrix<5UL>(A) * A;
    CHECK(blaze::linfNorm(AinvA - blaze::IdentityMatrix<double>(5UL)) < 1e-14);
}

TEST_CASE("invertJacobian falls back to a finite pseudo-inverse when singular", "[unit][linalg]")
{
    Mat<5UL, 5UL> J(0.0);
    for (std::size_t i = 0; i < 4UL; ++i) // rank 4: last row and column zero
        J(i, i) = 2.0;
    const Mat<5UL, 5UL> Jinv = detail::invertJacobian<5UL>(J);
    REQUIRE(blaze::isfinite(Jinv));
    // Acts as an inverse on the range of J.
    CHECK_THAT(Jinv(0UL, 0UL), WithinAbs(0.5, 1e-8));
    CHECK_THAT(Jinv(4UL, 4UL), WithinAbs(0.0, 1e-12));

    const Mat<5UL, 5UL> nan(std::numeric_limits<double>::quiet_NaN());
    CHECK(detail::invertJacobian<5UL>(nan) == Mat<5UL, 5UL>(0.0)); // last resort: a detectable stall
}

TEST_CASE("sanitizeShootingVector clamps and removes non-finite values", "[unit][linalg]")
{
    ShootingVector x{std::numeric_limits<double>::quiet_NaN(), 1.0e6, -1.0e6,
                     std::numeric_limits<double>::infinity(), -0.25};
    detail::sanitizeShootingVector(x);
    CHECK(x == ShootingVector{0.0, detail::kMaxShootingMagnitude, -detail::kMaxShootingMagnitude, 0.0, -0.25});
}
