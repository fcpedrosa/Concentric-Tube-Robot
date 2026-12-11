// The root finders are generic over the ShootingProblem concept, so they can
// be checked on analytic systems with known roots, independently of the robot.

#include <catch2/catch_test_macros.hpp>

#include "detail/RootFinders.hpp"

#include <array>
#include <cmath>
#include <limits>

using namespace ctr;
using detail::ShootingJacobian;

namespace
{

/// Mildly nonlinear coupled system F(x) = x + 0.2·sin(roll(x)) + 0.1·x³ − c with a known root.
struct CoupledSystem
{
    ShootingVector root{0.3, -0.2, 0.5, 1.0, -0.7};
    ShootingVector c = raw(root);

    [[nodiscard]] static ShootingVector raw(const ShootingVector &x)
    {
        ShootingVector r;
        for (std::size_t i = 0; i < SHOOTING_DIM; ++i)
            r[i] = x[i] + 0.2 * std::sin(x[(i + 1UL) % SHOOTING_DIM]) + 0.1 * x[i] * x[i] * x[i];
        return r;
    }
    [[nodiscard]] ShootingVector residual(const ShootingVector &x) const { return raw(x) - c; }
    [[nodiscard]] ShootingJacobian jacobian(const ShootingVector &x, const ShootingVector & /*fx*/) const
    {
        ShootingJacobian J(0.0);
        for (std::size_t i = 0; i < SHOOTING_DIM; ++i)
        {
            const std::size_t n = (i + 1UL) % SHOOTING_DIM;
            J(i, i) = 1.0 + 0.3 * x[i] * x[i];
            J(i, n) += 0.2 * std::cos(x[n]);
        }
        return J;
    }
};

/// F(x)ᵢ = xᵢ² + 1: no real root; ‖F‖² has its minimum (1) at x = 0.
struct RootlessSystem
{
    [[nodiscard]] ShootingVector residual(const ShootingVector &x) const { return x * x + 1.0; }
    [[nodiscard]] ShootingJacobian jacobian(const ShootingVector &x, const ShootingVector & /*fx*/) const
    {
        ShootingJacobian J(0.0);
        for (std::size_t i = 0; i < SHOOTING_DIM; ++i)
            J(i, i) = 2.0 * x[i];
        return J;
    }
};

/// Always returns NaN.
struct BrokenSystem
{
    [[nodiscard]] ShootingVector residual(const ShootingVector & /*x*/) const
    {
        return ShootingVector(std::numeric_limits<double>::quiet_NaN());
    }
    [[nodiscard]] ShootingJacobian jacobian(const ShootingVector & /*x*/, const ShootingVector & /*fx*/) const
    {
        return ShootingJacobian(std::numeric_limits<double>::quiet_NaN());
    }
};

static_assert(detail::ShootingProblem<CoupledSystem>);
static_assert(detail::ShootingProblem<RootlessSystem>);
static_assert(!detail::ShootingProblem<int>);

constexpr std::array<RootFindingMethod, 4UL> kAllMethods = {
    RootFindingMethod::ModifiedNewtonRaphson, RootFindingMethod::LevenbergMarquardt, RootFindingMethod::PowellDogLeg,
    RootFindingMethod::Broyden};

} // namespace

TEST_CASE("Every root finder converges on a coupled nonlinear system", "[unit][solvers]")
{
    const CoupledSystem problem;
    constexpr double tol = 1.0e-10;

    for (const RootFindingMethod method : kAllMethods)
    {
        CAPTURE(static_cast<int>(method));
        ShootingVector x{};
        const FKResult r = detail::solveBVP(method, problem, x, tol);
        REQUIRE(r);
        CHECK(r.residual <= tol);
        CHECK(r.iterations > 0UL);
        CHECK(r.iterations <= detail::kMaxSolverIterations);
        CHECK(blaze::linfNorm(x - problem.root) < 1e-8);
    }
}

TEST_CASE("A root finder started at the root reports zero iterations", "[unit][solvers]")
{
    const CoupledSystem problem;
    for (const RootFindingMethod method : kAllMethods)
    {
        CAPTURE(static_cast<int>(method));
        ShootingVector x = problem.root;
        const FKResult r = detail::solveBVP(method, problem, x, 1.0e-10);
        REQUIRE(r);
        CHECK(r.iterations == 0UL);
    }
}

TEST_CASE("Without a root, no method claims convergence", "[unit][solvers]")
{
    const RootlessSystem problem;
    for (const RootFindingMethod method : kAllMethods)
    {
        CAPTURE(static_cast<int>(method));
        ShootingVector x{0.5, -0.4, 0.3, 0.2, -0.1};
        const FKResult r = detail::solveBVP(method, problem, x, 1.0e-8);
        CHECK_FALSE(r);
        CHECK(r.status != SolverStatus::Converged);
        CHECK(r.residual >= 1.0 - 1e-9); // ‖F‖∞ ≥ 1 everywhere
    }
}

TEST_CASE("A persistently non-finite residual ends in NumericalError", "[unit][solvers]")
{
    const BrokenSystem problem;
    for (const RootFindingMethod method : kAllMethods)
    {
        CAPTURE(static_cast<int>(method));
        ShootingVector x{};
        const FKResult r = detail::solveBVP(method, problem, x, 1.0e-8);
        CHECK(r.status == SolverStatus::NumericalError);
    }
}

TEST_CASE("makeResult judges success on the residue only", "[unit][solvers]")
{
    const ShootingVector small(1.0e-9);
    const ShootingVector large(1.0);
    CHECK(detail::makeResult(false, 3UL, small, 1.0e-6).status == SolverStatus::Converged);
    CHECK(detail::makeResult(true, 3UL, large, 1.0e-6).status == SolverStatus::Stalled);
    CHECK(detail::makeResult(false, 3UL, large, 1.0e-6).status == SolverStatus::MaxIterations);
    CHECK(detail::makeResult(true, 3UL, ShootingVector(std::numeric_limits<double>::infinity()), 1.0e-6).status ==
          SolverStatus::NumericalError);
}
