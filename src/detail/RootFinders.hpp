#pragma once

/**
 * @file RootFinders.hpp
 * @brief Root-finding algorithms for the shooting BVP (private).
 *
 * The algorithms are generic over any type modelling ShootingProblem, so the
 * unit tests can drive them on analytic systems. They are stateless free
 * functions selected by a switch (solveBVP()): no virtual hierarchy, no heap
 * allocation, no cloning.
 * @ingroup internal
 */

#include "ctr/Types.hpp"
#include "detail/LinearAlgebra.hpp"

#include <cmath>
#include <concepts>
#include <limits>
#include <utility>

namespace ctr::detail
{

/// @addtogroup internal
/// @{

/// Square Jacobian of a shooting problem.
using ShootingJacobian = Mat<SHOOTING_DIM, SHOOTING_DIM>;

/**
 * @brief A system of SHOOTING_DIM nonlinear equations F(x) = 0 that the root finders can solve.
 *
 * Requires a residual F(x) and a Jacobian ∂F/∂x evaluated at x, given the
 * already computed F(x) (so finite-difference implementations can reuse it).
 */
template <typename P>
concept ShootingProblem = requires(const P &problem, const ShootingVector &x) {
    { problem.residual(x) } -> std::convertible_to<ShootingVector>;
    { problem.jacobian(x, x) } -> std::convertible_to<ShootingJacobian>;
};

/// Iteration budget shared by all solvers. Warm-started solves need fewer than
/// 10 iterations; a solve that has not converged by 50 will not converge.
inline constexpr std::size_t kMaxSolverIterations = 50UL;

/**
 * @brief Assembles the FKResult of a finished solve.
 *
 * Success is judged on the residue alone. A solver's own stopping tests (a
 * vanishing gradient, step or trust region) end the iteration, but at a
 * non-root local minimum of ‖F‖² they must not be reported as convergence.
 *
 * @param stopped    Whether the solver stopped on its own criteria before exhausting the budget.
 * @param iterations Iterations used.
 * @param residue    Final residue.
 * @param tolerance  Convergence threshold on ‖F‖∞.
 * @return Converged if ‖F‖∞ ≤ tolerance; otherwise NumericalError for a non-finite residue,
 *         Stalled if the solver stopped early, else MaxIterations.
 */
[[nodiscard]] inline FKResult makeResult(bool stopped, std::size_t iterations, const ShootingVector &residue,
                                         double tolerance) noexcept
{
    const double norm = blaze::linfNorm(residue);
    SolverStatus status = SolverStatus::MaxIterations;
    if (norm <= tolerance)
        status = SolverStatus::Converged;
    else if (!blaze::isfinite(residue))
        status = SolverStatus::NumericalError;
    else if (stopped)
        status = SolverStatus::Stalled;
    return {.status = status, .iterations = iterations, .residual = norm};
}

/**
 * @brief Powell's dog-leg trust-region method (Madsen, Nielsen & Tingleff, 2004).
 * @param problem   The system to solve.
 * @param x         In: initial guess (sanitized first). Out: final iterate.
 * @param tolerance Convergence threshold on ‖F(x)‖∞.
 * @return Convergence status, iterations, final residue norm.
 */
template <ShootingProblem P> [[nodiscard]] FKResult powellDogLeg(const P &problem, ShootingVector &x, double tolerance)
{
    constexpr double eps1 = 1.0e-12;
    constexpr double eps2 = 1.0e-12;

    sanitizeShootingVector(x);

    double delta = 1.0;
    ShootingVector f = problem.residual(x);
    ShootingJacobian J = problem.jacobian(x, f);
    ShootingVector g = blaze::trans(J) * f;

    bool found = (blaze::linfNorm(f) <= tolerance) || (blaze::linfNorm(g) <= eps1);
    std::size_t k = 0UL;

    while (!found && (k < kMaxSolverIterations))
    {
        ++k;

        const double alpha = blaze::sqrNorm(g) / blaze::sqrNorm(J * g);
        const ShootingVector hSd = -alpha * g;
        const ShootingVector hGn = -(invertJacobian(J) * f);

        ShootingVector hDl;
        if (blaze::norm(hGn) <= delta)
            hDl = hGn;
        else if (blaze::norm(hSd) >= delta)
            hDl = delta * blaze::normalize(hSd);
        else
        {
            const double c = blaze::trans(hSd) * (hGn - hSd);
            const double gap = blaze::sqrNorm(hGn - hSd);
            const double room = delta * delta - blaze::sqrNorm(hSd);
            const double beta =
                (c <= 0.0) ? (-c + std::sqrt(c * c + gap * room)) / gap : room / (c + std::sqrt(c * c + gap * room));
            hDl = hSd + beta * (hGn - hSd);
        }

        if (blaze::norm(hDl) <= eps2 * (blaze::norm(x) + eps2))
        {
            found = true;
            break;
        }

        ShootingVector xNew = x + hDl;
        ShootingVector fNew = problem.residual(xNew);
        // Gain ratio: actual / predicted reduction, with the Gauss-Newton model
        // L(h) = ‖f + J h‖², i.e. predicted = ‖f‖² − ‖f + J h_dl‖².
        const double predicted = blaze::sqrNorm(f) - blaze::sqrNorm(f + J * hDl);
        const double rho =
            (blaze::sqrNorm(f) - blaze::sqrNorm(fNew)) / std::max(predicted, std::numeric_limits<double>::min());

        if (rho > 0.0)
        {
            x = std::move(xNew);
            f = std::move(fNew);
            J = problem.jacobian(x, f);
            g = blaze::trans(J) * f;
            if ((blaze::linfNorm(f) <= tolerance) || (blaze::linfNorm(g) <= eps1))
                found = true;
        }

        if (rho > 0.75)
            delta = std::max(delta, 3.0 * blaze::norm(hDl));
        else if (rho < 0.25)
            delta *= 0.5;

        if (delta < eps2 * (blaze::norm(x) + eps2))
            found = true;
    }

    return makeResult(found, k, f, tolerance);
}

/**
 * @brief Levenberg-Marquardt damped least squares with Nielsen's damping update.
 * @param problem   The system to solve.
 * @param x         In: initial guess (sanitized first). Out: final iterate.
 * @param tolerance Convergence threshold on ‖F(x)‖∞.
 * @return Convergence status, iterations, final residue norm.
 */
template <ShootingProblem P>
[[nodiscard]] FKResult levenbergMarquardt(const P &problem, ShootingVector &x, double tolerance)
{
    constexpr double tau = 1.0e-3;
    constexpr double e1 = 1.0e-12;
    const blaze::IdentityMatrix<double> I(SHOOTING_DIM);

    sanitizeShootingVector(x);

    ShootingVector f = problem.residual(x);
    ShootingJacobian J = problem.jacobian(x, f);
    ShootingJacobian A = blaze::trans(J) * J;
    ShootingVector g = blaze::trans(J) * f;
    bool found = (blaze::linfNorm(g) <= e1);
    double mu = tau * blaze::max(blaze::diagonal(A));
    double nu = 2.0;
    std::size_t k = 0UL;

    while (!found && (k < kMaxSolverIterations))
    {
        ++k;
        const ShootingVector h = solveLinear<SHOOTING_DIM>(A + (mu * I), -g);

        ShootingVector fNew = problem.residual(x + h);
        const double rho = (blaze::sqrNorm(f) - blaze::sqrNorm(fNew)) / (0.5 * blaze::trans(h) * ((mu * h) - g));

        if (rho > 0.0)
        {
            x += h;
            J = problem.jacobian(x, fNew);
            A = blaze::trans(J) * J;
            f = std::move(fNew);
            g = blaze::trans(J) * f;
            found = (blaze::linfNorm(g) <= e1);
            mu *= std::max(0.33333333, 1.0 - blaze::pow(2.0 * rho - 1.0, 3.0));
            nu = 2.0;
        }
        else
        {
            mu *= nu;
            nu *= 2.0;
        }

        if (blaze::linfNorm(f) <= tolerance)
            found = true;
    }

    return makeResult(found, k, f, tolerance);
}

/**
 * @brief Broyden's "good" quasi-Newton method with Sherman-Morrison inverse updates.
 *
 * The inverse Jacobian is refreshed exactly every 10 iterations to stop the
 * rank-1 updates from drifting; a non-finite residue triggers a bounded
 * recovery that shrinks the iterate towards zero.
 *
 * @param problem   The system to solve.
 * @param x         In: initial guess (sanitized first). Out: final iterate.
 * @param tolerance Convergence threshold on ‖F(x)‖∞.
 * @return Convergence status, iterations, final residue norm.
 */
template <ShootingProblem P> [[nodiscard]] FKResult broyden(const P &problem, ShootingVector &x, double tolerance)
{
    sanitizeShootingVector(x);

    ShootingVector X = x;
    ShootingVector F = problem.residual(X);
    ShootingJacobian Jinv = invertJacobian(problem.jacobian(X, F));
    bool found = (blaze::linfNorm(F) <= tolerance);
    std::size_t k = 0UL;

    while (!found && (k < kMaxSolverIterations))
    {
        ++k;

        const ShootingVector Xold = X;
        const ShootingVector Fold = F;
        X = Xold - Jinv * Fold;
        F = problem.residual(X);

        std::size_t recovery = 0UL;
        while (!blaze::isfinite(F))
        {
            if (++recovery > 20UL)
            {
                x = std::move(X);
                return {.status = SolverStatus::NumericalError, .iterations = k, .residual = blaze::linfNorm(Fold)};
            }
            X *= 0.75;
            sanitizeShootingVector(X);
            F = problem.residual(X);
            Jinv = invertJacobian(problem.jacobian(X, F));
        }

        if (k % 10UL == 0UL)
            Jinv = invertJacobian(problem.jacobian(X, F));
        else
        {
            // Jinv += (dx − Jinv·dF) dxᵀ Jinv / (dxᵀ Jinv dF)
            const ShootingVector dX = X - Xold;
            const ShootingVector dF = F - Fold;
            const double denom = blaze::trans(dX) * (Jinv * dF);
            if ((blaze::sqrNorm(dX) > 0.0) && (std::fabs(denom) > 1.0e-300))
                Jinv += ((dX - Jinv * dF) / denom) * (blaze::trans(dX) * Jinv);
        }

        found = (blaze::linfNorm(F) <= tolerance);
    }

    x = std::move(X);
    return makeResult(found, k, F, tolerance);
}

/**
 * @brief Modified Newton-Raphson with Armijo line search (Stoer & Bulirsch, 3rd ed., p. 309),
 *        followed by a fallback cascade on failure.
 *
 * If Newton does not converge, the cascade tries Broyden from the shrunken
 * stalled iterate, Broyden from zero, Powell's dog leg from zero and
 * Levenberg-Marquardt from zero. Broyden goes first because its quasi-Newton
 * path escapes the non-root local minima of ‖F‖² that trap the Newton-type
 * methods on rotation-heavy cold starts. The later stages restart from zero,
 * because continuing from the stalled iterate keeps a solver in the same basin.
 *
 * @param problem   The system to solve.
 * @param x         In: initial guess (sanitized first). Out: final iterate.
 * @param tolerance Convergence threshold on ‖F(x)‖∞.
 * @return Convergence status, total iterations (including fallbacks), final residue norm.
 */
template <ShootingProblem P>
[[nodiscard]] FKResult modifiedNewtonRaphson(const P &problem, ShootingVector &x, double tolerance)
{
    constexpr std::size_t jMax = 60UL;        // 0.5^60 ≈ 1e-18: the step is numerically nil
    constexpr std::size_t kMaxRestarts = 20UL; // bound on non-finite-residue recoveries

    sanitizeShootingVector(x);

    ShootingVector f = problem.residual(x);
    ShootingVector d;
    blaze::StaticVector<double, SHOOTING_DIM, blaze::rowVector> Dh;
    double h0 = 0.0, gamma = 0.0, dNorm = 0.0, DhNorm = 0.0;

    bool found = (blaze::linfNorm(f) <= tolerance);
    std::size_t k = 0UL;
    std::size_t restarts = 0UL;

    const auto setup = [&]
    {
        f = problem.residual(x);
        ShootingJacobian D = problem.jacobian(x, f);

        std::size_t guard = 0UL;
        while (!blaze::isfinite(D))
        {
            x *= 0.75;
            sanitizeShootingVector(x);
            f = problem.residual(x);
            D = problem.jacobian(x, f);
            if (++guard > 20UL)
                break;
        }

        const ShootingJacobian Dinv = invertJacobian(D);
        d = Dinv * f;
        gamma = 1.0 / (blaze::norm(Dinv) * blaze::norm(D));
        h0 = blaze::sqrNorm(f);
        Dh = 2.0 * blaze::trans(f) * D;
        dNorm = blaze::norm(d);
        DhNorm = blaze::norm(Dh);
    };

    while (!found && (k < kMaxSolverIterations))
    {
        ++k;
        setup();
        std::size_t j = 0UL;

        // Armijo backtracking: the largest step 0.5^j that decreases ‖f‖²
        // enough. The step taken below uses exactly this j, so f always
        // belongs to the point the iterate actually moves to.
        while (true)
        {
            f = problem.residual(x - blaze::pow(0.5, j) * d);

            while (!blaze::isfinite(f))
            {
                ++j;
                f = problem.residual(x - blaze::pow(0.5, j) * d);
                if (j > 10UL)
                {
                    if (++restarts > kMaxRestarts)
                        return makeResult(true, k, f, tolerance); // persistently non-finite
                    x *= 0.75;
                    sanitizeShootingVector(x);
                    setup();
                    j = 0UL;
                }
            }

            const double h = blaze::sqrNorm(f);
            const double improvement = blaze::pow(0.5, j) * 0.25 * gamma * dNorm * DhNorm;
            if ((h <= (h0 - improvement)) || (j >= jMax))
                break;
            ++j;
        }

        x -= blaze::pow(0.5, j) * d;

        if (blaze::linfNorm(f) <= tolerance)
            return makeResult(true, k, f, tolerance);
    }

    if (found)
        return makeResult(true, k, f, tolerance);

    // ── Fallback cascade ─────────────────────────────────────────────────────
    sanitizeShootingVector(x);
    x *= 0.75;
    FKResult fallback = broyden(problem, x, tolerance);
    if (!fallback)
    {
        x = 0.0;
        fallback = broyden(problem, x, tolerance);
    }
    if (!fallback)
    {
        x = 0.0;
        fallback = powellDogLeg(problem, x, tolerance);
    }
    if (!fallback)
    {
        x = 0.0;
        fallback = levenbergMarquardt(problem, x, tolerance);
    }
    fallback.iterations += k;
    return fallback;
}

/**
 * @brief Solves F(x) = 0 with the selected method.
 * @param method    Root-finding algorithm.
 * @param problem   The system to solve.
 * @param x         In: initial guess. Out: final iterate (the root when converged).
 * @param tolerance Convergence threshold on ‖F(x)‖∞.
 * @return Convergence status, iterations, final residue norm.
 */
template <ShootingProblem P>
[[nodiscard]] FKResult solveBVP(RootFindingMethod method, const P &problem, ShootingVector &x, double tolerance)
{
    switch (method)
    {
    case RootFindingMethod::LevenbergMarquardt:
        return levenbergMarquardt(problem, x, tolerance);
    case RootFindingMethod::PowellDogLeg:
        return powellDogLeg(problem, x, tolerance);
    case RootFindingMethod::Broyden:
        return broyden(problem, x, tolerance);
    case RootFindingMethod::ModifiedNewtonRaphson:
        break;
    }
    return modifiedNewtonRaphson(problem, x, tolerance);
}

/// @}

} // namespace ctr::detail
