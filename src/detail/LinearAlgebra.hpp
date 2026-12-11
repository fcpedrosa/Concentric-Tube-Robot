#pragma once

/**
 * @file LinearAlgebra.hpp
 * @brief Small dense solvers and shooting-vector sanitization (private).
 * @ingroup internal
 */

#include "ctr/Types.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace ctr::detail
{

/// @addtogroup internal
/// @{

/// Largest magnitude allowed for any component of a shooting vector [1/m].
/// Every component is a curvature (see @ref conv_bvp), so one bound fits all.
inline constexpr double kMaxShootingMagnitude = 50.0;

/**
 * @brief Brings a shooting vector into a physically reasonable range.
 *
 * Non-finite components become 0; all components are clamped to
 * ±kMaxShootingMagnitude. The moment components are deliberately NOT zeroed:
 * under a distal load the proximal bending moment is nonzero, and zeroing it
 * would make loaded BVPs unsolvable and destroy warm starts.
 *
 * @param x Shooting vector, modified in place.
 */
inline void sanitizeShootingVector(ShootingVector &x) noexcept
{
    for (std::size_t i = 0UL; i < SHOOTING_DIM; ++i)
    {
        const double v = std::isfinite(x[i]) ? x[i] : 0.0;
        x[i] = std::clamp(v, -kMaxShootingMagnitude, kMaxShootingMagnitude);
    }
}

/**
 * @brief Solves the small dense system A·x = b by Gaussian elimination with partial pivoting.
 *
 * Hand-rolled on purpose. blaze::solve and blaze::invert dispatch on the
 * matrix size at run time, so their generic LAPACK branches stay referenced
 * in unoptimized builds even though fixed sizes never take them, which would
 * silently bring back a LAPACK link dependency. For 3×3 and 5×5 systems this
 * elimination is a handful of flops.
 *
 * @tparam N System size.
 * @param A Coefficient matrix (taken by value: eliminated in place).
 * @param b Right-hand side (taken by value).
 * @return The solution, or a NaN-filled vector if A is exactly singular.
 */
template <std::size_t N> [[nodiscard]] Vec<N> solveLinear(Mat<N, N> A, Vec<N> b) noexcept
{
    for (std::size_t k = 0UL; k < N; ++k)
    {
        std::size_t p = k;
        for (std::size_t i = k + 1UL; i < N; ++i)
            if (std::fabs(A(i, k)) > std::fabs(A(p, k)))
                p = i;
        if (p != k)
        {
            for (std::size_t j = k; j < N; ++j)
                std::swap(A(k, j), A(p, j));
            std::swap(b[k], b[p]);
        }

        const double piv = A(k, k);
        if (piv == 0.0)
            return Vec<N>(std::numeric_limits<double>::quiet_NaN());

        for (std::size_t i = k + 1UL; i < N; ++i)
        {
            const double m = A(i, k) / piv;
            if (m != 0.0)
            {
                for (std::size_t j = k + 1UL; j < N; ++j)
                    A(i, j) -= m * A(k, j);
                b[i] -= m * b[k];
            }
        }
    }

    Vec<N> x;
    for (std::size_t k = N; k-- > 0UL;)
    {
        double s = b[k];
        for (std::size_t j = k + 1UL; j < N; ++j)
            s -= A(k, j) * x[j];
        x[k] = s / A(k, k);
    }
    return x;
}

/**
 * @brief Inverts a small dense matrix column by column via solveLinear().
 * @tparam N Matrix size.
 * @param A Matrix to invert.
 * @return A⁻¹, NaN-filled columns if A is exactly singular.
 */
template <std::size_t N> [[nodiscard]] Mat<N, N> invertMatrix(const Mat<N, N> &A) noexcept
{
    Mat<N, N> inv;
    Vec<N> e(0.0);
    for (std::size_t j = 0UL; j < N; ++j)
    {
        e[j] = 1.0;
        blaze::column(inv, j) = solveLinear<N>(A, e);
        e[j] = 0.0;
    }
    return inv;
}

/**
 * @brief Robust inverse of a (possibly near-singular) square Jacobian.
 *
 * Tries the direct pivoted inverse first. If that is not finite, falls back
 * to the damped pseudo-inverse (JᵀJ + μI)⁻¹Jᵀ, with μ scaled to the
 * Jacobian's magnitude. If even that is not finite, returns the zero matrix,
 * which turns the caller's Newton step into a detectable stall instead of a
 * NaN cascade.
 *
 * @tparam N Matrix size.
 * @param J Jacobian.
 * @return A finite (generalized) inverse of J.
 */
template <std::size_t N> [[nodiscard]] Mat<N, N> invertJacobian(const Mat<N, N> &J)
{
    const Mat<N, N> Jinv = invertMatrix<N>(J);
    if (blaze::isfinite(Jinv))
        return Jinv;

    Mat<N, N> A = blaze::trans(J) * J;
    double mu = 1.0e-10 * blaze::max(blaze::abs(blaze::diagonal(A)));
    if (!(mu > 0.0) || !std::isfinite(mu))
        mu = 1.0e-10;
    for (std::size_t i = 0UL; i < N; ++i)
        A(i, i) += mu;

    const Mat<N, N> pinv = invertMatrix<N>(A) * blaze::trans(J);
    if (blaze::isfinite(pinv))
        return pinv;
    return Mat<N, N>(0.0);
}

/// @}

} // namespace ctr::detail
