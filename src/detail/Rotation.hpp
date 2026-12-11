#pragma once

/**
 * @file Rotation.hpp
 * @brief Quaternion and rotation-matrix helpers (private).
 * @ingroup internal
 */

#include "ctr/Types.hpp"

#include <cmath>

namespace ctr::detail
{

/// @addtogroup internal
/// @{

/**
 * @brief Unit quaternion of a rotation about the z axis.
 * @param angle Rotation angle [rad].
 * @return [w, x, y, z] = [cos(angle/2), 0, 0, sin(angle/2)].
 */
[[nodiscard]] inline Vec4 quaternionAboutZ(double angle) noexcept
{
    const double half = 0.5 * angle;
    return {std::cos(half), 0.0, 0.0, std::sin(half)};
}

/**
 * @brief Rotation matrix of a (not necessarily unit) quaternion.
 *
 * The 2/‖h‖² scaling makes the result self-normalizing, so modest quaternion
 * drift from the integration is absorbed here. Accepts any dense vector
 * expression (e.g. a subvector view into a State), avoiding temporaries.
 *
 * @tparam VT Blaze dense vector type of size 4.
 * @param hv Quaternion [w, x, y, z]; must be nonzero.
 * @return The rotation in SO(3).
 */
template <typename VT> [[nodiscard]] Mat3 rotationFromQuaternion(const blaze::DenseVector<VT, blaze::columnVector> &hv)
{
    const auto &h = *hv;
    const double scale = 2.0 / blaze::sqrNorm(h);

    Mat3 R;
    R(0UL, 0UL) = 1.0 + scale * (-h[2UL] * h[2UL] - h[3UL] * h[3UL]);
    R(0UL, 1UL) = scale * (h[1UL] * h[2UL] - h[3UL] * h[0UL]);
    R(0UL, 2UL) = scale * (h[1UL] * h[3UL] + h[2UL] * h[0UL]);

    R(1UL, 0UL) = scale * (h[1UL] * h[2UL] + h[3UL] * h[0UL]);
    R(1UL, 1UL) = 1.0 + scale * (-h[1UL] * h[1UL] - h[3UL] * h[3UL]);
    R(1UL, 2UL) = scale * (h[2UL] * h[3UL] - h[1UL] * h[0UL]);

    R(2UL, 0UL) = scale * (h[1UL] * h[3UL] - h[2UL] * h[0UL]);
    R(2UL, 1UL) = scale * (h[2UL] * h[3UL] + h[1UL] * h[0UL]);
    R(2UL, 2UL) = 1.0 + scale * (-h[1UL] * h[1UL] - h[2UL] * h[2UL]);
    return R;
}

/**
 * @brief Rotation matrix about the z axis.
 * @param angle Rotation angle [rad].
 * @return Rz(angle).
 */
[[nodiscard]] inline Mat3 rotz(double angle) noexcept
{
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    return Mat3{{c, -s, 0.0}, {s, c, 0.0}, {0.0, 0.0, 1.0}};
}

/// @}

} // namespace ctr::detail
