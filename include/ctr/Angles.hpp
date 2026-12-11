#pragma once

/**
 * @file Angles.hpp
 * @brief Angle-unit conversion and wrapping helpers.
 * @ingroup api
 */

#include <cmath>
#include <numbers>

namespace ctr
{

/// @addtogroup api
/// @{

/**
 * @brief Converts an angle from degrees to radians.
 * @param degrees Angle [deg].
 * @return The same angle [rad].
 */
[[nodiscard]] constexpr double deg2rad(double degrees) noexcept
{
    return degrees * (std::numbers::pi / 180.0);
}

/**
 * @brief Converts an angle from radians to degrees.
 * @param radians Angle [rad].
 * @return The same angle [deg].
 */
[[nodiscard]] constexpr double rad2deg(double radians) noexcept
{
    return radians * (180.0 / std::numbers::pi);
}

/**
 * @brief Wraps an angle into [−π, π] by subtracting a multiple of 2π.
 *
 * The reduction is an exact 2π congruence (up to rounding), so any
 * 2π-periodic function of the angle, in particular the forward kinematics as
 * a function of the tube rotations α, is unchanged by it.
 *
 * @param angle Angle [rad]; must be finite.
 * @return The congruent angle in [−π, π] [rad].
 */
[[nodiscard]] inline double wrapToPi(double angle) noexcept
{
    return std::remainder(angle, 2.0 * std::numbers::pi);
}

/// @}

} // namespace ctr
