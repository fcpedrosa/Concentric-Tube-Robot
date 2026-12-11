#pragma once

/**
 * @file InverseKinematics.hpp
 * @brief Damped-least-squares inverse kinematics (private).
 * @ingroup internal
 */

#include "ctr/Types.hpp"
#include "ctr/export.hpp"
#include "detail/Kinematics.hpp"

namespace ctr::detail
{

/// @addtogroup internal
/// @{

/// Where the IK iteration stopped.
struct IKOutcome
{
    JointConfig q;          ///< Last accepted configuration (always within the telescoping limits
                            ///< if the start configuration was).
    ShootingVector x;       ///< Shooting vector solved at q (the solver's last iterate if the start failed).
    std::size_t iterations; ///< Iterations (Jacobian evaluations) used.
};

/**
 * @brief Steers the tip towards @p target by damped least squares on the total kinematic Jacobian.
 *
 * The algorithm (documented on CTR::solveIK) is:
 *  1. solve FK at @p q0, warm-started from @p seed, with one cold retry;
 *  2. per iteration: compute the IFT Jacobian at the accepted point and take
 *     a Levenberg-Marquardt step in cap-normalized joint space (each joint
 *     scaled by its own per-iteration cap, so β [m] and α [rad] are
 *     commensurable), capped uniformly in L∞;
 *  3. project the β part onto the telescoping polyhedron (TelescopicLimits)
 *     and wrap α to [−π, π];
 *  4. evaluate the trial by a warm-started FK solve and backtrack (halve)
 *     along the same direction on overshoot. Only when no length helps is
 *     the damping raised;
 *  5. stop on reaching the tolerance, exhausting the budget, three
 *     consecutive negligible improvements (< 1e-3·tolerance), or exploding damping.
 *
 * Modifies nothing outside its return value. The caller re-solves at the
 * returned (q, x) to record the final shape.
 *
 * @param robot     Tubes, load and settings.
 * @param q0        Start configuration.
 * @param seed      Warm-start shooting vector for q0.
 * @param target    Desired tip position [m], base frame.
 * @param tolerance Success threshold on ‖tip − target‖ [m].
 * @param options   Tuning knobs.
 * @return The last accepted configuration and its shooting vector.
 */
[[nodiscard]] CTR_EXPORT IKOutcome solveInverse(const RobotModel &robot, const JointConfig &q0,
                                                const ShootingVector &seed, const Vec3 &target, double tolerance,
                                                const IKOptions &options);

/// @}

} // namespace ctr::detail
