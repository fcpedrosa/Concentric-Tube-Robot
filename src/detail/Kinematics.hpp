#pragma once

/**
 * @file Kinematics.hpp
 * @brief Stateless forward kinematics and kinematic Jacobian (private).
 *
 * These free functions hold the numerical core behind ctr::CTR. They take the
 * whole robot state as arguments and modify nothing outside their return
 * values, which is what lets CTR::kinematicJacobian be const and the IK
 * evaluate trial configurations without saving and restoring the robot.
 * @ingroup internal
 */

#include "ctr/Tube.hpp"
#include "ctr/Types.hpp"
#include "ctr/export.hpp"
#include "detail/ShootingModel.hpp"

namespace ctr::detail
{

/// @addtogroup internal
/// @{

/// Inputs that define a robot's forward kinematics apart from its configuration.
struct RobotModel
{
    const TubeSet &tubes;           ///< Tube set, innermost first (non-owning).
    const DistalLoad &load;         ///< Distal load (non-owning).
    const SolverSettings &settings; ///< Solver settings (non-owning).
};

/// A solved (or attempted) forward-kinematics problem.
struct ForwardSolution
{
    FKResult result;  ///< Outcome of the root finder.
    ShootingVector x; ///< Final shooting vector (the root when converged).
    State distal;     ///< Distal ODE state of a shot at x.
    Vec3 distalEnds;  ///< Arc length at which each tube ends [m].

    /**
     * @brief Tip position.
     * @return Position part of the distal state [m].
     */
    [[nodiscard]] Vec3 tip() const { return blaze::subvector<StateIdx::POS_X, 3UL>(distal); }
};

/**
 * @brief Solves the forward kinematics at one configuration.
 *
 * Runs the selected root finder from @p seed, then takes one more shot at the
 * returned shooting vector, so that the distal state (and @p record, if
 * given) always matches the reported x, whichever perturbed shot the solver
 * evaluated last.
 *
 * @param robot  Tubes, load and settings.
 * @param q      Joint configuration.
 * @param seed   Initial shooting vector.
 * @param record If non-null, receives the full trajectory of the final shot.
 * @return Solver outcome, final shooting vector and distal state.
 */
[[nodiscard]] CTR_EXPORT ForwardSolution solveForward(const RobotModel &robot, const JointConfig &q,
                                                      const ShootingVector &seed, Trajectory *record = nullptr);

/**
 * @brief Total kinematic Jacobian d(tip)/dq on the equilibrium manifold, via the implicit function theorem.
 *
 * J = ∂r/∂q − (∂r/∂x)(∂F/∂x)⁻¹(∂F/∂q), with every partial derivative taken
 * by forward differences at the fixed shooting vector @p xStar: one shot per
 * shooting variable (two fewer when unloaded) and one per joint. The small
 * steps are only viable because integration is deterministic and fixed-step,
 * so the truncation error cancels between nominal and perturbed shots.
 *
 * @param robot Tubes, load and settings.
 * @param q     Joint configuration.
 * @param xStar Converged shooting vector at q.
 * @return The 3×6 Jacobian (columns β₁..β₃, α₁..α₃); may contain non-finite values if xStar is not a root.
 */
[[nodiscard]] CTR_EXPORT Mat<3UL, NUM_JOINTS> kinematicJacobian(const RobotModel &robot, const JointConfig &q,
                                                                const ShootingVector &xStar);

/// @}

} // namespace ctr::detail
