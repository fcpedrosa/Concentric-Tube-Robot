#pragma once

/**
 * @file CTR.hpp
 * @brief The robot class ctr::CTR: forward/inverse kinematics and shape access.
 *
 * This is the only header most users need. It pulls in ctr::Tube,
 * ctr::Backbone, the vocabulary types of Types.hpp and the angle helpers.
 * @ingroup api
 */

#include "ctr/Angles.hpp"
#include "ctr/Backbone.hpp"
#include "ctr/Tube.hpp"
#include "ctr/Types.hpp"
#include "ctr/export.hpp"
#include "ctr/version.hpp"

#include <expected>
#include <optional>

namespace ctr
{

/// @addtogroup api
/// @{

/**
 * @brief A three-tube Concentric Tube Robot.
 *
 * A CTR owns its tube assembly, its joint configuration, the distal load, the
 * solver settings, the warm-start state of the shooting method, and the
 * backbone of its most recent solve. It provides
 *  - **forward kinematics** (actuate()): solves the Cosserat-rod boundary
 *    value problem with a shooting method (Rucker, Jones & Webster,
 *    IEEE T-RO 2010) and records the resulting Backbone;
 *  - **inverse kinematics** (solveIK()): tip-position control by damped least
 *    squares on the exact kinematic Jacobian (kinematicJacobian());
 *  - **shape access** (tipPosition(), backbone()).
 *
 * @code{.cpp}
 * ctr::CTR robot(tubes, home);                  // nothing solved yet
 * if (const ctr::FKResult fk = robot.actuate(home); fk)
 *     std::cout << blaze::trans(*robot.tipPosition());
 * @endcode
 *
 * **Solution state.** The robot has a solution when its most recent
 * actuate() or solveIK() converged and none of its inputs (configuration,
 * load, tubes, settings) has changed since. tipPosition() and
 * kinematicJacobian() answer only then; backbone() always returns the shape
 * of the last solve, converged or not (check Backbone::result()).
 *
 * **Warm starts.** Each converged solve stores its shooting vector, and the
 * next actuate() starts from it. When the configuration moves a little
 * between calls (tracking, IK), this brings the solve down to 1–3 Newton
 * iterations. A failed solve leaves the warm start untouched.
 * resetWarmStart() forces cold starts, and actuate(q, seed) supplies an
 * explicit seed.
 *
 * **Copying and threads.** CTR is a regular value type (rule of zero): copies
 * are fully independent. The const member functions do not modify the
 * object, so concurrent const calls are safe. Calls that modify it (actuate,
 * solveIK, the setters) must not run concurrently with any other call on the
 * same object; give each thread its own copy.
 *
 * Conventions (SI units throughout; see @ref conventions): tubes are ordered
 * innermost first, and positions are in meters in the base frame at s = 0.
 *
 * @see @ref usage for a task-oriented guide, @ref model for the mathematics,
 *      @ref architecture for the internal design.
 */
class CTR_EXPORT CTR
{
  public:
    /// @name Construction
    ///@{

    /**
     * @brief Assembles a robot. Nothing is solved here: call actuate() before reading the tip.
     *
     * @param tubes    The three tubes, innermost first; each must fit inside the next
     *                 (outer diameter of tube i ≤ inner diameter of tube i + 1).
     * @param q        Initial joint configuration.
     * @param settings Numerical settings of the forward-kinematics solver.
     * @throws std::invalid_argument if the tubes do not nest or the settings are invalid
     *         (see SolverSettings).
     */
    CTR(TubeSet tubes, const JointConfig &q, const SolverSettings &settings = {});

    ///@}

    /// @name Kinematics
    ///@{

    /**
     * @brief Forward kinematics: moves to a joint configuration and solves the BVP, warm-started.
     *
     * Stores @p q as the current configuration and solves the shooting
     * problem, starting from the warm start (the last converged shooting
     * vector, or zero). The resulting shape is recorded in backbone() whether
     * or not the solve converged. Never throws on non-convergence: check the
     * returned FKResult.
     *
     * @code{.cpp}
     * for (const ctr::JointConfig &q : trajectory)   // tracking: each solve warm-starts
     *     if (!robot.actuate(q))                    // from the previous one
     *         break;
     * @endcode
     *
     * @param q Joint configuration.
     * @return Convergence status, iterations and final residue.
     * @post configuration() == q; hasSolution() equals the returned result's truth value.
     */
    [[nodiscard]] FKResult actuate(const JointConfig &q);

    /**
     * @brief Forward kinematics from an explicit seed (e.g. `ShootingVector{}` for a cold start).
     *
     * Same as actuate(const JointConfig&), except that the solve starts from
     * @p seed rather than from the stored warm start.
     *
     * @param q    Joint configuration.
     * @param seed Initial shooting vector (see @ref conv_bvp); zero is always a valid cold start.
     * @return Convergence status, iterations and final residue.
     */
    [[nodiscard]] FKResult actuate(const JointConfig &q, const ShootingVector &seed);

    /**
     * @brief Inverse kinematics: steers the tip to a Cartesian target position.
     *
     * The iteration starts from the current configuration, which it solves
     * first; seed it with setConfiguration() if you know a configuration close
     * to the answer. It is a damped-least-squares iteration on the exact total
     * kinematic Jacobian, with each trial configuration evaluated by a
     * warm-started BVP solve. A trial whose solve fails is rejected without
     * touching the accepted state.
     *
     * Step control has two tiers. Within an iteration, the step is halved (up
     * to IKOptions::maxBacktracks times) along a fixed direction, reusing the
     * Jacobian, so an overshoot costs only one BVP solve. Only when no step
     * length along that direction helps is the Levenberg-Marquardt damping
     * raised, which reconditions the next direction.
     *
     * The telescoping limits on β are treated as a polyhedron, not as
     * per-joint bounds (see @ref conv_limits). β steps are projected onto the
     * feasible set, so they slide along an active face instead of stopping at
     * it, and every configuration visited, including the returned one,
     * satisfies the limits.
     *
     * @code{.cpp}
     * const ctr::Vec3 target{0.0, 0.03, 0.18};         // [m]
     * if (const ctr::IKResult ik = robot.solveIK(target, 5e-4); ik)
     *     sendToMotors(ik.q);                          // tip within 0.5 mm
     * @endcode
     *
     * @param target            Desired tip position [m], base frame.
     * @param positionTolerance Success threshold on ‖tip − target‖ [m]; must be positive.
     * @param options           Tuning knobs (sensible defaults).
     * @return The outcome. IKResult::converged reports whether the target was reached,
     *         not merely whether the BVP converged.
     * @throws std::invalid_argument if positionTolerance is not positive.
     * @post The robot is actuated at IKResult::q (backbone() and tipPosition() describe it).
     */
    [[nodiscard]] IKResult solveIK(const Vec3 &target, double positionTolerance, const IKOptions &options = {});

    /**
     * @brief Total kinematic Jacobian d(tip)/dq (3×6) at the current solution.
     *
     * Computed by finite differences through the implicit function theorem:
     * J = ∂r/∂q − (∂r/∂x)(∂F/∂x)⁻¹(∂F/∂q), where F(x, q) is the shooting
     * residue and x the shooting vector. The second term accounts for the BVP
     * solution itself moving with q; dropping it, i.e. differentiating the tip
     * at a fixed shooting vector, gives a systematically wrong Jacobian. Costs
     * about eleven ODE integrations and does not change the robot.
     *
     * @code{.cpp}
     * if (robot.actuate(q))
     *     if (const auto J = robot.kinematicJacobian())
     *         const ctr::Vec3 dTip = *J * dq.toVector();     // first-order tip motion
     * @endcode
     *
     * @return The Jacobian (columns β₁..β₃ [m], α₁..α₃ [rad], as in JointConfig::toVector), or
     *         KinematicsError::NotSolved if hasSolution() is false, or KinematicsError::NumericalError.
     */
    [[nodiscard]] std::expected<Mat<3UL, NUM_JOINTS>, KinematicsError> kinematicJacobian() const;

    ///@}

    /// @name Results
    ///@{

    /**
     * @brief Tells whether the robot holds a converged solution for its current inputs.
     * @return True after a converged actuate()/solveIK(), until an input changes.
     */
    [[nodiscard]] bool hasSolution() const noexcept { return m_solved; }

    /**
     * @brief Tip position of the current solution.
     * @return Tip [m], base frame; std::nullopt if hasSolution() is false.
     */
    [[nodiscard]] std::optional<Vec3> tipPosition() const;

    /**
     * @brief Shape computed by the most recent actuate() or solveIK().
     * @return The last backbone, converged or not (see Backbone::result()); empty before
     *         the first solve. The reference is invalidated by the next actuate()/solveIK();
     *         copy the Backbone to keep it.
     */
    [[nodiscard]] const Backbone &backbone() const noexcept { return m_backbone; }

    ///@}

    /// @name Observers
    ///@{

    /**
     * @brief The tube assembly.
     * @return The three tubes, innermost first.
     */
    [[nodiscard]] const TubeSet &tubes() const noexcept { return m_tubes; }

    /**
     * @brief The current joint configuration.
     * @return Configuration last set by actuate(), solveIK() or setConfiguration().
     */
    [[nodiscard]] const JointConfig &configuration() const noexcept { return m_q; }

    /**
     * @brief The distal load.
     * @return Force and moment applied at the tip (base frame).
     */
    [[nodiscard]] const DistalLoad &distalLoad() const noexcept { return m_load; }

    /**
     * @brief The solver settings.
     * @return Tolerance, method and integration step in use.
     */
    [[nodiscard]] const SolverSettings &solverSettings() const noexcept { return m_settings; }

    /**
     * @brief The shooting vector the next actuate(const JointConfig&) will start from.
     * @return The last converged shooting vector, or zero after construction / resetWarmStart().
     */
    [[nodiscard]] const ShootingVector &warmStart() const noexcept { return m_warmStart; }

    ///@}

    /// @name Modifiers
    /// Each stores its input and invalidates the current solution; the next actuate() uses it.
    ///@{

    /**
     * @brief Sets the joint configuration without solving.
     *
     * Mostly useful for seeding solveIK() from a chosen configuration.
     *
     * @param q Joint configuration.
     * @post hasSolution() is false.
     */
    void setConfiguration(const JointConfig &q) noexcept;

    /**
     * @brief Sets the external load at the tip.
     * @param load Force [N] and moment [N·m], base frame. A zero load (the default) means unloaded.
     * @post hasSolution() is false.
     */
    void setDistalLoad(const DistalLoad &load) noexcept;

    /**
     * @brief Replaces the solver settings.
     * @param settings New settings.
     * @throws std::invalid_argument if the settings are invalid (see SolverSettings); the robot is
     *         then unchanged.
     * @post hasSolution() is false.
     */
    void setSolverSettings(const SolverSettings &settings);

    /**
     * @brief Replaces one tube.
     * @param index Tube index, innermost first.
     * @param tube  The replacement tube.
     * @throws std::out_of_range if index ≥ NUM_TUBES.
     * @throws std::invalid_argument if the new assembly does not nest. Either way the robot is unchanged.
     * @post hasSolution() is false; the warm start is reset.
     */
    void setTube(std::size_t index, const Tube &tube);

    /**
     * @brief Discards the warm start, so the next actuate() starts cold (from zero).
     */
    void resetWarmStart() noexcept { m_warmStart = 0.0; }

    ///@}

  private:
    FKResult solveAndRecord(const ShootingVector &seed);

    TubeSet m_tubes;
    JointConfig m_q;
    DistalLoad m_load{};
    SolverSettings m_settings;
    ShootingVector m_warmStart{};
    Backbone m_backbone{};
    bool m_solved{false};
};

/// @}

} // namespace ctr
