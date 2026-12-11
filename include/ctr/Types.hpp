#pragma once

/**
 * @file Types.hpp
 * @brief Vocabulary types of the library: vector aliases, joint configuration,
 *        distal load, solver settings, and the result/option types of ctr::CTR.
 * @ingroup api
 */

#include <blaze/Math.h>

#include <cstddef>
#include <cstdint>

/**
 * @brief Everything in the CTR kinematics library.
 *
 * Start with ctr::CTR (the robot) and ctr::Tube (its components). All vectors
 * and matrices are Blaze fixed-size types; see @ref conventions for units,
 * frames and vector layouts.
 */
namespace ctr
{

/// @addtogroup api
/// @{

// ─── Compile-time robot constants ─────────────────────────────────────────────

inline constexpr std::size_t NUM_TUBES = 3UL;    ///< Number of concentric tubes.
inline constexpr std::size_t NUM_JOINTS = 6UL;   ///< Joint-space dimension: one translation + one rotation per tube.
inline constexpr std::size_t SHOOTING_DIM = 5UL; ///< Number of unknowns of the forward-kinematics BVP.
inline constexpr std::size_t STATE_DIM = 15UL;   ///< Dimension of the backbone ODE state.

// ─── Linear-algebra aliases ───────────────────────────────────────────────────

/// Fixed-size column vector of doubles.
template <std::size_t N> using Vec = blaze::StaticVector<double, N, blaze::columnVector>;
using Vec2 = Vec<2UL>; ///< 2-vector, e.g. a transverse pre-curvature [1/m].
using Vec3 = Vec<3UL>; ///< 3-vector, e.g. a position [m], force [N] or one value per tube.
using Vec4 = Vec<4UL>; ///< 4-vector, used for quaternions [w, x, y, z].
using Vec6 = Vec<6UL>; ///< 6-vector, e.g. a joint configuration in flat form (see JointConfig::toVector).

/// Fixed-size M×N matrix of doubles in the library-wide (column-major) storage
/// order, e.g. the 3×6 `Mat<3, 6>` returned by CTR::kinematicJacobian. Using
/// one storage order everywhere avoids converting copies at API boundaries.
template <std::size_t M, std::size_t N> using Mat = blaze::StaticMatrix<double, M, N, blaze::columnMajor>;
using Mat3 = Mat<3UL, 3UL>; ///< 3×3 matrix, e.g. a rotation in SO(3).

/// State of the backbone ODE at one arc-length sample. Address its components
/// with the StateIdx constants; see @ref conv_state for units and frames.
using State = Vec<STATE_DIM>;

/// Shooting vector of the forward-kinematics BVP: the five unknown proximal
/// values, non-dimensionalized to curvature units [1/m] (see @ref conv_bvp).
/// The zero vector is always a valid cold-start guess.
using ShootingVector = Vec<SHOOTING_DIM>;

/// Indices into ctr::State (see @ref conv_state for units and frames).
namespace StateIdx
{
inline constexpr std::size_t MB_X = 0UL;    ///< Transverse bending moment x [N·m], tube-1 body frame.
inline constexpr std::size_t MB_Y = 1UL;    ///< Transverse bending moment y [N·m], tube-1 body frame.
inline constexpr std::size_t UZ_1 = 2UL;    ///< Torsional curvature of tube 1 [1/m].
inline constexpr std::size_t UZ_2 = 3UL;    ///< Torsional curvature of tube 2 [1/m].
inline constexpr std::size_t UZ_3 = 4UL;    ///< Torsional curvature of tube 3 [1/m].
inline constexpr std::size_t THETA_1 = 5UL; ///< Twist angle of tube 1 [rad] (≡ 0: the reference).
inline constexpr std::size_t THETA_2 = 6UL; ///< Twist angle of tube 2 relative to tube 1 [rad].
inline constexpr std::size_t THETA_3 = 7UL; ///< Twist angle of tube 3 relative to tube 1 [rad].
inline constexpr std::size_t POS_X = 8UL;   ///< Backbone position x [m], base frame.
inline constexpr std::size_t POS_Y = 9UL;   ///< Backbone position y [m], base frame.
inline constexpr std::size_t POS_Z = 10UL;  ///< Backbone position z [m], base frame.
inline constexpr std::size_t QUAT_W = 11UL; ///< Orientation quaternion of the tube-1 body frame, scalar part.
inline constexpr std::size_t QUAT_X = 12UL; ///< Orientation quaternion, x component.
inline constexpr std::size_t QUAT_Y = 13UL; ///< Orientation quaternion, y component.
inline constexpr std::size_t QUAT_Z = 14UL; ///< Orientation quaternion, z component.
} // namespace StateIdx

// ─── Joint space and loads ────────────────────────────────────────────────────

/**
 * @brief Joint configuration of the robot: one translation and one rotation per tube.
 *
 * Tubes are ordered innermost first. β is the linear actuation: the arc length
 * by which a tube's proximal end is retracted behind the robot base, so it is
 * normally non-positive and tube i protrudes Lᵢ + βᵢ past the base. α is the
 * axial rotation of each tube's proximal end (see @ref conv_joints).
 *
 * Algorithms that need joint space as one 6-vector (e.g. the 3×6 kinematic
 * Jacobian, whose columns are ordered β₁..β₃, α₁..α₃) use toVector() and
 * fromVector().
 *
 * @code{.cpp}
 * const ctr::JointConfig home{.beta = {-0.12, -0.10, -0.08}, .alpha = {0.0, 0.0, 0.0}};
 * @endcode
 */
struct JointConfig
{
    Vec3 beta{};  ///< Linear actuation βᵢ [m], innermost tube first.
    Vec3 alpha{}; ///< Axial rotation αᵢ [rad], innermost tube first.

    /**
     * @brief Flattens the configuration into q = [β₁, β₂, β₃, α₁, α₂, α₃].
     * @return The 6-vector form, in the column order of CTR::kinematicJacobian.
     */
    [[nodiscard]] Vec6 toVector() const noexcept
    {
        Vec6 q;
        for (std::size_t i = 0UL; i < NUM_TUBES; ++i)
        {
            q[i] = beta[i];
            q[NUM_TUBES + i] = alpha[i];
        }
        return q;
    }

    /**
     * @brief Builds a configuration from q = [β₁, β₂, β₃, α₁, α₂, α₃].
     * @param q Joint values in flat form (β in meters, α in radians).
     * @return The corresponding JointConfig.
     */
    [[nodiscard]] static JointConfig fromVector(const Vec6 &q) noexcept
    {
        JointConfig config;
        for (std::size_t i = 0UL; i < NUM_TUBES; ++i)
        {
            config.beta[i] = q[i];
            config.alpha[i] = q[NUM_TUBES + i];
        }
        return config;
    }

    /**
     * @brief Exact component-wise equality.
     * @param lhs First configuration.
     * @param rhs Second configuration.
     * @return True iff every β and α component compares equal.
     */
    [[nodiscard]] friend bool operator==(const JointConfig &lhs, const JointConfig &rhs) noexcept
    {
        return (lhs.beta == rhs.beta) && (lhs.alpha == rhs.alpha);
    }
};

/**
 * @brief External point load applied at the robot's distal end (the tip of the innermost tube).
 *
 * Both components are expressed in the base frame. The default (all zeros)
 * means an unloaded robot, for which the forward kinematics take a cheaper
 * path (see @ref model_unloaded).
 */
struct DistalLoad
{
    Vec3 force{};  ///< Point force [N], base frame.
    Vec3 moment{}; ///< Point moment [N·m], base frame.

    /**
     * @brief Tells whether the load vanishes exactly.
     * @return True iff both force and moment are exactly zero.
     */
    [[nodiscard]] bool isZero() const noexcept
    {
        return (blaze::sqrNorm(force) == 0.0) && (blaze::sqrNorm(moment) == 0.0);
    }
};

// ─── Solver configuration ─────────────────────────────────────────────────────

/**
 * @brief Root-finding algorithm used by the shooting method to solve the
 *        forward-kinematics boundary value problem.
 *
 * The default is the right choice for almost every application: it is the
 * fastest on warm starts and automatically falls back to the more robust
 * methods on hard cold starts. The others are mainly there for
 * cross-validation and experimentation.
 */
enum class RootFindingMethod : std::uint8_t
{
    ModifiedNewtonRaphson, ///< Newton iteration with Armijo line search (Stoer & Bulirsch); falls back to
                           ///< Broyden, dog-leg, then Levenberg-Marquardt on hard cold starts. Default.
    LevenbergMarquardt,    ///< Damped least squares with adaptive damping.
    PowellDogLeg,          ///< Trust-region dog-leg method.
    Broyden                ///< Rank-1 quasi-Newton method (inverse-Jacobian update).
};

/**
 * @brief Numerical settings of the forward-kinematics solver.
 *
 * Validated by the CTR constructor and CTR::setSolverSettings, which throw
 * std::invalid_argument for values outside the documented ranges.
 */
struct SolverSettings
{
    /// Convergence tolerance on the L∞ norm of the non-dimensional BVP residue [1/m]. Must be positive.
    double bvpTolerance = 1.0e-6;

    /// Root-finding algorithm of the shooting method.
    RootFindingMethod method = RootFindingMethod::ModifiedNewtonRaphson;

    /// Fixed arc-length step of the RK4 integrator [m], within [1e-5, 1e-2].
    ///
    /// Integration is deliberately fixed-step and deterministic (the
    /// finite-difference Jacobians rely on it), so this knob trades accuracy
    /// for speed uniformly. At 1 mm the tip of a tabletop-scale robot is
    /// already accurate to ~3e-11 m.
    double integrationStep = 1.0e-3;
};

// ─── Results ──────────────────────────────────────────────────────────────────

/// How a BVP solve terminated (see FKResult::status, IKResult::lastBVPStatus).
enum class SolverStatus : std::uint8_t
{
    Converged,     ///< The residue norm fell below the tolerance.
    MaxIterations, ///< The iteration budget ran out before convergence.
    Stalled,       ///< The iteration stopped making progress (e.g. at a non-root local minimum of ‖F‖²).
    NumericalError ///< A NaN/Inf or a singular update was encountered.
};

/**
 * @brief Outcome of a forward-kinematics (BVP) solve.
 *
 * Contextually convertible to bool: true iff the BVP converged.
 *
 * @code{.cpp}
 * if (const ctr::FKResult fk = robot.actuate(q); !fk)
 *     std::cerr << "FK failed after " << fk.iterations << " iterations\n";
 * @endcode
 */
struct FKResult
{
    SolverStatus status{SolverStatus::NumericalError}; ///< How the solver terminated.
    std::size_t iterations{0UL};                       ///< Solver iterations used (including fallbacks).
    double residual{0.0};                              ///< Final non-dimensional residue norm (L∞) [1/m].

    /**
     * @brief Convergence test.
     * @return True iff status is SolverStatus::Converged.
     */
    [[nodiscard]] explicit operator bool() const noexcept { return status == SolverStatus::Converged; }
};

/**
 * @brief Tuning knobs of the inverse-kinematics solver (CTR::solveIK).
 *
 * The defaults suit tabletop-scale robots (backbones of tens of centimeters).
 * They bound the per-iteration step so the damped least-squares iteration
 * stays where its linear model and the warm-started BVP solve are reliable.
 *
 * Because of the step caps, the iteration count grows with the joint-space
 * distance to the solution, not just with the local convergence rate: a
 * target that needs Δβ of translation costs at least max|Δβ| / maxBetaStep
 * iterations. maxIterations therefore has to cover the whole excursion; the
 * default allows a full-stroke β retraction or extension. Lower it for
 * latency-bound tracking loops, where a warm-started solve over a
 * millimetre-scale target step converges in well under ten iterations.
 *
 * @code{.cpp}
 * ctr::IKOptions opts;
 * opts.maxIterations = 20; // real-time tracking: bounded latency
 * const ctr::IKResult ik = robot.solveIK(target, 5e-4, opts);
 * @endcode
 */
struct IKOptions
{
    std::size_t maxIterations = 200UL; ///< Iteration budget (Jacobian evaluations).
    std::size_t maxBacktracks = 8UL;   ///< Step halvings tried per iteration before raising the damping.
    double maxBetaStep = 2.0e-3;       ///< Per-iteration cap on each |Δβᵢ| [m].
    double maxAlphaStep = 0.35;        ///< Per-iteration cap on each |Δαᵢ| [rad].
    double dampingSeed = 1.0e-3;       ///< Levenberg-Marquardt damping floor/seed, relative to max(diag(JJᵀ)).
    double tubeClearance = 5.0e-3;     ///< Minimum gap between adjacent tube bases [m] (see @ref conv_limits).
};

/**
 * @brief Outcome of an inverse-kinematics solve.
 *
 * Contextually convertible to bool: true iff the tip reached the target
 * within the requested position tolerance, which is stronger than "the last
 * internal BVP solve converged".
 */
struct IKResult
{
    bool converged{false};                                    ///< ‖tip − target‖ ≤ tolerance at exit.
    double positionError{0.0};                                ///< Final ‖tip − target‖ [m].
    std::size_t iterations{0UL};                              ///< IK iterations used.
    SolverStatus lastBVPStatus{SolverStatus::NumericalError}; ///< Status of the last internal BVP solve.
    JointConfig q{};                                          ///< Joint configuration at exit.

    /**
     * @brief Target-attainment test.
     * @return True iff converged.
     */
    [[nodiscard]] explicit operator bool() const noexcept { return converged; }
};

/// Why a query that needs a solved robot could not be answered (see CTR::kinematicJacobian).
enum class KinematicsError : std::uint8_t
{
    NotSolved,     ///< No converged forward-kinematics solution for the current state; call CTR::actuate first.
    NumericalError ///< The computation produced non-finite values.
};

/// @}

} // namespace ctr
