#pragma once

/**
 * @file ShootingModel.hpp
 * @brief The forward-kinematics shooting problem of one robot state (private).
 * @ingroup internal
 */

#include "ctr/Tube.hpp"
#include "ctr/Types.hpp"
#include "ctr/export.hpp"
#include "detail/Segmentation.hpp"

#include <vector>

namespace ctr::detail
{

/// @addtogroup internal
/// @{

/// Result of integrating the backbone once from a given shooting vector.
struct Shot
{
    ShootingVector residual; ///< Distal boundary-condition residue, non-dimensional [1/m].
    State distal;            ///< ODE state at the tip.
};

/// Recording buffers for a shot that keeps the whole trajectory.
struct Trajectory
{
    std::vector<State> states;      ///< State at each sample.
    std::vector<double> arcLengths; ///< Arc length of each sample [m].
};

/**
 * @brief The shooting problem F(x) = 0 for one robot state (tubes, configuration, load, step).
 *
 * Integrating the backbone ODE from the base with proximal values x (the
 * shooting vector) yields the distal boundary-condition residue F(x); the
 * forward kinematics is the root x* of F. Satisfies the ShootingProblem
 * concept of the root finders.
 *
 * A pure, immutable value: shoot(), residual() and jacobian() are const and
 * have no side effects, so a model can be evaluated from several places (for
 * example the perturbed models of the kinematic Jacobian) without saving and
 * restoring anything. It owns its Segmentation and keeps no reference to the
 * tubes it was built from.
 *
 * The residue is non-dimensional: every component is a curvature [1/m]
 * (moment rows divided by EI₁, the torsion row by GJ₁), so a single L∞
 * tolerance weighs all rows equally and the Jacobian is well scaled.
 */
class CTR_EXPORT ShootingModel
{
  public:
    /**
     * @brief Builds the shooting problem of one robot state.
     * @param tubes Tube set, innermost first.
     * @param q     Joint configuration.
     * @param load  Distal load (base frame).
     * @param ds    Fixed integration step [m]; @pre ds > 0.
     */
    ShootingModel(const TubeSet &tubes, const JointConfig &q, const DistalLoad &load, double ds);

    /**
     * @brief Integrates the backbone once (one "shot").
     * @param x      Shooting vector.
     * @param record If non-null, its buffers are replaced by the full trajectory.
     * @return The residue and the distal state.
     */
    [[nodiscard]] Shot shoot(const ShootingVector &x, Trajectory *record = nullptr) const;

    /**
     * @brief Residue F(x) of one shot.
     * @param x Shooting vector.
     * @return F(x), non-dimensional [1/m].
     */
    [[nodiscard]] ShootingVector residual(const ShootingVector &x) const { return shoot(x).residual; }

    /**
     * @brief Forward-difference Jacobian ∂F/∂x.
     *
     * Unloaded fast path: with no distal load the moment rows of F are exactly
     * x₀ and x₁ (see @ref model_unloaded), so their columns are unit vectors
     * and two of the five shots are skipped.
     *
     * @param x  Shooting vector.
     * @param fx F(x), already evaluated by the caller.
     * @return The 5×5 Jacobian.
     */
    [[nodiscard]] Mat<SHOOTING_DIM, SHOOTING_DIM> jacobian(const ShootingVector &x, const ShootingVector &fx) const;

    /**
     * @brief Tells whether the model has no distal load (enables the 3-unknown fast path).
     * @return True iff force and moment are exactly zero.
     */
    [[nodiscard]] bool unloaded() const noexcept { return m_unloaded; }

    /**
     * @brief The segmentation at this model's β.
     * @return The segment decomposition used by shoot().
     */
    [[nodiscard]] const Segmentation &segmentation() const noexcept { return m_segmentation; }

  private:
    Segmentation m_segmentation;
    JointConfig m_q;
    DistalLoad m_load;
    double m_ds;
    double m_EI1; // innermost bending stiffness: moment scale of the shooting vector
    double m_GJ1; // innermost torsional stiffness: torsion scale of the residue
    bool m_unloaded;
};

/// @}

} // namespace ctr::detail
