#pragma once

/**
 * @file Backbone.hpp
 * @brief Snapshot of a computed robot shape (ctr::Backbone).
 * @ingroup api
 */

#include "ctr/Types.hpp"
#include "ctr/export.hpp"

#include <span>
#include <vector>

namespace ctr
{

/// @addtogroup api
/// @{

/// A polyline of 3D points [m], base frame.
using Points = std::vector<Vec3>;

/**
 * @brief The backbone of a robot as computed by one forward-kinematics solve.
 *
 * A self-contained value type: it owns the integrated ODE states, their arc
 * lengths, the tube distal ends and the solver outcome, and it stays valid
 * however the robot that produced it changes afterwards. Copy it to keep a
 * shape across later CTR::actuate calls.
 *
 * Samples run from the robot base (s = 0) to the tip, one per fixed
 * integration step plus one at each segment boundary, so consecutive samples
 * may share an arc length at a boundary.
 *
 * A default-constructed Backbone is empty: it has no samples, and the
 * accessors that need one (tip(), tipOrientation()) throw.
 */
class CTR_EXPORT Backbone
{
  public:
    /** @brief Constructs an empty backbone (no samples). */
    Backbone() = default;

    /**
     * @brief Assembles a backbone from integration output.
     *
     * Normally only called by CTR; public so that shapes can be built in tests and tools.
     *
     * @param states     ODE state at each sample (see StateIdx).
     * @param arcLengths Arc length of each sample [m], non-decreasing.
     * @param distalEnds Arc length at which each tube ends [m], innermost first.
     * @param shooting   Shooting vector at which the states were integrated.
     * @param result     Outcome of the solve that produced the shooting vector.
     * @throws std::invalid_argument if states and arcLengths differ in size.
     */
    Backbone(std::vector<State> states, std::vector<double> arcLengths, const Vec3 &distalEnds,
             const ShootingVector &shooting, const FKResult &result);

    /**
     * @brief Tells whether the backbone has no samples.
     * @return True for a default-constructed backbone.
     */
    [[nodiscard]] bool empty() const noexcept { return m_states.empty(); }

    /**
     * @brief Returns the number of samples.
     * @return Size of states() and arcLengths().
     */
    [[nodiscard]] std::size_t size() const noexcept { return m_states.size(); }

    /**
     * @brief Full ODE state at each sample.
     * @return One State per sample, aligned with arcLengths(). The view is valid
     *         for as long as this Backbone object is alive and unmodified.
     */
    [[nodiscard]] std::span<const State> states() const noexcept { return m_states; }

    /**
     * @brief Arc length of each sample.
     * @return Arc lengths [m], non-decreasing from 0 at the base to the tip.
     *         Same lifetime as states().
     */
    [[nodiscard]] std::span<const double> arcLengths() const noexcept { return m_arcLengths; }

    /**
     * @brief Tip position (distal end of the innermost tube).
     * @return Position [m], base frame.
     * @throws std::logic_error if the backbone is empty.
     */
    [[nodiscard]] Vec3 tip() const;

    /**
     * @brief Tip orientation as a unit quaternion.
     * @return Orientation [w, x, y, z] of the innermost tube's body frame at the tip, normalized.
     * @throws std::logic_error if the backbone is empty.
     */
    [[nodiscard]] Vec4 tipOrientation() const;

    /**
     * @brief The whole backbone centerline.
     * @return One point per sample [m], base frame, from the base to the tip.
     */
    [[nodiscard]] Points positions() const;

    /**
     * @brief The centerline of one tube.
     *
     * Tube 0 (the innermost) spans the whole backbone; tube i ends at its distal
     * end distalEnds()[i]. Every polyline starts at the base.
     *
     * @param tube Tube index, innermost first.
     * @return Points [m], base frame; empty if the backbone is empty.
     * @throws std::out_of_range if tube ≥ NUM_TUBES.
     */
    [[nodiscard]] Points tubeShape(std::size_t tube) const;

    /**
     * @brief Arc length at which each tube ends.
     * @return max(0, Lᵢ + βᵢ) [m], innermost first.
     */
    [[nodiscard]] const Vec3 &distalEnds() const noexcept { return m_distalEnds; }

    /**
     * @brief Shooting vector at which the backbone was integrated.
     * @return Proximal boundary values in non-dimensional form (see @ref conv_bvp).
     */
    [[nodiscard]] const ShootingVector &shootingVector() const noexcept { return m_shooting; }

    /**
     * @brief Outcome of the solve that produced this backbone.
     * @return The FKResult; the shape is a valid equilibrium only if it converged.
     */
    [[nodiscard]] const FKResult &result() const noexcept { return m_result; }

  private:
    std::vector<State> m_states;
    std::vector<double> m_arcLengths;
    Vec3 m_distalEnds{};
    ShootingVector m_shooting{};
    FKResult m_result{};
};

/// @}

} // namespace ctr
