#pragma once

/**
 * @file TelescopicLimits.hpp
 * @brief The feasible set of the linear actuation β (private).
 * @ingroup internal
 */

#include "ctr/Tube.hpp"
#include "ctr/Types.hpp"
#include "ctr/export.hpp"

#include <array>

namespace ctr::detail
{

/// @addtogroup internal
/// @{

/**
 * @brief The telescoping joint limits on β, as a polyhedron {β : aₖᵀβ ≤ cₖ}.
 *
 * Faces (see @ref conv_limits):
 *  - −βᵢ ≤ lsᵢ: a tube cannot be pushed out past its straight section;
 *  - βᵢ − βᵢ₊₁ ≤ −clearance: adjacent tube bases keep a minimum gap;
 *  - βⱼ − βᵢ ≤ Lᵢ − Lⱼ (i < j): an inner tube reaches at least as far as any outer tube.
 *
 * Every face couples two tubes, which is why the limits cannot be enforced
 * by clamping each βᵢ on its own: clamping against the neighbours' pre-step
 * values both admits infeasible pairs (when two tubes move in the same step)
 * and freezes motion along an active face (β₁ cannot advance until β₂ has,
 * and vice versa), which is a deadlock rather than a limit.
 */
class CTR_EXPORT TelescopicLimits
{
  public:
    /// Number of faces: NUM_TUBES straight-length bounds, NUM_TUBES−1 clearances, one ordering face per tube pair.
    static constexpr std::size_t kNumFaces = NUM_TUBES + (NUM_TUBES - 1UL) + NUM_TUBES * (NUM_TUBES - 1UL) / 2UL;

    /**
     * @brief Builds the polyhedron of a tube set.
     * @param tubes     Tube set, innermost first.
     * @param clearance Minimum gap between adjacent tube bases [m].
     */
    TelescopicLimits(const TubeSet &tubes, double clearance);

    /**
     * @brief Feasibility test.
     * @param beta  Linear actuation [m].
     * @param slack Tolerance on each face [m].
     * @return True iff aₖᵀβ ≤ cₖ + slack for every face.
     */
    [[nodiscard]] bool contains(const Vec3 &beta, double slack = 1.0e-9) const noexcept;

    /**
     * @brief Largest feasible move along a β direction.
     *
     * Removes the outward normal component of every face the step would push
     * through from a point already on it, so the step slides along the face
     * instead of being blocked by it, then shortens the step to stop at the
     * first face still ahead. The result keeps a feasible @p beta feasible.
     *
     * @param beta Current (feasible) β [m].
     * @param step Proposed Δβ [m].
     * @return The admissible Δβ [m].
     */
    [[nodiscard]] Vec3 projectStep(const Vec3 &beta, Vec3 step) const noexcept;

  private:
    struct Halfspace
    {
        Vec3 a;
        double c;
    };
    std::array<Halfspace, kNumFaces> m_faces{};
};

/// @}

} // namespace ctr::detail
