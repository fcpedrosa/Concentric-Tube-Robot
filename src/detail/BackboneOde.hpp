#pragma once

/**
 * @file BackboneOde.hpp
 * @brief Right-hand side of the Cosserat backbone ODE (private).
 * @ingroup internal
 */

#include "ctr/Types.hpp"
#include "ctr/export.hpp"
#include "detail/Segmentation.hpp"

namespace ctr::detail
{

/// @addtogroup internal
/// @{

/**
 * @brief The backbone ODE dy/ds = f(y) of a three-tube robot over one segment.
 *
 * A callable compatible with Boost.Odeint steppers. All quantities that are
 * constant within a segment (stiffness sums, EI·u* products, EI/GJ ratios)
 * are precomputed by the constructor, so operator(), evaluated four times per
 * RK4 step, is pure scalar arithmetic: two sin/cos pairs and no matrix
 * algebra. The equations are listed in @ref model_cosserat.
 */
class CTR_EXPORT BackboneOde
{
  public:
    /**
     * @brief Prepares the right-hand side for one segment.
     * @param segment Per-tube material and pre-curvature of the segment;
     *                @pre the innermost tube is present (EI[0] > 0).
     * @param force   Distal point force [N], base frame.
     */
    BackboneOde(const SegmentProperties &segment, const Vec3 &force) noexcept;

    /**
     * @brief Evaluates the right-hand side.
     * @param y    State at arc length s (layout: StateIdx).
     * @param dyds Output: dy/ds.
     * @param s    Arc length (unused: the system is autonomous within a segment).
     */
    void operator()(const State &y, State &dyds, double s) const noexcept;

  private:
    Vec3 m_ux{};       // u*ₓᵢ [1/m]
    Vec3 m_uy{};       // u*ᵧᵢ [1/m]
    Vec3 m_GJ{};       // GJᵢ [N·m²]; 0 where absent
    Vec3 m_EIoverGJ{}; // EIᵢ/GJᵢ; 0 where absent
    Vec3 m_EIux{};     // EIᵢ·u*ₓᵢ [N·m]
    Vec3 m_EIuy{};     // EIᵢ·u*ᵧᵢ [N·m]
    double m_invSumEI; // 1/ΣEIᵢ [1/(N·m²)]
    Vec3 m_f;          // distal force [N]
    bool m_hasForce;   // short-circuits the force term when unloaded
};

/// @}

} // namespace ctr::detail
