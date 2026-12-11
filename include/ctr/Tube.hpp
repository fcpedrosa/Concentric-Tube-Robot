#pragma once

/**
 * @file Tube.hpp
 * @brief A single pre-curved tube (ctr::Tube) and its parameters (ctr::TubeParams).
 * @ingroup api
 */

#include "ctr/Types.hpp"
#include "ctr/export.hpp"

#include <array>

namespace ctr
{

/// @addtogroup api
/// @{

/**
 * @brief Physical parameters of a Tube (SI units throughout).
 *
 * A tube is a straight transmission section of length straightLength (at the
 * actuator side) followed by a curved section of length curvedLength with
 * constant pre-curvature, so its total length is straightLength + curvedLength.
 * Designed for designated initializers; see @ref usage_tubes.
 */
struct TubeParams
{
    double outerDiameter{};  ///< Outer diameter [m].
    double innerDiameter{};  ///< Inner diameter [m].
    double youngsModulus{};  ///< Young's modulus E [Pa].
    double shearModulus{};   ///< Shear modulus G [Pa]; see shearModulusFromPoisson().
    double straightLength{}; ///< Length of the straight transmission section [m].
    double curvedLength{};   ///< Length of the pre-curved distal section [m].
    Vec2 precurvature{};     ///< Pre-curvature (u*ₓ, u*ᵧ) of the curved section [1/m], tube body frame:
                             ///< {1/R, 0} for a planar arc of radius R bending in the body y-z plane.
};

/**
 * @brief Shear modulus of an isotropic material.
 * @param youngsModulus Young's modulus E [Pa].
 * @param poissonRatio  Poisson's ratio ν (dimensionless).
 * @return G = E / (2(1 + ν)) [Pa].
 */
[[nodiscard]] constexpr double shearModulusFromPoisson(double youngsModulus, double poissonRatio) noexcept
{
    return youngsModulus / (2.0 * (1.0 + poissonRatio));
}

/**
 * @brief One tube of the concentric assembly: an immutable, validated value type.
 *
 * Geometry and material are checked once at construction, so every Tube that
 * exists is physically valid. To "modify" a tube, edit a copy of parameters()
 * and construct a new one. The stiffness coefficients are computed once, at
 * construction, from the thin-walled annulus formulas
 * EI = E·π/64·(OD⁴ − ID⁴) and GJ = G·π/32·(OD⁴ − ID⁴).
 *
 * @code{.cpp}
 * // Nitinol tube, 1.1 mm OD: straight 120 mm, then curved 80 mm with a 10 cm radius
 * const ctr::Tube tube{{.outerDiameter = 1.10e-3, .innerDiameter = 0.97e-3,
 *                       .youngsModulus = 65e9, .shearModulus = ctr::shearModulusFromPoisson(65e9, 0.32),
 *                       .straightLength = 120e-3, .curvedLength = 80e-3, .precurvature = {1.0 / 0.1, 0.0}}};
 * @endcode
 */
class CTR_EXPORT Tube
{
  public:
    /**
     * @brief Constructs a validated tube.
     * @param params Physical parameters (SI units).
     * @throws std::invalid_argument unless 0 < innerDiameter < outerDiameter, youngsModulus > 0,
     *         shearModulus > 0, straightLength ≥ 0, curvedLength ≥ 0, straightLength + curvedLength > 0
     *         and the pre-curvature is finite. NaNs are rejected.
     */
    explicit Tube(const TubeParams &params);

    /**
     * @brief Returns the parameters the tube was built from.
     * @return The validated parameters.
     */
    [[nodiscard]] const TubeParams &parameters() const noexcept { return m_params; }

    /**
     * @brief Returns the outer diameter.
     * @return OD [m].
     */
    [[nodiscard]] double outerDiameter() const noexcept { return m_params.outerDiameter; }

    /**
     * @brief Returns the inner diameter.
     * @return ID [m].
     */
    [[nodiscard]] double innerDiameter() const noexcept { return m_params.innerDiameter; }

    /**
     * @brief Returns the total length.
     * @return straightLength + curvedLength [m].
     */
    [[nodiscard]] double length() const noexcept { return m_params.straightLength + m_params.curvedLength; }

    /**
     * @brief Returns the length of the straight transmission section.
     * @return Straight length [m].
     */
    [[nodiscard]] double straightLength() const noexcept { return m_params.straightLength; }

    /**
     * @brief Returns the length of the pre-curved section.
     * @return Curved length [m].
     */
    [[nodiscard]] double curvedLength() const noexcept { return m_params.curvedLength; }

    /**
     * @brief Returns the pre-curvature of the curved section.
     * @return (u*ₓ, u*ᵧ) [1/m], tube body frame.
     */
    [[nodiscard]] const Vec2 &precurvature() const noexcept { return m_params.precurvature; }

    /**
     * @brief Returns the bending stiffness.
     * @return EI = E·π/64·(OD⁴ − ID⁴) [N·m²], identical about the body x and y axes.
     */
    [[nodiscard]] double bendingStiffness() const noexcept { return m_bendingStiffness; }

    /**
     * @brief Returns the torsional stiffness.
     * @return GJ = G·π/32·(OD⁴ − ID⁴) [N·m²].
     */
    [[nodiscard]] double torsionalStiffness() const noexcept { return m_torsionalStiffness; }

  private:
    TubeParams m_params;
    double m_bendingStiffness;
    double m_torsionalStiffness;
};

/// The tube assembly of a robot, innermost tube first.
using TubeSet = std::array<Tube, NUM_TUBES>;

/// @}

} // namespace ctr
