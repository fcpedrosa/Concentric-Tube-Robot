#include "ctr/Tube.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace ctr
{

namespace
{

/// OD⁴ − ID⁴, the geometric factor shared by both stiffness formulas.
[[nodiscard]] double annulusFactor(const TubeParams &p) noexcept
{
    const double od2 = p.outerDiameter * p.outerDiameter;
    const double id2 = p.innerDiameter * p.innerDiameter;
    return od2 * od2 - id2 * id2;
}

/// Returns a validated copy of the parameters (a cold path, so always checked, Release included).
TubeParams validated(const TubeParams &p)
{
    // Written as !(valid) so that NaNs fail every test.
    if (!(p.innerDiameter > 0.0))
        throw std::invalid_argument("ctr::Tube: inner diameter must be positive");
    if (!(p.outerDiameter > p.innerDiameter) || !std::isfinite(p.outerDiameter))
        throw std::invalid_argument("ctr::Tube: outer diameter must be finite and exceed the inner diameter");
    if (!(p.youngsModulus > 0.0) || !std::isfinite(p.youngsModulus))
        throw std::invalid_argument("ctr::Tube: Young's modulus must be positive and finite");
    if (!(p.shearModulus > 0.0) || !std::isfinite(p.shearModulus))
        throw std::invalid_argument("ctr::Tube: shear modulus must be positive and finite");
    if (!(p.straightLength >= 0.0) || !(p.curvedLength >= 0.0) || !(p.straightLength + p.curvedLength > 0.0) ||
        !std::isfinite(p.straightLength + p.curvedLength))
        throw std::invalid_argument("ctr::Tube: section lengths must be finite and non-negative, with a positive sum");
    if (!blaze::isfinite(p.precurvature))
        throw std::invalid_argument("ctr::Tube: pre-curvature must be finite");
    return p;
}

} // namespace

Tube::Tube(const TubeParams &params)
    : m_params(validated(params)),
      m_bendingStiffness(params.youngsModulus * (std::numbers::pi / 64.0) * annulusFactor(params)),
      m_torsionalStiffness(params.shearModulus * (std::numbers::pi / 32.0) * annulusFactor(params))
{
}

} // namespace ctr
