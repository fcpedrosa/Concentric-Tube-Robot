#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "detail/BackboneOde.hpp"

using namespace ctr;
using ctr::detail::BackboneOde;
using ctr::detail::SegmentProperties;
using Catch::Matchers::WithinAbs;

namespace
{
/// Identity orientation, zero moment and twist, at the origin.
State restState()
{
    State y(0.0);
    y[StateIdx::QUAT_W] = 1.0;
    return y;
}
} // namespace

TEST_CASE("Straight unloaded segment: the backbone runs along z and nothing else changes", "[unit][ode]")
{
    const SegmentProperties seg{.EI = {2.0, 3.0, 0.0}, .GJ = {1.5, 2.5, 0.0}};
    const BackboneOde ode(seg, Vec3{0.0, 0.0, 0.0});

    State dyds;
    ode(restState(), dyds, 0.0);
    CHECK(dyds[StateIdx::POS_Z] == 1.0);
    dyds[StateIdx::POS_Z] = 0.0;
    CHECK(blaze::linfNorm(dyds) == 0.0);
}

TEST_CASE("A single pre-curved tube bends at its pre-curvature", "[unit][ode]")
{
    // Only tube 1 present: u1 = (mb + EI·u*) / EI = u* when mb = 0.
    const double ux = 10.0;
    const SegmentProperties seg{.EI = {2.0, 0.0, 0.0}, .GJ = {1.0, 0.0, 0.0}, .precurvatureX = {ux, 0.0, 0.0}};
    const BackboneOde ode(seg, Vec3{0.0, 0.0, 0.0});

    State dyds;
    ode(restState(), dyds, 0.0);
    // h' = ½ h ⊗ [0, u]: from the identity, h'_x = ½ uₓ.
    CHECK_THAT(dyds[StateIdx::QUAT_X], WithinAbs(0.5 * ux, 1e-15));
    CHECK(dyds[StateIdx::THETA_2] == 0.0); // absent tubes do not twist
    CHECK(dyds[StateIdx::UZ_1] == 0.0);    // u × u* = 0 for a planar arc
}

TEST_CASE("A distal force produces a moment gradient", "[unit][ode]")
{
    const SegmentProperties seg{.EI = {2.0, 0.0, 0.0}, .GJ = {1.0, 0.0, 0.0}};
    const BackboneOde loaded(seg, Vec3{0.0, 0.5, 0.0});

    State dyds;
    loaded(restState(), dyds, 0.0);
    // mb' = −u×mb − e3×(Rᵀf) = −e3×f at rest: (−(−f_y), −f_x) = (f_y, −f_x).
    CHECK_THAT(dyds[StateIdx::MB_X], WithinAbs(0.5, 1e-15));
    CHECK_THAT(dyds[StateIdx::MB_Y], WithinAbs(0.0, 1e-15));
    CHECK_THAT(dyds[StateIdx::POS_Z], WithinAbs(1.0, 1e-15));
}
