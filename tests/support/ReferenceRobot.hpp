#pragma once

// The reference robot (identical to examples/fk_ik_demo.cpp), shared by the
// tests and the benchmarks. Framework-free: no Catch2 dependency.

#include "ctr/CTR.hpp"

namespace ctr::testing
{

/// Young's modulus of Nitinol used by the reference robot [Pa].
inline constexpr double kE = 65.0e9;
/// Poisson ratio of Nitinol.
inline constexpr double kNu = 0.32;
/// Derived shear modulus [Pa].
inline constexpr double kG = shearModulusFromPoisson(kE, kNu);

/// The reference home configuration.
inline const JointConfig kHomeConfig{.beta = {-120.0e-3, -100.0e-3, -80.0e-3}, .alpha = {0.0, 0.0, 0.0}};

/// BVP tolerance used by all tests unless stated otherwise.
inline constexpr double kBVPTol = 1.0e-6;

/// Parameters of reference tube @p i (innermost first), with an optional pre-curvature override.
[[nodiscard]] inline TubeParams referenceTubeParams(std::size_t i)
{
    switch (i)
    {
    case 0UL:
        return {.outerDiameter = 0.92e-3,
                .innerDiameter = 0.80e-3,
                .youngsModulus = kE,
                .shearModulus = kG,
                .straightLength = 190.0e-3,
                .curvedLength = 60.0e-3,
                .precurvature = {1.0 / 40.0e-3, 0.0}};
    case 1UL:
        return {.outerDiameter = 1.10e-3,
                .innerDiameter = 0.97e-3,
                .youngsModulus = kE,
                .shearModulus = kG,
                .straightLength = 120.0e-3,
                .curvedLength = 80.0e-3,
                .precurvature = {1.0 / 100.0e-3, 0.0}};
    default:
        return {.outerDiameter = 1.40e-3,
                .innerDiameter = 1.20e-3,
                .youngsModulus = kE,
                .shearModulus = kG,
                .straightLength = 90.0e-3,
                .curvedLength = 40.0e-3,
                .precurvature = {1.0 / 140.0e-3, 0.0}};
    }
}

/// The three reference tubes, innermost first.
[[nodiscard]] inline TubeSet makeReferenceTubes()
{
    return {Tube{referenceTubeParams(0UL)}, Tube{referenceTubeParams(1UL)}, Tube{referenceTubeParams(2UL)}};
}

/// Solver settings of the reference robot.
[[nodiscard]] inline SolverSettings
referenceSettings(RootFindingMethod method = RootFindingMethod::ModifiedNewtonRaphson)
{
    return {.bvpTolerance = kBVPTol, .method = method};
}

/// The reference robot at its home configuration (nothing solved yet).
[[nodiscard]] inline CTR makeReferenceRobot(RootFindingMethod method = RootFindingMethod::ModifiedNewtonRaphson)
{
    return CTR(makeReferenceTubes(), kHomeConfig, referenceSettings(method));
}

/// The reference geometry with zero pre-curvature (perfectly straight tubes).
[[nodiscard]] inline CTR makeStraightRobot()
{
    TubeSet tubes = makeReferenceTubes();
    for (std::size_t i = 0UL; i < NUM_TUBES; ++i)
    {
        TubeParams p = referenceTubeParams(i);
        p.precurvature = {0.0, 0.0};
        tubes[i] = Tube{p};
    }
    return CTR(std::move(tubes), kHomeConfig, referenceSettings());
}

/// The home configuration with the given tube rotations [rad].
[[nodiscard]] inline JointConfig homeWithAlpha(double a1, double a2, double a3)
{
    JointConfig q = kHomeConfig;
    q.alpha = {a1, a2, a3};
    return q;
}

/// Max-norm distance between two 3-vectors.
[[nodiscard]] inline double maxAbsDiff(const Vec3 &a, const Vec3 &b)
{
    return blaze::linfNorm(a - b);
}

} // namespace ctr::testing
