// Consumer smoke test: only public, installed headers; exit code 0 on success.
#include <ctr/CTR.hpp>

#include <cstdio>

int main()
{
    using namespace ctr;
    static_assert(kVersionMajor == 4);

    constexpr double E = 65.0e9;
    constexpr double G = shearModulusFromPoisson(E, 0.32);
    TubeSet tubes = {Tube{{.outerDiameter = 0.92e-3,
                           .innerDiameter = 0.80e-3,
                           .youngsModulus = E,
                           .shearModulus = G,
                           .straightLength = 190e-3,
                           .curvedLength = 60e-3,
                           .precurvature = {25.0, 0.0}}},
                     Tube{{.outerDiameter = 1.10e-3,
                           .innerDiameter = 0.97e-3,
                           .youngsModulus = E,
                           .shearModulus = G,
                           .straightLength = 120e-3,
                           .curvedLength = 80e-3,
                           .precurvature = {10.0, 0.0}}},
                     Tube{{.outerDiameter = 1.40e-3,
                           .innerDiameter = 1.20e-3,
                           .youngsModulus = E,
                           .shearModulus = G,
                           .straightLength = 90e-3,
                           .curvedLength = 40e-3,
                           .precurvature = {7.14, 0.0}}}};

    const JointConfig home{.beta = {-120e-3, -100e-3, -80e-3}, .alpha = {0.0, 0.0, 0.0}};
    CTR robot(std::move(tubes), home);
    if (!robot.actuate(home) || !robot.kinematicJacobian())
        return 1;

    std::printf("ctr_kinematics %s: tip z = %.6f m\n", kVersionString, (*robot.tipPosition())[2UL]);
    return 0;
}
