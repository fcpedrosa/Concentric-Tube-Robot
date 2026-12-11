// Demonstrates the intended use of the CTR kinematics library: build three
// tubes, assemble a robot, solve the forward kinematics (FK), then steer the
// tip to a Cartesian target with the inverse kinematics (IK).

#include <ctr/CTR.hpp>

#include <chrono>
#include <iostream>

int main()
{
    using namespace ctr;
    using Clock = std::chrono::steady_clock;

    // ── Material: superelastic Nitinol ──────────────────────────────────────
    constexpr double E = 65.0e9;                           // Young's modulus [Pa]
    constexpr double G = shearModulusFromPoisson(E, 0.32); // shear modulus [Pa]

    // ── The three tubes, innermost first (SI units: m, Pa, 1/m) ─────────────
    TubeSet tubes = {
        Tube{{.outerDiameter = 0.92e-3,
              .innerDiameter = 0.80e-3,
              .youngsModulus = E,
              .shearModulus = G,
              .straightLength = 190.0e-3,
              .curvedLength = 60.0e-3,
              .precurvature = {1.0 / 40.0e-3, 0.0}}},
        Tube{{.outerDiameter = 1.10e-3,
              .innerDiameter = 0.97e-3,
              .youngsModulus = E,
              .shearModulus = G,
              .straightLength = 120.0e-3,
              .curvedLength = 80.0e-3,
              .precurvature = {1.0 / 100.0e-3, 0.0}}},
        Tube{{.outerDiameter = 1.40e-3,
              .innerDiameter = 1.20e-3,
              .youngsModulus = E,
              .shearModulus = G,
              .straightLength = 90.0e-3,
              .curvedLength = 40.0e-3,
              .precurvature = {1.0 / 140.0e-3, 0.0}}},
    };

    // ── Home configuration: β retractions [m], α rotations [rad] ────────────
    const JointConfig home{.beta = {-120.0e-3, -100.0e-3, -80.0e-3}, .alpha = {0.0, 0.0, 0.0}};

    CTR robot(std::move(tubes), home, {.bvpTolerance = 1.0e-6});

    // ── Forward kinematics ──────────────────────────────────────────────────
    auto start = Clock::now();
    const FKResult fk = robot.actuate(home);
    const auto fkMicros = std::chrono::duration_cast<std::chrono::microseconds>(Clock::now() - start).count();

    if (!fk)
    {
        std::cerr << "FK failed (residual " << fk.residual << ")\n";
        return 1;
    }
    std::cout << "FK converged in " << fkMicros << " us (" << fk.iterations << " iterations, residual " << fk.residual
              << ").\nTip position [m]: " << blaze::trans(*robot.tipPosition());

    // ── Inverse kinematics ──────────────────────────────────────────────────
    // A verified-reachable target: the tip of FK at a reference configuration.
    const JointConfig reference{.beta = {-95.0e-3, -70.0e-3, -35.0e-3}, .alpha = {0.0, deg2rad(60.0), deg2rad(-75.0)}};
    CTR probe = robot; // an independent copy
    if (!probe.actuate(reference))
        return 1;
    const Vec3 target = *probe.tipPosition();

    constexpr double positionTolerance = 0.5e-3; // [m]
    start = Clock::now();
    const IKResult ik = robot.solveIK(target, positionTolerance);
    const auto ikMillis = std::chrono::duration_cast<std::chrono::milliseconds>(Clock::now() - start).count();

    std::cout << "\nIK " << (ik ? "reached" : "did NOT reach") << " the target in " << ikMillis << " ms ("
              << ik.iterations << " iterations).\n"
              << "Target [m]:            " << blaze::trans(target)
              << "Tip position [m]:      " << blaze::trans(robot.backbone().tip())
              << "Joint values β [m]:    " << blaze::trans(ik.q.beta)
              << "Joint values α [rad]:  " << blaze::trans(ik.q.alpha)
              << "Position error [mm]:   " << ik.positionError * 1.0e3 << '\n';

    return ik ? 0 : 1;
}
