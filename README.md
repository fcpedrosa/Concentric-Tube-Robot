# Concentric Tube Robot — Kinematics Library

[![CI](https://github.com/fcpedrosa/Concentric-Tube-Robot/actions/workflows/ci.yml/badge.svg)](https://github.com/fcpedrosa/Concentric-Tube-Robot/actions/workflows/ci.yml)
[![Docs](https://github.com/fcpedrosa/Concentric-Tube-Robot/actions/workflows/docs.yml/badge.svg)](https://fcpedrosa.github.io/Concentric-Tube-Robot/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

A C++23 library implementing the forward and inverse kinematics of a
**three-tube concentric tube robot (CTR)**, based on the Cosserat-theory
kinematic model of Rucker, Jones & Webster (*IEEE Transactions on Robotics*,
2010) [[1]](#references).

<p align="center">
  <img src="images/CTR_Assembly.png" alt="CTR assembly" width="55%">
</p>

## Features

- **Forward kinematics** as a shooting-method boundary value problem over the
  15-dimensional Cosserat state, integrated with a deterministic fixed-step
  RK4 (tip accuracy ≈ 3×10⁻¹¹ m at the default 1 mm step), with automatic
  warm starts between solves.
- **Inverse kinematics** by damped least squares on the *exact* total
  kinematic Jacobian (implicit function theorem on the shooting residual),
  with telescoping joint limits handled as a polyhedron. Typical solve: a few
  milliseconds; warm-started tracking ≈ 1 ms per 2 mm step.
- **Honest, typed results**: `FKResult`/`IKResult` report convergence,
  iterations and the achieved error; `tipPosition()` is a `std::optional`
  and `kinematicJacobian()` a `std::expected`, so stale or missing solutions
  cannot be mistaken for real ones.
- **Four BVP solvers** (modified Newton–Raphson with robust fallbacks —
  default — Levenberg–Marquardt, Powell dog-leg, Broyden), allocation-free and
  LAPACK-free.
- **External loading**: distal point forces and moments; the unloaded case
  automatically uses a reduced 3-unknown fast path.
- Modern C++23 value types (`CTR`, `Tube`, `Backbone`, `JointConfig`), SI
  units everywhere, and a proper CMake package (`ctr::kinematics`, static or
  shared).

## Requirements

| Dependency | Version | Notes |
|---|---|---|
| CMake        | ≥ 3.26 | |
| C++ compiler | C++23  | GCC ≥ 13 or Clang ≥ 17 |
| Blaze        | ≥ 3.8  | linear algebra; fetched automatically if not installed |
| Boost        | ≥ 1.74 | header-only Boost.Odeint, **build time only** |
| Catch2       | v3     | tests only; found or fetched automatically |
| Doxygen      | ≥ 1.9  | documentation only |

## Building

```sh
git clone https://github.com/fcpedrosa/Concentric-Tube-Robot.git
cd Concentric-Tube-Robot
cmake --preset release
cmake --build --preset release
./build/release/bin/ctr_demo
```

Presets: `dev` (Debug + warnings), `dev-shared`, `dev-clang`, `dev-asan`
(ASan + UBSan), `ci` (Release, `-Werror`), `release`, `release-native`
(`-march=native` + LTO), `bench`, `docs`. Pass `-DBUILD_SHARED_LIBS=ON` for a
shared library. See the [build documentation](https://fcpedrosa.github.io/Concentric-Tube-Robot/building.html)
for all options.

## Testing

```sh
ctest --preset dev            # full suite
ctest --preset dev-quick      # skip the slow study and the package tests
ctest --preset dev -L unit    # unit tests only
```

The suite covers golden forward-kinematics values, analytic anchors
(straight tubes, planar arc chain, twist-rate identity, rotational
equivariance), root finders on analytic systems, 4-solver cross-validation,
the Jacobian against central differences, FK → IK → FK round trips, the
public API's semantics, and an install + `find_package()` consumer build.

## Using the library

```cmake
find_package(ctr_kinematics 4 CONFIG REQUIRED)
target_link_libraries(your_app PRIVATE ctr::kinematics)
```

```cpp
#include <ctr/CTR.hpp>
using namespace ctr;

constexpr double E = 65e9, G = shearModulusFromPoisson(E, 0.32);
TubeSet tubes = {   // innermost first
    Tube{{.outerDiameter = 0.92e-3, .innerDiameter = 0.80e-3, .youngsModulus = E, .shearModulus = G,
          .straightLength = 190e-3, .curvedLength = 60e-3, .precurvature = {25.0, 0.0}}},
    Tube{{.outerDiameter = 1.10e-3, .innerDiameter = 0.97e-3, .youngsModulus = E, .shearModulus = G,
          .straightLength = 120e-3, .curvedLength = 80e-3, .precurvature = {10.0, 0.0}}},
    Tube{{.outerDiameter = 1.40e-3, .innerDiameter = 1.20e-3, .youngsModulus = E, .shearModulus = G,
          .straightLength = 90e-3, .curvedLength = 40e-3, .precurvature = {7.14, 0.0}}},
};

const JointConfig home{.beta = {-120e-3, -100e-3, -80e-3}, .alpha = {0.0, 0.0, 0.0}};
CTR robot(std::move(tubes), home);

if (robot.actuate(home))                       // forward kinematics
    std::cout << blaze::trans(*robot.tipPosition());
const IKResult ik = robot.solveIK(target, 5e-4);   // inverse kinematics, 0.5 mm
```

See [`examples/fk_ik_demo.cpp`](examples/fk_ik_demo.cpp) for a complete
program, and the [documentation](https://fcpedrosa.github.io/Concentric-Tube-Robot/)
for the user guide, the mathematical model, the architecture and the API
reference. Porting from version 3? See the
[migration guide](https://fcpedrosa.github.io/Concentric-Tube-Robot/migration.html).

## Documentation

```sh
cmake --preset docs && cmake --build --preset docs   # → build/docs/docs/html/index.html
```

Doxygen warnings fail the build; `-DCTR_DOCS_INTERNAL=ON` also documents the
private implementation.

## Conventions (summary)

- **SI units everywhere**: meters, radians, pascals, newtons, 1/m.
- Tubes ordered innermost first; joint configuration `JointConfig{beta, alpha}`
  (flat order `[β₁ β₂ β₃ α₁ α₂ α₃]` where a 6-vector is needed).
- Positions in the base frame at the robot base, backbone leaving along +z.

## References

[1] D. C. Rucker, B. A. Jones and R. J. Webster III, "A Geometrically Exact
Model for Externally Loaded Concentric-Tube Continuum Robots," *IEEE
Transactions on Robotics*, vol. 26, no. 5, pp. 769–780, Oct. 2010.

## License

This project is licensed under the [MIT License](LICENSE).

## Contact

Filipe C. Pedrosa — [@fcpedrosa](https://github.com/fcpedrosa)