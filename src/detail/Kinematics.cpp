#include "detail/Kinematics.hpp"

#include "detail/LinearAlgebra.hpp"
#include "detail/RootFinders.hpp"

namespace ctr::detail
{

namespace
{

[[nodiscard]] Vec3 tipOf(const Shot &shot)
{
    return blaze::subvector<StateIdx::POS_X, 3UL>(shot.distal);
}

} // namespace

ForwardSolution solveForward(const RobotModel &robot, const JointConfig &q, const ShootingVector &seed,
                             Trajectory *record)
{
    const ShootingModel model(robot.tubes, q, robot.load, robot.settings.integrationStep);

    ShootingVector x = seed;
    const FKResult result = solveBVP(robot.settings.method, model, x, robot.settings.bvpTolerance);
    const Shot shot = model.shoot(x, record);
    return {.result = result, .x = x, .distal = shot.distal, .distalEnds = model.segmentation().distalEnds()};
}

Mat<3UL, NUM_JOINTS> kinematicJacobian(const RobotModel &robot, const JointConfig &q, const ShootingVector &xStar)
{
    constexpr double dX = 1.0e-6;     // shooting variables [1/m]
    constexpr double dBeta = 1.0e-5;  // [m]
    constexpr double dAlpha = 1.0e-4; // [rad]

    const double ds = robot.settings.integrationStep;
    const ShootingModel model(robot.tubes, q, robot.load, ds);

    const Shot base = model.shoot(xStar);
    const ShootingVector &F0 = base.residual;
    const Vec3 tip0 = tipOf(base);

    // ∂F/∂x (5×5) and ∂r/∂x (3×5). Unloaded fast path: the moment rows of F
    // are exactly x₀/x₁, so those Fx columns are unit vectors and (since the
    // matching rows of Fx⁻¹Fq then vanish) the Rx columns never contribute.
    Mat<SHOOTING_DIM, SHOOTING_DIM> Fx;
    Mat<3UL, SHOOTING_DIM> Rx;
    std::size_t firstX = 0UL;
    if (model.unloaded())
    {
        blaze::column(Fx, 0UL) = ShootingVector{1.0, 0.0, 0.0, 0.0, 0.0};
        blaze::column(Fx, 1UL) = ShootingVector{0.0, 1.0, 0.0, 0.0, 0.0};
        blaze::column(Rx, 0UL) = 0.0;
        blaze::column(Rx, 1UL) = 0.0;
        firstX = 2UL;
    }

    ShootingVector xp(xStar);
    for (std::size_t j = firstX; j < SHOOTING_DIM; ++j)
    {
        xp[j] += dX;
        const Shot shot = model.shoot(xp);
        blaze::column(Fx, j) = (shot.residual - F0) / dX;
        blaze::column(Rx, j) = (tipOf(shot) - tip0) / dX;
        xp[j] = xStar[j];
    }

    // ∂F/∂q (5×6) and ∂r/∂q (3×6): one shot per joint at FIXED x*. Each
    // perturbed configuration gets its own model (β moves segment boundaries).
    Mat<SHOOTING_DIM, NUM_JOINTS> Fq;
    Mat<3UL, NUM_JOINTS> Rq;
    const Vec6 q0 = q.toVector();
    for (std::size_t i = 0UL; i < NUM_JOINTS; ++i)
    {
        const double step = (i < NUM_TUBES) ? dBeta : dAlpha;
        Vec6 qp = q0;
        qp[i] = q0[i] + step;

        const Shot shot = ShootingModel(robot.tubes, JointConfig::fromVector(qp), robot.load, ds).shoot(xStar);
        blaze::column(Fq, i) = (shot.residual - F0) / step;
        blaze::column(Rq, i) = (tipOf(shot) - tip0) / step;
    }

    // F(x(q), q) = 0  ⇒  dx/dq = −Fx⁻¹Fq  ⇒  dr/dq = Rq − Rx·Fx⁻¹·Fq.
    const Mat<SHOOTING_DIM, NUM_JOINTS> Y = invertJacobian(Fx) * Fq;
    return Rq - Rx * Y;
}

} // namespace ctr::detail
