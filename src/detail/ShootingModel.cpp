#include "detail/ShootingModel.hpp"

#include "detail/BackboneOde.hpp"
#include "detail/Rotation.hpp"

#include <boost/numeric/odeint/algebra/vector_space_algebra.hpp>
#include <boost/numeric/odeint/stepper/runge_kutta4.hpp>

#include <cmath>
#include <functional>

namespace ctr::detail
{

ShootingModel::ShootingModel(const TubeSet &tubes, const JointConfig &q, const DistalLoad &load, double ds)
    : m_segmentation(tubes, q.beta), m_q(q), m_load(load), m_ds(ds), m_EI1(tubes[0UL].bendingStiffness()),
      m_GJ1(tubes[0UL].torsionalStiffness()), m_unloaded(load.isZero())
{
}

Shot ShootingModel::shoot(const ShootingVector &x, Trajectory *record) const
{
    using namespace StateIdx;

    // Classic RK4 driven by the fixed-step loop below. Deliberately NOT an
    // error-controlled stepper: both finite-difference Jacobians rely on the
    // truncation error cancelling between nominal and perturbed shots, which
    // needs a deterministic step sequence. A one-step method also has no
    // restart transient at the 5-6 material discontinuities per backbone.
    boost::numeric::odeint::runge_kutta4<State, double, State, double, boost::numeric::odeint::vector_space_algebra>
        stepper;

    // Proximal values. θᵢ(0) = αᵢ − βᵢ·uzᵢ(0) (twist wind-up along the straight
    // transmission), re-referenced so θ₁ ≡ 0 with α₁(0) absorbed into the base
    // orientation. The shooting vector is non-dimensional (moments as mb/EI₁);
    // the ODE state carries physical moments [N·m].
    const Vec3 &b = m_q.beta;
    const Vec3 &a = m_q.alpha;
    const double alpha1_0 = a[0UL] - b[0UL] * x[2UL];
    const Vec4 h0 = quaternionAboutZ(alpha1_0);

    State y;
    y[MB_X] = x[0UL] * m_EI1;
    y[MB_Y] = x[1UL] * m_EI1;
    y[UZ_1] = x[2UL];
    y[UZ_2] = x[3UL];
    y[UZ_3] = x[4UL];
    y[THETA_1] = 0.0;
    y[THETA_2] = a[1UL] - b[1UL] * x[3UL] - alpha1_0;
    y[THETA_3] = a[2UL] - b[2UL] * x[4UL] - alpha1_0;
    y[POS_X] = 0.0;
    y[POS_Y] = 0.0;
    y[POS_Z] = 0.0;
    y[QUAT_W] = h0[0UL];
    y[QUAT_X] = h0[1UL];
    y[QUAT_Y] = h0[2UL];
    y[QUAT_Z] = h0[3UL];

    const auto points = m_segmentation.transitionPoints();
    const Vec3 &distalEnds = m_segmentation.distalEnds();
    const double ds = m_ds;

    if (record != nullptr)
    {
        record->states.clear();
        record->arcLengths.clear();
        const auto estimate = static_cast<std::size_t>(points.back() / ds) + 2UL * points.size();
        record->states.reserve(estimate);
        record->arcLengths.reserve(estimate);
    }
    const auto sample = [record](const State &state, double s)
    {
        if (record != nullptr)
        {
            record->states.push_back(state);
            record->arcLengths.push_back(s);
        }
    };

    // uz₂/uz₃ at the respective tubes' distal ends. Distal ends are transition
    // points, hence segment boundaries, so they are captured inside the loop.
    // Initialized at s = 0 for the degenerate fully-retracted case.
    double uz2Distal = y[UZ_2];
    double uz3Distal = y[UZ_3];

    for (std::size_t k = 0UL; k + 1UL < points.size(); ++k)
    {
        const double sStart = points[k];
        const double sEnd = points[k + 1UL];
        const BackboneOde ode(m_segmentation.segment(k), m_load.force);

        // Fixed-step march: nFull steps of ds plus one explicit remainder step.
        const auto nFull = static_cast<std::size_t>(std::floor((sEnd - sStart) / ds + 1.0e-9));

        double s = sStart;
        sample(y, s);
        for (std::size_t step = 0UL; step < nFull; ++step)
        {
            stepper.do_step(std::cref(ode), y, s, ds);
            s += ds;
            sample(y, s);
        }
        if (const double rem = sEnd - s; rem > 1.0e-12)
        {
            stepper.do_step(std::cref(ode), y, s, rem);
            sample(y, sEnd);
        }

        if (std::fabs(sEnd - distalEnds[1UL]) < kTransitionMergeTol)
            uz2Distal = y[UZ_2];
        if (std::fabs(sEnd - distalEnds[2UL]) < kTransitionMergeTol)
            uz3Distal = y[UZ_3];
    }

    // Degenerate fully-retracted robot (no segment at all): the backbone is the base point.
    if (points.size() == 1UL)
        sample(y, 0.0);

    // Distal boundary conditions. Unloaded fast path: the transverse proximal
    // moment then vanishes exactly, so the moment rows are replaced by the
    // equivalent trivial constraints x₀ = x₁ = 0 (same solution set, exactly
    // linear: Newton satisfies them in one step).
    if (m_unloaded)
        return {.residual = {x[0UL], x[1UL], y[UZ_1], uz2Distal, uz3Distal}, .distal = y};

    const Mat3 R1 = rotationFromQuaternion(blaze::subvector<QUAT_W, 4UL>(y));
    const Vec3 distalMoment = blaze::trans(R1) * m_load.moment; // tube-1 body frame

    return {.residual = {(y[MB_X] - distalMoment[0UL]) / m_EI1, (y[MB_Y] - distalMoment[1UL]) / m_EI1,
                         y[UZ_1] - distalMoment[2UL] / m_GJ1, uz2Distal, uz3Distal},
            .distal = y};
}

Mat<SHOOTING_DIM, SHOOTING_DIM> ShootingModel::jacobian(const ShootingVector &x, const ShootingVector &fx) const
{
    Mat<SHOOTING_DIM, SHOOTING_DIM> J;

    // Relative step with an absolute floor.
    constexpr double kRelStep = 1.0e-7;
    constexpr double kMinStep = 1.0e-9;
    const ShootingVector scaled = x * kRelStep;
    const ShootingVector step = blaze::generate(SHOOTING_DIM,
                                                [&](std::size_t i)
                                                {
                                                    return (std::fabs(scaled[i]) > kMinStep)
                                                               ? scaled[i]
                                                               : std::copysign(kMinStep, x[i]);
                                                });

    std::size_t first = 0UL;
    if (m_unloaded)
    {
        blaze::column(J, 0UL) = ShootingVector{1.0, 0.0, 0.0, 0.0, 0.0};
        blaze::column(J, 1UL) = ShootingVector{0.0, 1.0, 0.0, 0.0, 0.0};
        first = 2UL;
    }

    ShootingVector xp(x);
    for (std::size_t j = first; j < SHOOTING_DIM; ++j)
    {
        xp[j] += step[j];
        blaze::column(J, j) = (residual(xp) - fx) / step[j];
        xp[j] = x[j];
    }
    return J;
}

} // namespace ctr::detail
