#include "detail/InverseKinematics.hpp"

#include "ctr/Angles.hpp"
#include "detail/LinearAlgebra.hpp"
#include "detail/TelescopicLimits.hpp"

#include <algorithm>
#include <cmath>

namespace ctr::detail
{

IKOutcome solveInverse(const RobotModel &robot, const JointConfig &q0, const ShootingVector &seed, const Vec3 &target,
                       double tolerance, const IKOptions &options)
{
    // ── A valid FK state at the start configuration (one cold retry) ─────────
    ShootingVector x0 = seed;
    sanitizeShootingVector(x0);
    ForwardSolution fk = solveForward(robot, q0, x0);
    if (!fk.result)
    {
        fk = solveForward(robot, q0, ShootingVector{});
        if (!fk.result)
            return {.q = q0, .x = fk.x, .iterations = 0UL};
    }

    // Accepted state: configuration, shooting vector, tip, error.
    Vec6 qAcc = q0.toVector();
    ShootingVector xAcc = fk.x;
    Vec3 tipAcc = fk.tip();
    Vec3 e = target - tipAcc;
    double errAcc = blaze::norm(e);

    const TelescopicLimits limits(robot.tubes, options.tubeClearance);

    // Per-joint step caps: the scaling that makes β [m] and α [rad] commensurable.
    Vec6 caps;
    for (std::size_t i = 0UL; i < NUM_JOINTS; ++i)
        caps[i] = (i < NUM_TUBES) ? options.maxBetaStep : options.maxAlphaStep;

    // Levenberg-Marquardt damping state (dimensionally scaled inside the loop).
    double lambda = options.dampingSeed;
    double nu = 2.0;

    std::size_t iter = 0UL;
    std::size_t stallCount = 0UL;

    while ((errAcc > tolerance) && (iter < options.maxIterations))
    {
        ++iter;
        const JointConfig qAccCfg = JointConfig::fromVector(qAcc);

        // ── Total kinematic Jacobian on the equilibrium manifold ─────────────
        Mat<3UL, NUM_JOINTS> J = kinematicJacobian(robot, qAccCfg, xAcc);
        if (!blaze::isfinite(J))
        {
            // Rare: re-solve at the accepted configuration and retry once.
            sanitizeShootingVector(xAcc);
            const ForwardSolution again = solveForward(robot, qAccCfg, xAcc);
            xAcc = again.x;
            J = kinematicJacobian(robot, qAccCfg, xAcc);
            if (!again.result || !blaze::isfinite(J))
                break;
        }

        // ── Damped least-squares step in cap-normalized joint space ──────────
        // q̃ᵢ = qᵢ/capᵢ makes "one unit" mean "one full step" for every joint:
        // J̃ = J·diag(caps), solve (J̃J̃ᵀ + μI)h = e, Δq̃ = J̃ᵀh, and a uniform
        // ‖Δq̃‖∞ ≤ 1 cap is then fair across joint types.
        e = target - tipAcc;

        Mat<3UL, NUM_JOINTS> Js(J);
        for (std::size_t i = 0UL; i < NUM_JOINTS; ++i)
            blaze::column(Js, i) *= caps[i];

        const Mat3 JJt = Js * blaze::trans(Js);
        const double mu = lambda * blaze::max(blaze::abs(blaze::diagonal(JJt)));
        Mat3 damped(JJt);
        for (std::size_t i = 0UL; i < 3UL; ++i)
            damped(i, i) += mu;
        const Vec3 h = solveLinear<3UL>(damped, e);

        Vec6 dqScaled = blaze::trans(Js) * h;
        if (const double dqInf = blaze::linfNorm(dqScaled); dqInf > 1.0)
            dqScaled *= 1.0 / dqInf;

        // ── Backtracking along the capped direction ──────────────────────────
        // λ is deliberately NOT the step-length knob: the cap already bounds
        // the step, and inflating λ both shortens AND rotates it at the price
        // of a fresh Jacobian (~10 shots), whereas a halved trial costs one
        // BVP solve. λ only re-conditions the direction when no length works.
        bool accepted = false;
        double t = 1.0;
        for (std::size_t bt = 0UL; (bt <= options.maxBacktracks) && !accepted; ++bt, t *= 0.5)
        {
            Vec6 dq = caps * (dqScaled * t); // element-wise back-scaling

            // Only β is constrained (telescoping polyhedron); α is free up to the 2π wrap.
            blaze::subvector<0UL, NUM_TUBES>(dq) =
                limits.projectStep(blaze::subvector<0UL, NUM_TUBES>(qAcc), blaze::subvector<0UL, NUM_TUBES>(dq));

            Vec6 qTrial = qAcc + dq;
            // The wrap is an exact 2π congruence, so it leaves FK unchanged and
            // the linear model below keeps using the unwrapped step.
            const Vec6 dqActual = qTrial - qAcc;
            for (std::size_t i = NUM_TUBES; i < NUM_JOINTS; ++i)
                qTrial[i] = wrapToPi(qTrial[i]);

            const ForwardSolution trial = solveForward(robot, JointConfig::fromVector(qTrial), xAcc);
            if (!trial.result)
                continue; // a failed BVP is a bad step, not a bad direction

            const Vec3 tipTrial = trial.tip();
            const double errTrial = blaze::norm(target - tipTrial);
            if (errTrial >= errAcc)
                continue; // overshoot: halve and retry, Jacobian untouched

            // Gain ratio for the damping update (Madsen, Nielsen & Tingleff).
            const double predicted = blaze::sqrNorm(e) - blaze::sqrNorm(e - J * dqActual);
            const double rho = (blaze::sqrNorm(e) - errTrial * errTrial) / std::max(predicted, 1.0e-300);

            accepted = true;
            qAcc = qTrial;
            xAcc = trial.x;
            tipAcc = tipTrial;

            // Stall test relative to the tolerance being chased: below a
            // thousandth of it per step, closing the gap would take >1000
            // iterations. Backtracking would otherwise keep accepting
            // sub-nanometre gains at the workspace boundary forever.
            stallCount = (errAcc - errTrial < 1.0e-3 * tolerance) ? stallCount + 1UL : 0UL;
            errAcc = errTrial;

            lambda *= std::max(1.0 / 3.0, 1.0 - std::pow(2.0 * rho - 1.0, 3.0));
            // Floor at the seed: below it μ is negligible against J̃J̃ᵀ, and λ
            // would only drift down, costing an expensive climb back later.
            lambda = std::max(lambda, options.dampingSeed);
            nu = 2.0;
        }

        if (!accepted)
        {
            // No length along this direction helped: the direction itself is
            // wrong. Damp harder so the next one tilts toward the gradient.
            lambda *= nu;
            nu *= 2.0;
            if (lambda > 1.0e8)
                break; // model exhausted: no productive step exists
        }

        if (stallCount >= 3UL)
            break;
    }

    return {.q = JointConfig::fromVector(qAcc), .x = xAcc, .iterations = iter};
}

} // namespace ctr::detail
