#include "ctr/CTR.hpp"

#include "detail/InverseKinematics.hpp"
#include "detail/Kinematics.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace ctr
{

namespace
{

/// Throws std::invalid_argument unless every tube fits inside the next one.
void validateNesting(const TubeSet &tubes)
{
    for (std::size_t i = 0UL; i + 1UL < NUM_TUBES; ++i)
        if (tubes[i].outerDiameter() > tubes[i + 1UL].innerDiameter())
            throw std::invalid_argument("ctr::CTR: tube " + std::to_string(i) + " does not fit inside tube " +
                                        std::to_string(i + 1UL) + " (outer diameter exceeds the next inner diameter)");
}

/// Throws std::invalid_argument unless the settings are within their documented ranges.
void validateSettings(const SolverSettings &settings)
{
    if (!(settings.bvpTolerance > 0.0) || !std::isfinite(settings.bvpTolerance))
        throw std::invalid_argument("ctr::SolverSettings: bvpTolerance must be positive and finite");
    if (!(settings.integrationStep >= 1.0e-5) || !(settings.integrationStep <= 1.0e-2))
        throw std::invalid_argument("ctr::SolverSettings: integrationStep must lie in [1e-5, 1e-2] m");
    switch (settings.method)
    {
    case RootFindingMethod::ModifiedNewtonRaphson:
    case RootFindingMethod::LevenbergMarquardt:
    case RootFindingMethod::PowellDogLeg:
    case RootFindingMethod::Broyden:
        return;
    }
    throw std::invalid_argument("ctr::SolverSettings: unknown root-finding method");
}

} // namespace

CTR::CTR(TubeSet tubes, const JointConfig &q, const SolverSettings &settings)
    : m_tubes(std::move(tubes)), m_q(q), m_settings(settings)
{
    validateNesting(m_tubes);
    validateSettings(m_settings);
}

// ─── Kinematics ──────────────────────────────────────────────────────────────

FKResult CTR::actuate(const JointConfig &q)
{
    m_q = q;
    return solveAndRecord(m_warmStart);
}

FKResult CTR::actuate(const JointConfig &q, const ShootingVector &seed)
{
    m_q = q;
    return solveAndRecord(seed);
}

FKResult CTR::solveAndRecord(const ShootingVector &seed)
{
    detail::Trajectory trajectory;
    const detail::ForwardSolution solution =
        detail::solveForward({.tubes = m_tubes, .load = m_load, .settings = m_settings}, m_q, seed, &trajectory);

    m_backbone = Backbone(std::move(trajectory.states), std::move(trajectory.arcLengths), solution.distalEnds,
                          solution.x, solution.result);
    m_solved = static_cast<bool>(solution.result);
    if (m_solved)
        m_warmStart = solution.x; // a failed solve must not poison the next warm start
    return solution.result;
}

IKResult CTR::solveIK(const Vec3 &target, double positionTolerance, const IKOptions &options)
{
    if (!(positionTolerance > 0.0))
        throw std::invalid_argument("ctr::CTR::solveIK: positionTolerance must be positive");

    const detail::IKOutcome outcome = detail::solveInverse({.tubes = m_tubes, .load = m_load, .settings = m_settings},
                                                           m_q, m_warmStart, target, positionTolerance, options);

    // Record the final shape. From a converged x this is a 0-iteration solve plus one shot.
    const FKResult fk = actuate(outcome.q, outcome.x);
    const double error = blaze::norm(target - m_backbone.tip());

    return {.converged = fk && (error <= positionTolerance),
            .positionError = error,
            .iterations = outcome.iterations,
            .lastBVPStatus = fk.status,
            .q = m_q};
}

std::expected<Mat<3UL, NUM_JOINTS>, KinematicsError> CTR::kinematicJacobian() const
{
    if (!m_solved)
        return std::unexpected(KinematicsError::NotSolved);

    const Mat<3UL, NUM_JOINTS> J = detail::kinematicJacobian({.tubes = m_tubes, .load = m_load, .settings = m_settings},
                                                             m_q, m_backbone.shootingVector());
    if (!blaze::isfinite(J))
        return std::unexpected(KinematicsError::NumericalError);
    return J;
}

std::optional<Vec3> CTR::tipPosition() const
{
    if (!m_solved)
        return std::nullopt;
    return m_backbone.tip();
}

// ─── Modifiers ────────────────────────────────────────────────────────────────

void CTR::setConfiguration(const JointConfig &q) noexcept
{
    m_q = q;
    m_solved = false;
}

void CTR::setDistalLoad(const DistalLoad &load) noexcept
{
    m_load = load;
    m_solved = false;
}

void CTR::setSolverSettings(const SolverSettings &settings)
{
    validateSettings(settings);
    m_settings = settings;
    m_solved = false;
}

void CTR::setTube(std::size_t index, const Tube &tube)
{
    if (index >= NUM_TUBES)
        throw std::out_of_range("ctr::CTR::setTube: tube index out of range");

    TubeSet candidate = m_tubes;
    candidate[index] = tube;
    validateNesting(candidate);

    m_tubes = std::move(candidate);
    m_solved = false;
    // The shooting vector is scaled by the innermost tube's stiffness and
    // depends on every tube: an old warm start is meaningless now.
    resetWarmStart();
}

} // namespace ctr
