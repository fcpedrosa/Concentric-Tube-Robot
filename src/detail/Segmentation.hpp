#pragma once

/**
 * @file Segmentation.hpp
 * @brief Piecewise-constant decomposition of the backbone into segments (private).
 * @ingroup internal
 */

#include "ctr/Tube.hpp"
#include "ctr/Types.hpp"
#include "ctr/export.hpp"

#include <array>
#include <span>

namespace ctr::detail
{

/// @addtogroup internal
/// @{

/// Maximum number of transition points: the base, plus a curved-section start
/// and a distal end per tube.
inline constexpr std::size_t kMaxTransitions = 2UL * NUM_TUBES + 1UL;

/// Maximum number of backbone segments.
inline constexpr std::size_t kMaxSegments = kMaxTransitions - 1UL;

/// Two transition points closer than this are merged into one [m].
inline constexpr double kTransitionMergeTol = 1.0e-7;

/**
 * @brief Material and pre-curvature of every tube over one backbone segment.
 *
 * Entry i is tube i (innermost first). All entries of a tube are zero where it
 * is absent (beyond its distal end), and its pre-curvature is zero over its
 * straight section.
 */
struct SegmentProperties
{
    Vec3 EI{};             ///< Bending stiffness of each tube [N·m²].
    Vec3 GJ{};             ///< Torsional stiffness of each tube [N·m²].
    Vec3 precurvatureX{};  ///< Pre-curvature u*ₓ of each tube [1/m].
    Vec3 precurvatureY{};  ///< Pre-curvature u*ᵧ of each tube [1/m].
};

/**
 * @brief The backbone split into segments of constant material and pre-curvature.
 *
 * The boundaries ("transition points") are the arc lengths where a tube's
 * curved section starts or where a tube ends, for a given β. Within a segment
 * the Cosserat ODE has constant coefficients, so the integrator handles one
 * segment at a time.
 *
 * Immutable and allocation-free: everything lives in fixed-capacity arrays,
 * so recomputing a segmentation for a perturbed β (as the Jacobians do) is
 * cheap.
 */
class CTR_EXPORT Segmentation
{
  public:
    /**
     * @brief Computes the segmentation of a tube set at a given translation.
     *
     * Transition points are clamped to s ≥ 0, because a tube (or its curved
     * section) may be retracted entirely behind the base, and points closer
     * than kTransitionMergeTol are merged.
     *
     * @param tubes Tube set, innermost first.
     * @param beta  Linear actuation βᵢ [m].
     */
    Segmentation(const TubeSet &tubes, const Vec3 &beta);

    /**
     * @brief Number of segments.
     * @return At most kMaxSegments; 0 only in the degenerate case of every tube retracted behind the base.
     */
    [[nodiscard]] std::size_t size() const noexcept { return m_numPoints - 1UL; }

    /**
     * @brief Sorted transition points, from the base (0) to the tip.
     * @return size() + 1 arc lengths [m]; segment k is [points[k], points[k+1]].
     */
    [[nodiscard]] std::span<const double> transitionPoints() const noexcept
    {
        return std::span<const double>(m_points).first(m_numPoints);
    }

    /**
     * @brief Properties of one segment.
     * @param k Segment index; @pre k < size() (not checked).
     * @return Per-tube stiffness and pre-curvature over segment k.
     */
    [[nodiscard]] const SegmentProperties &segment(std::size_t k) const noexcept { return m_segments[k]; }

    /**
     * @brief Arc length at which each tube ends.
     * @return max(0, Lᵢ + βᵢ) [m], innermost first.
     */
    [[nodiscard]] const Vec3 &distalEnds() const noexcept { return m_distalEnds; }

    /**
     * @brief Arc length at which each tube's curved section begins.
     * @return max(0, distalEndᵢ − curvedLengthᵢ) [m], innermost first.
     */
    [[nodiscard]] const Vec3 &curvedSectionStarts() const noexcept { return m_curvedStarts; }

  private:
    std::array<double, kMaxTransitions> m_points{};
    std::size_t m_numPoints{0UL};
    std::array<SegmentProperties, kMaxSegments> m_segments{};
    Vec3 m_distalEnds{};
    Vec3 m_curvedStarts{};
};

/// @}

} // namespace ctr::detail
