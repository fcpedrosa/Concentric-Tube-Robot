#include "detail/Segmentation.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>

namespace ctr::detail
{

Segmentation::Segmentation(const TubeSet &tubes, const Vec3 &beta)
{
    m_points[m_numPoints++] = 0.0;
    for (std::size_t i = 0UL; i < NUM_TUBES; ++i)
    {
        m_distalEnds[i] = std::max(0.0, tubes[i].length() + beta[i]);
        m_curvedStarts[i] = std::max(0.0, m_distalEnds[i] - tubes[i].curvedLength());
        m_points[m_numPoints++] = m_curvedStarts[i];
        m_points[m_numPoints++] = m_distalEnds[i];
    }

    const auto first = m_points.begin();
    const auto last = first + static_cast<std::ptrdiff_t>(m_numPoints);
    std::sort(first, last);
    const auto newLast =
        std::unique(first, last, [](double a, double b) { return std::fabs(a - b) < kTransitionMergeTol; });
    m_numPoints = static_cast<std::size_t>(std::distance(first, newLast));

    // Tube i is present over segments [0, end) and pre-curved over [curvedBegin, end).
    const auto points = transitionPoints();
    const auto indexOf = [&points](double s)
    {
        return static_cast<std::size_t>(
            std::distance(points.begin(), std::lower_bound(points.begin(), points.end(), s - kTransitionMergeTol)));
    };

    for (std::size_t i = 0UL; i < NUM_TUBES; ++i)
    {
        const std::size_t curvedBegin = indexOf(m_curvedStarts[i]);
        const std::size_t end = indexOf(m_distalEnds[i]);
        const Tube &tube = tubes[i];

        for (std::size_t k = 0UL; k < end; ++k)
        {
            m_segments[k].EI[i] = tube.bendingStiffness();
            m_segments[k].GJ[i] = tube.torsionalStiffness();
        }
        for (std::size_t k = curvedBegin; k < end; ++k)
        {
            m_segments[k].precurvatureX[i] = tube.precurvature()[0UL];
            m_segments[k].precurvatureY[i] = tube.precurvature()[1UL];
        }
    }
}

} // namespace ctr::detail
