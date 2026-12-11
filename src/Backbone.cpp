#include "ctr/Backbone.hpp"

#include <algorithm>
#include <iterator>
#include <stdexcept>

namespace ctr
{

Backbone::Backbone(std::vector<State> states, std::vector<double> arcLengths, const Vec3 &distalEnds,
                   const ShootingVector &shooting, const FKResult &result)
    : m_states(std::move(states)), m_arcLengths(std::move(arcLengths)), m_distalEnds(distalEnds),
      m_shooting(shooting), m_result(result)
{
    if (m_states.size() != m_arcLengths.size())
        throw std::invalid_argument("ctr::Backbone: states and arc lengths differ in size");
}

Vec3 Backbone::tip() const
{
    if (empty())
        throw std::logic_error("ctr::Backbone::tip: the backbone is empty");
    return blaze::subvector<StateIdx::POS_X, 3UL>(m_states.back());
}

Vec4 Backbone::tipOrientation() const
{
    if (empty())
        throw std::logic_error("ctr::Backbone::tipOrientation: the backbone is empty");
    const Vec4 h = blaze::subvector<StateIdx::QUAT_W, 4UL>(m_states.back());
    return h / blaze::norm(h);
}

Points Backbone::positions() const
{
    Points points;
    points.reserve(m_states.size());
    for (const State &y : m_states)
        points.emplace_back(blaze::subvector<StateIdx::POS_X, 3UL>(y));
    return points;
}

Points Backbone::tubeShape(std::size_t tube) const
{
    if (tube >= NUM_TUBES)
        throw std::out_of_range("ctr::Backbone::tubeShape: tube index out of range");
    if (tube == 0UL || empty())
        return positions(); // the innermost tube spans the whole backbone

    // The first sample at (or within 1e-7 m before) the tube's distal end.
    constexpr double kTol = 1.0e-7;
    const auto it = std::ranges::lower_bound(m_arcLengths, m_distalEnds[tube] - kTol);
    const auto last = std::min(static_cast<std::size_t>(std::distance(m_arcLengths.begin(), it)),
                               m_arcLengths.size() - 1UL);

    Points points;
    points.reserve(last + 1UL);
    for (std::size_t k = 0UL; k <= last; ++k)
        points.emplace_back(blaze::subvector<StateIdx::POS_X, 3UL>(m_states[k]));
    return points;
}

} // namespace ctr
