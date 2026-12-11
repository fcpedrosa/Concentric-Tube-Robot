#include "detail/TelescopicLimits.hpp"

#include <algorithm>

namespace ctr::detail
{

TelescopicLimits::TelescopicLimits(const TubeSet &tubes, double clearance)
{
    std::size_t f = 0UL;
    for (std::size_t i = 0UL; i < NUM_TUBES; ++i)
    {
        Vec3 a{}; // −βᵢ ≤ lsᵢ
        a[i] = -1.0;
        m_faces[f++] = {.a = a, .c = tubes[i].straightLength()};
    }
    for (std::size_t i = 0UL; i + 1UL < NUM_TUBES; ++i)
    {
        Vec3 a{}; // βᵢ − βᵢ₊₁ ≤ −clearance
        a[i] = 1.0;
        a[i + 1UL] = -1.0;
        m_faces[f++] = {.a = a, .c = -clearance};
    }
    for (std::size_t i = 0UL; i < NUM_TUBES; ++i)
        for (std::size_t j = i + 1UL; j < NUM_TUBES; ++j)
        {
            Vec3 a{}; // βⱼ − βᵢ ≤ Lᵢ − Lⱼ
            a[j] = 1.0;
            a[i] = -1.0;
            m_faces[f++] = {.a = a, .c = tubes[i].length() - tubes[j].length()};
        }
}

bool TelescopicLimits::contains(const Vec3 &beta, double slack) const noexcept
{
    return std::ranges::all_of(m_faces, [&](const Halfspace &h) { return blaze::dot(h.a, beta) <= h.c + slack; });
}

Vec3 TelescopicLimits::projectStep(const Vec3 &beta, Vec3 step) const noexcept
{
    // Slack below which a face counts as active. A nanometre is far below any
    // physically meaningful gap but comfortably above the rounding noise left
    // by the τ-clip that puts the iterate on the face in the first place.
    constexpr double kActive = 1.0e-9; // [m]
    for (std::size_t sweep = 0UL; sweep < 3UL; ++sweep)
        for (const auto &[a, c] : m_faces)
        {
            const double advance = blaze::dot(a, step);
            if ((c - blaze::dot(a, beta) <= kActive) && (advance > 0.0))
                step -= (advance / blaze::sqrNorm(a)) * a;
        }

    double tau = 1.0;
    const double eps = 1.0e-12 * std::max(1.0, blaze::linfNorm(step));
    for (const auto &[a, c] : m_faces)
    {
        const double advance = blaze::dot(a, step);
        if (advance > eps)
            tau = std::min(tau, std::max(0.0, (c - blaze::dot(a, beta)) / advance));
    }
    return tau * step;
}

} // namespace ctr::detail
