#pragma once

// Test-only helpers on top of the reference robot.

#include "ReferenceRobot.hpp"

#include <catch2/catch_test_macros.hpp>

namespace ctr::testing
{

/// Tip of a robot that must hold a solution.
[[nodiscard]] inline Vec3 tipOf(const CTR &robot)
{
    const std::optional<Vec3> tip = robot.tipPosition();
    REQUIRE(tip.has_value());
    return *tip;
}

} // namespace ctr::testing
