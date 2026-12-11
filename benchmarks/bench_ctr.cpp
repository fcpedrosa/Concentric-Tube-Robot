// Hand-rolled benchmark harness for the CTR kinematics hot paths.
//
// Deliberately framework-free: warm-up + repeated timed runs, reporting
// min / median / p90. Build with the `bench` preset (release-native) and run
// on a quiet machine.

#include "ReferenceRobot.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

namespace
{

template <typename T> inline void doNotOptimize(const T &value)
{
    asm volatile("" : : "r,m"(value) : "memory");
}

struct Stats
{
    double min_us;
    double median_us;
    double p90_us;
};

template <typename F> Stats timeIt(F &&fn, std::size_t reps, std::size_t warmup)
{
    using clock = std::chrono::steady_clock;

    for (std::size_t i = 0; i < warmup; ++i)
        fn();

    std::vector<double> samples;
    samples.reserve(reps);
    for (std::size_t i = 0; i < reps; ++i)
    {
        const auto t0 = clock::now();
        fn();
        const auto t1 = clock::now();
        samples.push_back(std::chrono::duration<double, std::micro>(t1 - t0).count());
    }

    std::sort(samples.begin(), samples.end());
    return {samples.front(), samples[samples.size() / 2UL], samples[(samples.size() * 9UL) / 10UL]};
}

void report(const std::string &name, const Stats &s)
{
    std::printf("%-28s min %12.1f us   median %12.1f us   p90 %12.1f us\n", name.c_str(), s.min_us, s.median_us,
                s.p90_us);
}

} // namespace

int main()
{
    using namespace ctr;

    std::printf("CTR kinematics benchmarks (times in microseconds)\n");
    std::printf("--------------------------------------------------\n");

    // A configuration with torsion active.
    const JointConfig q = testing::homeWithAlpha(0.0, deg2rad(50.0), deg2rad(110.0));

    // ── FK: cold start (zero shooting vector) ────────────────────────────────
    {
        CTR robot = testing::makeReferenceRobot();
        report("actuate_cold", timeIt(
                                   [&]
                                   {
                                       const FKResult fk = robot.actuate(q, ShootingVector{});
                                       doNotOptimize(fk);
                                       doNotOptimize(robot.backbone().tip());
                                   },
                                   50UL, 5UL));
    }

    // ── FK: warm start (converged seed, 1 mm perturbation in β₁) ────────────
    {
        CTR robot = testing::makeReferenceRobot();
        std::ignore = robot.actuate(q);
        const ShootingVector seed = robot.warmStart();

        JointConfig q2 = q;
        q2.beta[0UL] += 1.0e-3;
        report("actuate_warm_1mm", timeIt(
                                       [&]
                                       {
                                           const FKResult fk = robot.actuate(q2, seed);
                                           doNotOptimize(fk);
                                       },
                                       50UL, 5UL));
    }

    // ── Kinematic Jacobian (3×6, finite differences) ─────────────────────────
    {
        CTR robot = testing::makeReferenceRobot();
        std::ignore = robot.actuate(q);
        report("kinematic_jacobian", timeIt(
                                         [&]
                                         {
                                             const auto J = robot.kinematicJacobian();
                                             doNotOptimize(J);
                                         },
                                         50UL, 5UL));
    }

    // ── IK: cold solve to a verified-reachable target ────────────────────────
    {
        CTR probe = testing::makeReferenceRobot();
        std::ignore = probe.actuate(testing::homeWithAlpha(0.0, deg2rad(60.0), deg2rad(-45.0)));
        const Vec3 target = probe.backbone().tip();

        report("ik_cold_reachable", timeIt(
                                        [&]
                                        {
                                            CTR robot = testing::makeReferenceRobot();
                                            std::ignore = robot.actuate(testing::kHomeConfig);
                                            const IKResult ik = robot.solveIK(target, 5.0e-4);
                                            doNotOptimize(ik);
                                        },
                                        10UL, 2UL));
    }

    // ── IK: worst case, unreachable target, full iteration budget ────────────
    {
        report("ik_unreachable_budget", timeIt(
                                            [&]
                                            {
                                                CTR robot = testing::makeReferenceRobot();
                                                std::ignore = robot.actuate(testing::kHomeConfig);
                                                // The historical demo target: outside the workspace.
                                                const IKResult ik =
                                                    robot.solveIK({-0.053210, 0.043606, 0.179527}, 5.0e-4);
                                                doNotOptimize(ik);
                                            },
                                            3UL, 1UL));
    }

    // ── IK: tracking 10 nearby targets (2 mm apart, warm-started) ────────────
    {
        CTR robot = testing::makeReferenceRobot();
        std::ignore = robot.actuate(testing::kHomeConfig);
        const Vec3 base = robot.backbone().tip();

        report("ik_tracking_10x2mm", timeIt(
                                         [&]
                                         {
                                             std::size_t successes = 0UL;
                                             for (std::size_t i = 1UL; i <= 10UL; ++i)
                                             {
                                                 Vec3 target = base;
                                                 target[1UL] += 2.0e-3 * static_cast<double>(i);
                                                 successes += robot.solveIK(target, 5.0e-4) ? 1UL : 0UL;
                                             }
                                             doNotOptimize(successes);
                                             std::printf("    (tracking successes: %zu/10)\n", successes);
                                         },
                                         1UL, 0UL));
    }

    return 0;
}
