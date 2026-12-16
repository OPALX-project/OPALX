#include <gtest/gtest.h>

#include "SpaceCharge/SpaceChargeSolver.h"
#include "Utilities/OpalException.h"

#include <cstdint>
#include <memory>
#include <stdexcept>
#include <vector>

namespace opalx::spacecharge {
    namespace {

        class RecordingAlgorithm final : public SpaceChargeAlgorithm {
        public:
            explicit RecordingAlgorithm(
                    SpaceChargeSolveResult result, bool requiresPopulation = true)
                : result_m(result), requiresPopulation_m(requiresPopulation) {}

            bool requiresEmissionPopulation() const noexcept override {
                return requiresPopulation_m;
            }

            SpaceChargeSolveResult solve(const SpaceChargeSolveContext& context) override {
                ++calls;
                activity.assign(context.trackingActive().begin(), context.trackingActive().end());
                return result_m;
            }

            SpaceChargeSolveResult result_m;
            std::size_t calls = 0;
            std::vector<std::uint8_t> activity;
            bool requiresPopulation_m;
        };

        class ThrowingAlgorithm final : public SpaceChargeAlgorithm {
        public:
            SpaceChargeSolveResult solve(const SpaceChargeSolveContext&) override {
                throw std::runtime_error("deliberate algorithm failure");
            }
        };

        TEST(SpaceChargeSolverTest, ValidatesContainerCountAndAggregatesResults) {
            auto algorithm = std::make_unique<RecordingAlgorithm>(SpaceChargeSolveResult{
                    .backendSolves = 3, .redistributions = 1, .reportedBins = 7});
            RecordingAlgorithm* observer = algorithm.get();
            SpaceChargeSolver solver(std::move(algorithm), 2);

            const std::vector<std::uint8_t> activity{1, 0};
            SpaceChargeSolveContext context(activity, {});
            solver.solveForPopulation(11, 10, [&] {
                return context;
            });
            solver.solveForPopulation(11, 10, [&] {
                return context;
            });

            EXPECT_EQ(observer->calls, 2u);
            EXPECT_EQ(observer->activity, activity);
            EXPECT_EQ(solver.backendSolveCount(), 6u);
            EXPECT_EQ(solver.redistributionCount(), 2u);
            EXPECT_EQ(solver.reportedBinCount(), 7);

            const std::vector<std::uint8_t> wrongActivity{1};
            SpaceChargeSolveContext wrongContext(wrongActivity, {});
            EXPECT_THROW(
                    solver.solveForPopulation(
                            11, 10,
                            [&] {
                                return wrongContext;
                            }),
                    OpalException);
            EXPECT_EQ(observer->calls, 2u);
        }

        TEST(SpaceChargeSolverTest, RejectsInvalidConstruction) {
            EXPECT_THROW(SpaceChargeSolver(nullptr, 1), OpalException);
            EXPECT_THROW(
                    SpaceChargeSolver(
                            std::make_unique<RecordingAlgorithm>(SpaceChargeSolveResult{}), 0),
                    OpalException);
        }

        TEST(SpaceChargeSolverTest, EmissionGateDoesNotPrepareContextOrDispatchTooEarly) {
            auto algorithm       = std::make_unique<RecordingAlgorithm>(SpaceChargeSolveResult{});
            const auto* observer = algorithm.get();
            SpaceChargeSolver solver(std::move(algorithm), 1);
            const std::vector<std::uint8_t> activity{1};
            unsigned preparations = 0;
            const auto prepare    = [&] {
                ++preparations;
                return SpaceChargeSolveContext(activity, {});
            };
            EXPECT_FALSE(solver.solveForPopulation(0, 10, prepare));
            EXPECT_FALSE(solver.solveForPopulation(10, 10, prepare));
            EXPECT_EQ(preparations, 0u);
            EXPECT_EQ(observer->calls, 0u);
            EXPECT_TRUE(solver.solveForPopulation(11, 10, prepare));
            EXPECT_EQ(preparations, 1u);
            EXPECT_EQ(observer->calls, 1u);
        }

        TEST(SpaceChargeSolverTest, PropagatesAlgorithmFailures) {
            SpaceChargeSolver solver(std::make_unique<ThrowingAlgorithm>(), 1);
            const std::vector<std::uint8_t> activity{1};
            SpaceChargeSolveContext context(activity, {});
            EXPECT_THROW(
                    solver.solveForPopulation(
                            11, 10,
                            [&] {
                                return context;
                            }),
                    std::runtime_error);
            EXPECT_EQ(solver.backendSolveCount(), 0u);
        }

        TEST(SpaceChargeSolverTest, OptionalHookRunsAfterGateAndFallsBackExactlyOnce) {
            auto algorithm       = std::make_unique<RecordingAlgorithm>(SpaceChargeSolveResult{
                          .backendSolves = 2, .redistributions = 1, .reportedBins = 3});
            const auto* observer = algorithm.get();
            SpaceChargeSolver solver(std::move(algorithm), 1);
            const std::vector<std::uint8_t> activity{1};
            unsigned preparations = 0, hooks = 0;
            const auto prepare = [&] {
                ++preparations;
                return SpaceChargeSolveContext(activity, {});
            };
            const auto handle = [&](const SpaceChargeSolveContext& context) {
                EXPECT_EQ(preparations, 1u);
                EXPECT_EQ(observer->calls, 0u);
                EXPECT_EQ(context.trackingActive().data(), activity.data());
                ++hooks;
                return false;
            };
            EXPECT_FALSE(solver.solveForPopulation(10, 10, prepare, handle));
            EXPECT_EQ(preparations, 0u);
            EXPECT_EQ(hooks, 0u);
            EXPECT_TRUE(solver.solveForPopulation(11, 10, prepare, handle));
            EXPECT_EQ(hooks, 1u);
            EXPECT_EQ(observer->calls, 1u);
            EXPECT_EQ(solver.backendSolveCount(), 2u);
            EXPECT_EQ(solver.redistributionCount(), 1u);
            EXPECT_EQ(solver.reportedBinCount(), 3);
        }

        TEST(SpaceChargeSolverTest, HandledStepDoesNotInventBackendWork) {
            auto algorithm       = std::make_unique<RecordingAlgorithm>(SpaceChargeSolveResult{});
            const auto* observer = algorithm.get();
            SpaceChargeSolver solver(std::move(algorithm), 1);
            const std::vector<std::uint8_t> activity{1};
            EXPECT_TRUE(solver.solveForPopulation(
                    11, 10,
                    [&] {
                        return SpaceChargeSolveContext(activity, {});
                    },
                    [](const SpaceChargeSolveContext&) {
                        return true;
                    }));
            EXPECT_EQ(observer->calls, 0u);
            EXPECT_EQ(solver.backendSolveCount(), 0u);
            EXPECT_EQ(solver.redistributionCount(), 0u);
        }

        TEST(SpaceChargeSolverTest, InteractionOwnedSolvesCountWithoutExtraDefaultSolve) {
            auto algorithm       = std::make_unique<RecordingAlgorithm>(SpaceChargeSolveResult{
                          .backendSolves = 1, .redistributions = 2, .reportedBins = 4});
            const auto* observer = algorithm.get();
            SpaceChargeSolver solver(std::move(algorithm), 1);
            const std::vector<std::uint8_t> activity{1};
            unsigned hooks = 0;
            EXPECT_TRUE(solver.solveForPopulation(
                    11, 10,
                    [&] {
                        return SpaceChargeSolveContext(activity, {});
                    },
                    [&](const SpaceChargeSolveContext& context) {
                        ++hooks;
                        solver.solve(context);
                        solver.solve(context);
                        return true;
                    }));
            EXPECT_EQ(hooks, 1u);
            EXPECT_EQ(observer->calls, 2u);
            EXPECT_EQ(solver.backendSolveCount(), 2u);
            EXPECT_EQ(solver.redistributionCount(), 4u);
            EXPECT_EQ(solver.reportedBinCount(), 4);
        }

        TEST(SpaceChargeSolverTest, AnalyticPopulationBypassIsPreservedWithAndWithoutHook) {
            auto algorithm = std::make_unique<RecordingAlgorithm>(SpaceChargeSolveResult{}, false);
            const auto* observer = algorithm.get();
            SpaceChargeSolver solver(std::move(algorithm), 1);
            const std::vector<std::uint8_t> activity{1};
            const auto prepare = [&] {
                return SpaceChargeSolveContext(activity, {});
            };
            EXPECT_TRUE(solver.solveForPopulation(0, 10, prepare));
            unsigned hooks = 0;
            EXPECT_TRUE(
                    solver.solveForPopulation(0, 10, prepare, [&](const SpaceChargeSolveContext&) {
                        ++hooks;
                        return false;
                    }));
            EXPECT_EQ(hooks, 1u);
            EXPECT_EQ(observer->calls, 2u);
        }

        TEST(SpaceChargeSolverTest, InvalidContextIsRejectedBeforeOptionalHook) {
            auto algorithm       = std::make_unique<RecordingAlgorithm>(SpaceChargeSolveResult{});
            const auto* observer = algorithm.get();
            SpaceChargeSolver solver(std::move(algorithm), 2);
            const std::vector<std::uint8_t> activity{1};
            unsigned hooks = 0;
            EXPECT_THROW(
                    solver.solveForPopulation(
                            11, 10,
                            [&] {
                                return SpaceChargeSolveContext(activity, {});
                            },
                            [&](const SpaceChargeSolveContext&) {
                                ++hooks;
                                return true;
                            }),
                    OpalException);
            EXPECT_EQ(hooks, 0u);
            EXPECT_EQ(observer->calls, 0u);
        }

        TEST(SpaceChargeSolverTest, HookFailureDoesNotTriggerFallbackOrCounters) {
            auto algorithm       = std::make_unique<RecordingAlgorithm>(SpaceChargeSolveResult{});
            const auto* observer = algorithm.get();
            SpaceChargeSolver solver(std::move(algorithm), 1);
            const std::vector<std::uint8_t> activity{1};
            EXPECT_THROW(
                    solver.solveForPopulation(
                            11, 10,
                            [&] {
                                return SpaceChargeSolveContext(activity, {});
                            },
                            [](const SpaceChargeSolveContext&) -> bool {
                                throw std::runtime_error("deliberate hook failure");
                            }),
                    std::runtime_error);
            EXPECT_EQ(observer->calls, 0u);
            EXPECT_EQ(solver.backendSolveCount(), 0u);
        }

    }  // namespace
}  // namespace opalx::spacecharge
