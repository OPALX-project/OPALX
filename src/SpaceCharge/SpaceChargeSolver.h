/**
 * @file SpaceChargeSolver.h
 * @brief Owns one configured algorithm and aggregates completed work.
 */

#ifndef OPALX_SPACE_CHARGE_SOLVER_H
#define OPALX_SPACE_CHARGE_SOLVER_H

#include "SpaceCharge/BeamBeamFieldServices.h"
#include "SpaceCharge/SpaceChargeAlgorithm.h"
#include "Utilities/OpalException.h"

#include <cstddef>
#include <memory>
#include <utility>

namespace opalx::spacecharge {

    /** @brief Stable tracker-facing entry point for all space-charge algorithms. */
    class SpaceChargeSolver {
    public:
        SpaceChargeSolver(
                std::unique_ptr<SpaceChargeAlgorithm> algorithm, std::size_t particleContainerCount)
            : algorithm_m(std::move(algorithm)), particleContainerCount_m(particleContainerCount) {
            if (algorithm_m == nullptr) {
                throw OpalException(
                        "SpaceChargeSolver::SpaceChargeSolver",
                        "The space-charge algorithm is null.");
            }
            if (particleContainerCount_m == 0) {
                throw OpalException(
                        "SpaceChargeSolver::SpaceChargeSolver",
                        "Space charge requires at least one particle container.");
            }
        }

        SpaceChargeSolver(const SpaceChargeSolver&)            = delete;
        SpaceChargeSolver& operator=(const SpaceChargeSolver&) = delete;
        SpaceChargeSolver(SpaceChargeSolver&&)                 = delete;
        SpaceChargeSolver& operator=(SpaceChargeSolver&&)      = delete;

        /** Dispatch one population-ready step, preparing context only when needed.
         * MINBINEMITTED delays ordinary emission/PIC solvers. Instantaneous
         * analytic solvers bypass it and enforce their own covariance requirements.
         * @return False only when the emission-population gate delayed the solve.
         */
        template <class PrepareContext>
        bool solveForPopulation(
                std::size_t population, std::size_t minimumEmitted, PrepareContext&& prepare) {
            return solveForPopulation(
                    population, minimumEmitted, std::forward<PrepareContext>(prepare),
                    [](const SpaceChargeSolveContext&) {
                        return false;
                    });
        }

        /**
         * @brief Offer a population-ready context to an optional collective interaction.
         *
         * The population gate is identical to the ordinary overload, including the
         * instantaneous analytic-solver bypass. Only after passing it is @p prepare
         * called, followed by context validation and @p handle. Returning false from
         * handle dispatches the ordinary algorithm exactly once; true means the
         * interaction handled this step, so there is no additional default solve.
         * An interaction may call solve() for each required prepared solve; only
         * those completed backend calls contribute to solver counters. Exceptions
         * propagate without a fallback solve. Context and activity storage must
         * remain valid throughout handle; neither callback may retain the context.
         * No MPI communication or device synchronization is added by this hook.
         * @return False only when the emission-population gate delayed the step.
         */
        template <class PrepareContext, class HandleContext>
        bool solveForPopulation(
                std::size_t population, std::size_t minimumEmitted, PrepareContext&& prepare,
                HandleContext&& handle) {
            if (population <= minimumEmitted && algorithm_m->requiresEmissionPopulation())
                return false;
            const auto context = std::forward<PrepareContext>(prepare)();
            validateContext(context);
            if (!std::forward<HandleContext>(handle)(context)) dispatchValidated(context);
            return true;
        }

        /** @brief Execute an interaction-owned solve after its population gate.
         * The caller supplies a prepared context; the optional hook is not re-entered.
         * This also supports an interaction re-solving after new witness emission.
         */
        void solve(const SpaceChargeSolveContext& context) {
            validateContext(context);
            dispatchValidated(context);
        }

        [[nodiscard]] int reportedBinCount() const { return reportedBinCount_m; }
        [[nodiscard]] std::size_t backendSolveCount() const { return backendSolveCount_m; }
        [[nodiscard]] std::size_t redistributionCount() const { return redistributionCount_m; }

        /** @brief Borrow Cartesian field services, rejecting incompatible algorithms. */
        [[nodiscard]] BeamBeamFieldServices& beamBeamFields() {
            auto* services = algorithm_m->beamBeamFields();
            if (services == nullptr) {
                throw OpalException(
                        "SpaceChargeSolver::beamBeamFields",
                        "BeamBeam requires the CartesianPIC3D algorithm.");
            }
            return *services;
        }

    private:
        void validateContext(const SpaceChargeSolveContext& context) const {
            if (context.trackingActive().size() != particleContainerCount_m) {
                throw OpalException(
                        "SpaceChargeSolver::solve",
                        "The container activity set does not match solver construction.");
            }
        }

        void dispatchValidated(const SpaceChargeSolveContext& context) {
            const SpaceChargeSolveResult result = algorithm_m->solve(context);
            backendSolveCount_m += result.backendSolves;
            redistributionCount_m += result.redistributions;
            reportedBinCount_m = result.reportedBins;
        }

        std::unique_ptr<SpaceChargeAlgorithm> algorithm_m;
        std::size_t particleContainerCount_m = 0;
        std::size_t backendSolveCount_m      = 0;
        std::size_t redistributionCount_m    = 0;
        int reportedBinCount_m               = 1;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_SOLVER_H
