/**
 * @file SpaceChargeSolver.h
 * @brief Owns one configured algorithm and aggregates completed work.
 */

#ifndef OPALX_SPACE_CHARGE_SOLVER_H
#define OPALX_SPACE_CHARGE_SOLVER_H

#include "PartBunch/PartBunchFwd.h"
#include "SpaceCharge/SpaceChargeAlgorithm.h"
#include "Utilities/OpalException.h"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <vector>

namespace opalx::spacecharge {

    /** @brief Stable tracker-facing entry point for all space-charge algorithms. */
    class SpaceChargeSolver {
    public:
        /// @param solveOnlyOnRequest Solve only in steps with a self-field request
        ///        (CartesianPIC3DConfig::solveOnlyOnRequest).
        SpaceChargeSolver(
                std::unique_ptr<SpaceChargeAlgorithm> algorithm, std::size_t particleContainerCount,
                bool solveOnlyOnRequest = false)
            : algorithm_m(std::move(algorithm)),
              particleContainerCount_m(particleContainerCount),
              solveOnlyOnRequest_m(solveOnlyOnRequest),
              containerActivity_m(particleContainerCount, 0) {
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

        /** @brief Validate per-container activity and dispatch one tracker step. */
        void solve(const SpaceChargeSolveContext& context) {
            if (context.trackingActive().size() != particleContainerCount_m) {
                throw OpalException(
                        "SpaceChargeSolver::solve",
                        "The container activity set does not match solver construction.");
            }

            witnessFieldsReady_m                = false;
            const SpaceChargeSolveResult result = algorithm_m->solve(context);
            backendSolveCount_m += result.backendSolves;
            redistributionCount_m += result.redistributions;
            reportedBinCount_m   = result.reportedBins;
            witnessFieldsReady_m = result.witnessFieldsReady;
        }

        /**
         * @brief The space-charge solve of one tracker step for @p bunch, the bunch whose
         *        containers the algorithm borrows. Collective.
         *
         * Skips the step while the bunch holds at most @p minBinEmitted particles, and, if the
         * solver solves only on request, a step without @p request, before any moment or frame
         * work; a skipped step leaves E and B as they are. Otherwise it builds the solve frame
         * the algorithm requests from the primary container's moments (makeSolveFrame()), the
         * container activity and the step state, and calls solve().
         * The particles are in their reference frame on entry and again on return.
         * @param emissionProgress Called once per solve, after the solve frame is built; it may
         *        reduce over the ranks.
         * @param request Sources and receivers added to this step's solve; std::nullopt for
         *        ordinary space charge.
         * @return Whether solve() ran, that is, the step was not skipped.
         */
        bool solveStep(
                const PartBunch_t& bunch, int minBinEmitted,
                const std::function<EmissionProgress()>& emissionProgress,
                std::optional<SelfFieldRequest> request);

        /**
         * @brief Replace E and B of the witness containers of this step's request with the
         *        field of this step's solve. Collective.
         *
         * Acts only if the last solveStep() (or solve()) solved a request that named witnesses.
         * A step that MINBINEMITTED skipped, a step without witnesses, and a step whose source
         * held at most one particle leave the witness fields as they are. The activity of the
         * containers is read from @p bunch now, so a container that emission switched on after
         * the solve receives the field too. The particles are in their reference frame on entry
         * and again on return.
         */
        void gatherOntoWitnesses(const PartBunch_t& bunch);

        /// Whether gatherOntoWitnesses() would act now.
        [[nodiscard]] bool witnessFieldsReady() const { return witnessFieldsReady_m; }

        [[nodiscard]] SolveFrame solveFrame() const { return algorithm_m->solveFrame(); }

        [[nodiscard]] int reportedBinCount() const { return reportedBinCount_m; }
        [[nodiscard]] std::size_t backendSolveCount() const { return backendSolveCount_m; }
        [[nodiscard]] std::size_t redistributionCount() const { return redistributionCount_m; }

    private:
        /// The solve frame @p request from the primary container's moments. Collective unless
        /// @p request is the reference frame.
        [[nodiscard]] ParticleFrame stepSolveFrame(
                const PartBunch_t& bunch, SolveFrame request) const;

        std::unique_ptr<SpaceChargeAlgorithm> algorithm_m;
        std::size_t particleContainerCount_m = 0;
        bool solveOnlyOnRequest_m            = false;
        /// Per container: 1 if it takes part in the solve of the current step.
        std::vector<std::uint8_t> containerActivity_m;
        std::size_t backendSolveCount_m   = 0;
        std::size_t redistributionCount_m = 0;
        int reportedBinCount_m            = 1;
        /// The only record of whether gatherOntoWitnesses() may act: set by solve(), cleared
        /// when solveStep() starts, so a skipped step never hands out an older step's field.
        bool witnessFieldsReady_m = false;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_SOLVER_H
