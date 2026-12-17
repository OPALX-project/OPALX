/**
 * @file SpaceChargeAlgorithm.h
 * @brief Tracker-facing interface for space-charge algorithms.
 */

#ifndef OPALX_SPACE_CHARGE_ALGORITHM_H
#define OPALX_SPACE_CHARGE_ALGORITHM_H

#include "SpaceCharge/SpaceChargeSolveContext.h"

#include <cstddef>
#include <cstdint>
#include <span>

namespace opalx::spacecharge {

    /** @brief Work completed by one space-charge update. */
    struct SpaceChargeSolveResult {
        std::size_t backendSolves   = 0;  ///< Completed Poisson backend calls.
        std::size_t redistributions = 0;  ///< Completed ORB redistributions.
        int reportedBins = 1;  ///< Bin count reported to tracker diagnostics for this step.
        /// The request named witnesses and the field was solved: gatherOntoWitnesses() may run.
        bool witnessFieldsReady = false;
    };

    /** @brief Run-lifetime space-charge algorithm selected during setup. */
    class SpaceChargeAlgorithm {
    public:
        virtual ~SpaceChargeAlgorithm() = default;

        /**
         * @brief Compute one configured space-charge update.
         *
         * R (metres), normalized P (beta-gamma), E (V/m), and B (tesla) use tracker axes on entry
         * and return. A successful call replaces E/B on participating containers and preserves
         * R/P/Q/dt, apart from roundoff and particle reordering during migration. TYPE=NONE returns
         * zero self-fields.
         *
         * @note Particle migration invalidates cached device views.
         */
        [[nodiscard]] virtual SpaceChargeSolveResult solve(
                const SpaceChargeSolveContext& context) = 0;

        /**
         * @brief Frame the next solve() needs; SpaceChargeSolver::solveStep() builds it into the
         *        step state.
         *
         * solve() enters it and returns every container to its reference frame.
         */
        [[nodiscard]] virtual SolveFrame solveFrame() const = 0;

        /**
         * @brief Replace E and B of the witness containers named in the request of the last
         *        solve() with the field of that solve. Collective.
         *
         * Call only after a solve() that returned witnessFieldsReady. Containers enter and
         * return in their reference frames. The default serves no witnesses.
         * @param trackingActive Per container, nonzero if it takes part now.
         */
        virtual void gatherOntoWitnesses(std::span<const std::uint8_t> trackingActive) {
            (void)trackingActive;
        }
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_ALGORITHM_H
