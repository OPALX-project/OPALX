/**
 * @file AxisymmetricRZAlgorithm.h
 * @brief Tracker interface for annular space charge.
 */

#ifndef OPALX_AXISYMMETRIC_RZ_ALGORITHM_H
#define OPALX_AXISYMMETRIC_RZ_ALGORITHM_H

#include "PartBunch/ParticleContainer.hpp"
#include "SpaceCharge/AxisymmetricRZ/AnnularPoissonSolver.h"
#include "SpaceCharge/SpaceChargeAlgorithm.h"
#include "SpaceCharge/SpaceChargeConfig.h"

#include <array>
#include <optional>
#include <vector>

namespace opalx::spacecharge {

    /**
     * @brief Compute axisymmetric self-fields for one particle container in a straight beamline.
     *
     * The solve frame fixes the cylindrical axis at its local \f$x=y=0\f$ and places an optional
     * conducting plane normal to that axis. The tracker continues to transport each particle in
     * three dimensions. See \ref axisymmetric_rz_solver for the discretization and field model.
     *
     * Each MPI rank deposits its local particles onto the full source grid, solves only its
     * longitudinal target slab, and receives the assembled field grid for local particle
     * interpolation. The tracker owns particle storage and rank assignment.
     */
    class AxisymmetricRZAlgorithm final : public SpaceChargeAlgorithm {
    public:
        /**
         * @brief Allocate the annular grid buffers and establish longitudinal target ownership.
         * @param config Validated solver settings shared by all ranks in the IPPL communicator.
         * @param particles Borrowed local container of the tracked bunch, with storage valid for
         * the solver's lifetime.
         * @pre IPPL and Kokkos are initialized.
         * @throws OpalException If the grid has fewer longitudinal cells than MPI ranks or its
         * packed field grid exceeds the MPI count range.
         */
        AxisymmetricRZAlgorithm(
                AxisymmetricRZConfig config, ParticleContainer<double, 3>& particles);

        /**
         * @brief Update the participating container's electric and magnetic self-fields.
         *
         * Reads tracker-frame positions [m], normalized mechanical momenta \f$\mathbf p/(mc)\f$,
         * and signed macroparticle charges [C] from the shared scalar or per-particle attribute.
         * During an emitting step with positive duration, each effective charge is the
         * macroparticle charge multiplied by its fraction of the step. The boost uses the absolute
         * effective charges as weights, while deposition retains the charge signs. Only E [V/m]
         * and B [T] are written, as physical lab-frame fields expressed in tracker axes.
         *
         * An inactive container is skipped. Marked-invalid particles are excluded from the
         * mesh bounds, boost and deposition, and receive zero fields on an active call.
         * Particles with a zero step weight are also excluded from the bounds, boost and
         * deposition but remain field targets. If the global sum of absolute effective charge
         * is zero, the active call clears E and B and skips the solve.
         *
         * @param context Activity, emission state, step and spatial transform to the beamline
         * axes. The spatial transform and the longitudinal Lorentz boost serve separate roles.
         * @pre The activity span contains one entry. Activity and step state agree on all ranks,
         * including ranks that own no local particles.
         * @return One backend solve after a fresh field calculation. A reuse hit gathers
         * fields and reports zero backend solves.
         * @note The final gather runs in Kokkos's default execution space. Synchronize before
         * accessing its field output directly on the host.
         */
        [[nodiscard]] SpaceChargeSolveResult solve(const SpaceChargeSolveContext& context) override;

    private:
        struct Mesh {
            double dr;
            double dz;
            double lowerZ;
            std::optional<double> cathodeZ;
        };

        struct BunchShape {
            double centerZ;
            double rmsR;
            double rmsZ;
            double signedCharge;
            double population;
        };

        static constexpr std::size_t profileRadialCells = 4;
        static constexpr std::size_t profileAxialCells  = 8;
        using ChargeProfile = std::array<double, profileRadialCells * profileAxialCells>;

        /// Reference data for the last full solve and the most recent successful reuse.
        struct ReuseAnchor {
            Mesh mesh;
            BunchShape shape;
            ChargeProfile profile;
            double gamma;
            double solveTime;
            double lastTime;
            std::size_t lastStep;
            std::size_t reuses = 0;
        };

        BunchShape measureBunch(RigidTransform frame, double absCharge, double zOrigin) const;
        ChargeProfile chargeProfile(RigidTransform frame, const Mesh& mesh, double absCharge);
        bool tryReuse(
                const SpaceChargeStepState& step, RigidTransform frame, const BunchShape& shape,
                double absCharge, double gamma, double meanPz, double maxR, double minZ,
                double maxZ);
        void gather(
                RigidTransform frame, const Mesh& mesh, double radialScale = 1.0,
                double axialScale = 1.0, std::optional<double> betaOverC = std::nullopt);

        AxisymmetricRZConfig config_m;
        ParticleContainer<double, 3>& particles_m;
        AnnularPoissonSolver poisson_m;
        std::optional<ReuseAnchor> reuseAnchor_m;
        Kokkos::View<double*> profile_m;
        Kokkos::View<double*>::host_mirror_type hostProfile_m;

        std::size_t firstLocalSlice_m = 0;   ///< First owned global target index in z.
        std::size_t pastLocalSlice_m  = 0;   ///< Exclusive end of the owned target slab.
        std::vector<int> fieldCounts_m;      ///< Packed field component counts per rank.
        std::vector<int> fieldOffsets_m;     ///< Packed offsets into the replicated field grid.
        Kokkos::View<double*> cellCharge_m;  ///< Full source grid of signed charge per cell [C].
        Kokkos::View<double*> labFields_m;   ///< Replicated lab fields for local Kokkos gather.
        /// Host staging for MPI collectives on the default-space grids.
        Kokkos::View<double*>::host_mirror_type hostCharge_m;
        Kokkos::View<double*>::host_mirror_type hostFields_m;
        std::vector<double> localFields_m;  ///< Host send buffer for the owned target slab.
    };

}  // namespace opalx::spacecharge

#endif
