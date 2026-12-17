/**
 * @file CartesianPIC3DAlgorithm.h
 * @brief CartesianPIC3D space-charge algorithm.
 */

#ifndef OPALX_SPACE_CHARGE_CARTESIAN_PIC3D_ALGORITHM_H
#define OPALX_SPACE_CHARGE_CARTESIAN_PIC3D_ALGORITHM_H

#include "PartBunch/ParticleContainer.hpp"
#include "SpaceCharge/CartesianPIC3D/CartesianDomainUpdater.h"
#include "SpaceCharge/CartesianPIC3D/CartesianPIC3DFieldStorage.h"
#include "SpaceCharge/CartesianPIC3D/ParticleBinTraversal.h"
#include "SpaceCharge/CartesianPIC3D/ParticleMeshFieldTransfer.h"
#include "SpaceCharge/CartesianPIC3D/RelativisticFieldComposer.h"
#include "SpaceCharge/Poisson/P3MAdapters.h"
#include "SpaceCharge/Poisson/PoissonSolver.h"
#include "SpaceCharge/SpaceChargeAlgorithm.h"
#include "SpaceCharge/SpaceChargeConfig.h"

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

class DataSink;
class BunchStateHandler;

namespace opalx::spacecharge {

    /**
     * @brief Orchestrates CartesianPIC3D field solves.
     *
     * The first particle container is the primary. CartesianPIC3D computes self-fields only for it;
     * other containers retain E/B and are included in reference-layout updates.
     *
     * R/P/E/B enter and return in tracker axes. A nontrivial solve transforms the primary into beam
     * axes, updates the mesh and layout, deposits charge, solves, gathers fields, and transforms
     * back. Empty and single-particle primaries skip the field solve. Fixed-domain mode retains the
     * beam-frame mesh and migrates only the primary for @c BeamBeam reuse.
     *
     * A SelfFieldRequest of the step may add the mirror of the primary about a plane as a second
     * shifted-Green solve per energy bin (binned solves with a shifted-Green backend only, and
     * not together with an active Dirichlet plane), and may leave the primary's E and B zero.
     *
     * Particle containers, the data sink, and bunch state are borrowed. Field storage, the Poisson
     * solver, and orchestration helpers are owned.
     */
    class CartesianPIC3DAlgorithm final : public SpaceChargeAlgorithm {
    public:
        using ParticleContainer             = ::ParticleContainer<double, 3>;
        using FieldStorage                  = CartesianPIC3DFieldStorage<double, 3>;
        using ParticleBinTraversalType      = ParticleBinTraversal;
        using ParticleBinType               = ParticleBin;
        using ParticleMeshTransfer          = ParticleMeshFieldTransfer;
        using RelativisticFieldComposerType = RelativisticFieldComposer;

        CartesianPIC3DAlgorithm(
                CartesianPIC3DConfig config, std::span<ParticleContainer* const> particles,
                std::unique_ptr<FieldStorage> fieldStorage, DataSink* dataSink,
                std::shared_ptr<const BunchStateHandler> bunchState);

        [[nodiscard]] SpaceChargeSolveResult solve(const SpaceChargeSolveContext& context) override;

        [[nodiscard]] SolveFrame solveFrame() const override;

    private:
        enum class PassKind { Primary, PrimaryAndImage, Image, ShiftedImage, Mirror };

        struct SolvePlan {
            std::array<PassKind, 2> passes{};
            std::size_t passCount = 0;
            DirichletPlaneConfig activeDirichletPlane;
            bool dirichletPlaneExpired = false;
            double mirrorPlaneZ     = 0.0;  ///< Mirror plane of PassKind::Mirror, solve frame [m].
            double mirrorChargeSign = 1.0;
            bool sourceReceives     = true;
        };

        struct PassProperties {
            ParticleMeshTransfer::DepositKind depositKind =
                    ParticleMeshTransfer::DepositKind::Primary;
            ParticleMeshTransfer::ImagePolicy imagePolicy{};
            bool shiftedGreen = false;
            /// Plane the shifted-Green field is reflected about, in the solve frame [m].
            double shiftedGreenPlaneZ        = 0.0;
            bool suppressFieldDump           = false;
            double magneticSign              = 1.0;
            FieldSourceRule sourceRule       = FieldSourceRule::Direct;
            double mirrorChargeSign          = -1.0;
            bool reverseLongitudinalMomentum = false;  ///< Compose with (px, py, -pz) of the bin.
            bool dumpDirichletPlaneAfter     = false;
            const char* label                = "primary";
        };

        struct BinStatsRow final {
            long long binNumber;
            unsigned long long particleCount;
            double gamma;
        };

        /// @throws OpalException if the request asks for a mirror this solve cannot add, or one
        ///         whose charge sign is not +1 or -1, or for witnesses validateWitnesses() rejects.
        [[nodiscard]] SolvePlan makeSolvePlan(const SpaceChargeStepState& stepState) const;
        /**
         * @throws OpalException if a witness index names the source or no container, if a P3M
         *         backend would leave witnesses without the short-range field, or if the witness
         *         region has axes that are not orthonormal or negative half extents.
         */
        void validateWitnesses(const SelfFieldRequest& request) const;
        /// z [m] in @p solveFrame of the lab point @p pointLab, taken through the primary's
        /// reference frame.
        [[nodiscard]] double planeZInSolveFrame(
                const ippl::Vector<double, 3>& pointLab, const ParticleFrame& solveFrame) const;
        [[nodiscard]] static PassProperties passProperties(
                PassKind pass, const SolvePlan& plan, bool binned);
        void solveInBeamFrame(
                const SpaceChargeSolveContext& context, const SolvePlan& plan,
                SpaceChargeSolveResult& result);
        void solveWholeBunch(
                const SpaceChargeSolveContext& context, const SolvePlan& plan,
                SpaceChargeSolveResult& result);
        void solveBinned(
                const SpaceChargeSolveContext& context, const SolvePlan& plan,
                SpaceChargeSolveResult& result);
        void solvePass(
                const SpaceChargeSolveContext& context, const SolvePlan& plan,
                const ParticleBinType* unit, PassKind pass, SpaceChargeSolveResult& result);
        void depositChargeForBin(
                const SpaceChargeSolveContext& context, const ParticleBinType& unit,
                const PassProperties& pass);
        void dumpBinSnapshot(
                const SpaceChargeSolveContext& context, const BinConfigurationSnapshot& snapshot,
                bool beforeMerge) const;
        void dumpDirichletPlaneDiagnosticsIfRequested(
                const SpaceChargeSolveContext& context, const std::string& solveTag, double planeZ);
        void printBinStatsTable() const;

        CartesianPIC3DConfig config_m;
        ParticleContainer* primary_m = nullptr;
        std::vector<ParticleContainer*> particles_m;  ///< All containers; [0] is the primary.
        std::shared_ptr<const BunchStateHandler> bunchState_m;
        std::unique_ptr<FieldStorage> fieldStorage_m;
        std::unique_ptr<PoissonSolver> poissonSolver_m;
        std::optional<P3MShortRangeInteraction> shortRangeInteraction_m;
        DataSink* dataSink_m = nullptr;
        std::unique_ptr<ParticleBinTraversalType> particleBinTraversal_m;
        CartesianDomainUpdater domainUpdater_m;
        ParticleMeshTransfer particleMeshTransfer_m;
        RelativisticFieldComposerType relativisticFieldComposer_m;
        std::vector<BinStatsRow> binStats_m;
        bool warnedPlaneDumpParallelUnsupported_m = false;
        bool warnedRestFrameP3MResolution_m       = false;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_CARTESIAN_PIC3D_ALGORITHM_H
