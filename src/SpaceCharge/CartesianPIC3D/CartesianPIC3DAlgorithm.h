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
     * It may also name witness containers: the mesh then covers their particles inside the
     * witness region as well, and gatherOntoWitnesses() hands them the field of the solve later.
     * With a snapshot label the charge density of the primary goes to the data sink, if the sink
     * takes it (DataSink::takesChargeDensity()); otherwise it is not copied.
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

        /**
         * @brief Replace E and B of the active witnesses of the last solve with its field.
         *
         * Each witness container enters the solve frame of that solve (through the lab, so its
         * own reference frame may differ from the primary's), migrates to the field layout with
         * the mesh of that solve, gathers the composed field (all passes and bins), and returns
         * to its reference frame with E and B rotated back. Particles outside the box of the
         * mesh nodes or outside the witness region get E = B = 0; nothing is solved again.
         * Afterwards the mesh is the one solve() left, and the witnesses are migrated to it.
         * Collective.
         * @throws OpalException if the last solve() did not return witnessFieldsReady.
         */
        void gatherOntoWitnesses(std::span<const std::uint8_t> trackingActive) override;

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
            /// Keep the primary's charge density for the data sink (writeChargeSnapshot()).
            bool chargeSnapshot = false;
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

        /// What gatherOntoWitnesses() needs from the solve that prepared witness fields.
        struct WitnessGather {
            std::vector<std::size_t> witnesses;
            std::optional<OrientedBox> region;
            CoordinateSystemTrafo labToSolve;  ///< Lab into the solve frame of that solve.
            /// Solve frame into the lab, composed from the stored inverses, not inverted again.
            CoordinateSystemTrafo solveToLab;
            FieldStorage::Vector lower{0.0}, upper{0.0}, spacing{0.0}, origin{0.0};
            FieldStorage::Extents extents{};
            /// The field is in the accumulated E and B; otherwise in the backend E, with B = 0.
            bool composed = true;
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
        /// @return Whether the backend solved, so that the field storage holds this step's field.
        [[nodiscard]] bool solveInBeamFrame(
                const SpaceChargeSolveContext& context, const SolvePlan& plan,
                SpaceChargeSolveResult& result);
        /// Keep the solve frame and mesh of a solve whose request names witnesses.
        void keepWitnessGather(const SpaceChargeSolveContext& context, const SolvePlan& plan);
        /// Hand chargeSnapshot_m with the mesh and step of the solve to the data sink, if a
        /// request asked for it; called while the mesh is still the one of the solve.
        void writeChargeSnapshot(const SpaceChargeSolveContext& context, const SolvePlan& plan);
        void gatherOntoWitness(ParticleContainer& witness, const WitnessGather& gather);
        void solveWholeBunch(
                const SpaceChargeSolveContext& context, const SolvePlan& plan,
                SpaceChargeSolveResult& result);
        void solveBinned(
                const SpaceChargeSolveContext& context, const SolvePlan& plan,
                SpaceChargeSolveResult& result);
        void solvePass(
                const SpaceChargeSolveContext& context, const SolvePlan& plan,
                const ParticleBinType* unit, PassKind pass, SpaceChargeSolveResult& result);
        /**
         * @brief In a solve with a SelfFieldRequest, warn once per run when the rest-frame mesh
         *        of @p unit has gamma*hz/hx or gamma*hz/hy above 1e5.
         */
        void warnAboutRequestAspect(const ParticleBinType& unit);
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
        /// Set by a solve() that prepared witness fields, cleared when the next solve() starts.
        std::optional<WitnessGather> witnessGather_m;
        /// The primary's charge density before the Poisson solve of its last bin, kept in a
        /// solve whose request has a snapshot label until writeChargeSnapshot().
        std::optional<FieldStorage::ScalarField> chargeSnapshot_m;
        bool warnedPlaneDumpParallelUnsupported_m = false;
        bool warnedRestFrameP3MResolution_m       = false;
        bool warnedRequestAspect_m                = false;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_CARTESIAN_PIC3D_ALGORITHM_H
