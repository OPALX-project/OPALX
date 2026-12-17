/**
 * @file CartesianPIC3DAlgorithm.cpp
 * @brief Implements the complete CartesianPIC3D space-charge algorithm.
 */

#include "SpaceCharge/CartesianPIC3D/CartesianPIC3DAlgorithm.h"

#include "PartBunch/BunchStateHandler.h"
#include "Structure/DataSink.h"
#include "Utilities/OpalException.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <optional>
#include <string>
#include <utility>

namespace opalx::spacecharge {
    namespace {

        using ParticleContainer = CartesianPIC3DAlgorithm::ParticleContainer;

        PoissonFieldBinding makePoissonFieldBinding(
                CartesianPIC3DAlgorithm::FieldStorage& fieldStorage) {
            return {&fieldStorage.chargeDensity(), &fieldStorage.electricField()};
        }

        ParticleContainer& requirePrimaryParticles(std::span<ParticleContainer* const> particles) {
            if (particles.empty() || particles.front() == nullptr) {
                throw OpalException(
                        "CartesianPIC3DAlgorithm::CartesianPIC3DAlgorithm",
                        "The primary particle container is not available.");
            }
            return *particles.front();
        }

        using PositionView = ParticleContainer::particle_position_type::view_type;

        /// Marks with 1 the positions inside the box [@p lower, @p upper] and inside @p region,
        /// with 0 all others.
        void markInside(
                PositionView positions, Kokkos::View<std::uint8_t*> inside,
                const ippl::Vector<double, 3>& lower, const ippl::Vector<double, 3>& upper,
                const WitnessRegionTest& region) {
            Kokkos::parallel_for(
                    "CartesianPIC3DAlgorithm::markInside",
                    Kokkos::RangePolicy<>(0, inside.extent(0)), KOKKOS_LAMBDA(const std::size_t i) {
                        const ippl::Vector<double, 3> position = positions(i);
                        bool keep                              = region.contains(position);
                        for (unsigned d = 0; d < 3; ++d) {
                            keep = keep && position[d] >= lower[d] && position[d] <= upper[d];
                        }
                        inside(i) = keep ? 1 : 0;
                    });
        }

    }  // namespace

    CartesianPIC3DAlgorithm::CartesianPIC3DAlgorithm(
            CartesianPIC3DConfig config, std::span<ParticleContainer* const> particles,
            std::unique_ptr<FieldStorage> fieldStorage, DataSink* dataSink,
            std::shared_ptr<const BunchStateHandler> bunchState)
        : config_m(config),
          primary_m(&requirePrimaryParticles(particles)),
          particles_m(particles.begin(), particles.end()),
          bunchState_m(std::move(bunchState)),
          fieldStorage_m(std::move(fieldStorage)),
          dataSink_m(dataSink),
          domainUpdater_m(config, particles) {
        if (fieldStorage_m == nullptr) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::CartesianPIC3DAlgorithm",
                    "The CartesianPIC3D field storage is null.");
        }
        if (dataSink_m == nullptr) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::CartesianPIC3DAlgorithm", "The data sink is null.");
        }
        if (bunchState_m == nullptr) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::CartesianPIC3DAlgorithm",
                    "The bunch state handler is null.");
        }
        validateSpaceChargeConfig(SpaceChargeConfig(config_m));
        if (config_m.binning.has_value()) {
            particleBinTraversal_m =
                    std::make_unique<ParticleBinTraversalType>(*primary_m, *config_m.binning);
            binStats_m.reserve(particleBinTraversal_m->maximumBinCount());
        }

        fieldStorage_m->initializeFields(config_m.backend);
        poissonSolver_m = makePoissonSolver(
                makePoissonSolverConfig(config_m), makePoissonFieldBinding(*fieldStorage_m));
        if (config_m.backend == PoissonSolverType::P3M) {
            shortRangeInteraction_m.emplace();
        }
        // Plan the backend now; runtime diagnostic numbering begins with the first physical solve.
        poissonSolver_m->warmup();
    }

    CartesianPIC3DAlgorithm::SolvePlan CartesianPIC3DAlgorithm::makeSolvePlan(
            const SpaceChargeStepState& stepState) const {
        SolvePlan plan;
        const std::size_t step                 = stepState.step;
        const DirichletPlaneConfig& configured = config_m.dirichletPlane;
        plan.dirichletPlaneExpired = configured.enabled() && configured.maximumSteps != 0
                                     && step >= configured.maximumSteps;
        plan.activeDirichletPlane =
                plan.dirichletPlaneExpired ? DirichletPlaneConfig() : configured;

        if (config_m.binning.has_value()
            || plan.activeDirichletPlane.kind == DirichletPlaneType::ShiftedGreen) {
            plan.passes[plan.passCount++] = PassKind::Primary;
            if (plan.activeDirichletPlane.kind == DirichletPlaneType::ImageCharge) {
                plan.passes[plan.passCount++] = PassKind::Image;
            } else if (plan.activeDirichletPlane.kind == DirichletPlaneType::ShiftedGreen) {
                plan.passes[plan.passCount++] = PassKind::ShiftedImage;
            }
        } else {
            plan.passes[plan.passCount++] =
                    plan.activeDirichletPlane.kind == DirichletPlaneType::ImageCharge
                            ? PassKind::PrimaryAndImage
                            : PassKind::Primary;
        }

        if (!stepState.request.has_value()) {
            return plan;
        }
        const SelfFieldRequest& request = *stepState.request;
        plan.sourceReceives             = request.sourceReceives;
        validateWitnesses(request);
        if (!request.mirror.has_value()) {
            return plan;
        }
        const int chargeSign = request.mirror->chargeSign;
        if (chargeSign != 1 && chargeSign != -1) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::makeSolvePlan",
                    "The charge sign of a mirror source must be +1 or -1, not "
                            + std::to_string(chargeSign) + ".");
        }
        if (plan.activeDirichletPlane.enabled()) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::makeSolvePlan",
                    "A mirror source cannot be combined with an active Dirichlet plane.");
        }
        if (!config_m.binning.has_value()) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::makeSolvePlan",
                    "A mirror source needs a binned solve; set BINNING on the FIELDSOLVER.");
        }
        if (!poissonSolver_m->capabilities().supportsShiftedGreenFunction) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::makeSolvePlan",
                    "A mirror source needs a Poisson backend with shifted Green functions, such "
                    "as OPEN; the configured backend is "
                            + std::string(poissonSolver_m->name()) + ".");
        }
        plan.mirrorPlaneZ     = planeZInSolveFrame(request.mirror->pointLab, stepState.solveFrame);
        plan.mirrorChargeSign = static_cast<double>(request.mirror->chargeSign);
        plan.passes[plan.passCount++] = PassKind::Mirror;
        return plan;
    }

    void CartesianPIC3DAlgorithm::validateWitnesses(const SelfFieldRequest& request) const {
        for (const std::size_t index : request.witnesses) {
            if (index == 0 || index >= particles_m.size()) {
                throw OpalException(
                        "CartesianPIC3DAlgorithm::validateWitnesses",
                        "A witness must be a particle container other than the source (index 1 to "
                                + std::to_string(particles_m.size() - 1) + "), not container "
                                + std::to_string(index) + ".");
            }
        }
        if (!request.witnesses.empty() && shortRangeInteraction_m.has_value()) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::validateWitnesses",
                    "Witnesses would receive only the mesh part of the P3M field; the short-range "
                    "part is computed for the source particles alone.");
        }
        if (!request.witnessRegion.has_value()) {
            return;
        }
        const OrientedBox& region = *request.witnessRegion;
        for (unsigned row = 0; row < 3; ++row) {
            if (!std::isfinite(region.half[row]) || region.half[row] < 0.0) {
                throw OpalException(
                        "CartesianPIC3DAlgorithm::validateWitnesses",
                        "The half extents of the witness region must be finite and not "
                        "negative.");
            }
            for (unsigned column = 0; column < 3; ++column) {
                const double expected = row == column ? 1.0 : 0.0;
                if (!(std::abs(region.axes[row].dot(region.axes[column]) - expected) <= 1.0e-9)) {
                    throw OpalException(
                            "CartesianPIC3DAlgorithm::validateWitnesses",
                            "The axes of the witness region must be orthonormal.");
                }
            }
        }
    }

    double CartesianPIC3DAlgorithm::planeZInSolveFrame(
            const ippl::Vector<double, 3>& pointLab, const ParticleFrame& solveFrame) const {
        // getToLabTrafo() maps the reference frame to the lab, so its inverse map brings the lab
        // point into the reference frame.
        const ippl::Vector<double, 3> pointReference =
                primary_m->getToLabTrafo().transformFrom(pointLab);
        return solveFrame.fromReference().transformTo(pointReference)[2];
    }

    CartesianPIC3DAlgorithm::PassProperties CartesianPIC3DAlgorithm::passProperties(
            PassKind pass, const SolvePlan& plan, bool binned) {
        using DepositKind   = ParticleMeshTransfer::DepositKind;
        const double planeZ = plan.activeDirichletPlane.planeZ;
        switch (pass) {
            case PassKind::Primary:
                return {.depositKind = DepositKind::Primary, .suppressFieldDump = binned};
            case PassKind::PrimaryAndImage:
                return {.depositKind             = DepositKind::PrimaryAndImage,
                        .imagePolicy             = {true, planeZ},
                        .dumpDirichletPlaneAfter = true,
                        .label                   = "primary-and-image"};
            case PassKind::Image:
                return {.depositKind       = DepositKind::Image,
                        .imagePolicy       = {true, planeZ},
                        .suppressFieldDump = true,
                        .magneticSign      = -1.0,
                        .label             = "image"};
            case PassKind::ShiftedImage:
                return {.shiftedGreen       = true,
                        .shiftedGreenPlaneZ = planeZ,
                        .magneticSign       = -1.0,
                        .sourceRule         = FieldSourceRule::MirroredZ,
                        .label              = "shifted-green"};
            case PassKind::Mirror:
                // The mirror moves with (px, py, -pz); B = +v x E'/c^2 with that velocity.
                return {.shiftedGreen                = true,
                        .shiftedGreenPlaneZ          = plan.mirrorPlaneZ,
                        .sourceRule                  = FieldSourceRule::MirroredZ,
                        .mirrorChargeSign            = plan.mirrorChargeSign,
                        .reverseLongitudinalMomentum = true,
                        .label                       = "mirror"};
        }
        throw OpalException("CartesianPIC3DAlgorithm::passProperties", "Unknown solve pass.");
    }

    SolveFrame CartesianPIC3DAlgorithm::solveFrame() const {
        // Fixed bounds (also PERIODICBOX, whose particle wrap needs them) and a cathode plane
        // (planeZ) are given in path-length coordinates.
        if (config_m.periodicBox > 0.0 || bunchState_m->fixedCartesianDomain().has_value())
            return SolveFrame::PathLength;
        // TYPE=NONE computes no field: its mesh update, migration and ORB work in any frame.
        if (poissonSolver_m->capabilities().isNoOp) return SolveFrame::Reference;
        if (config_m.dirichletPlane.enabled()) return SolveFrame::PathLength;
        // Open and periodic Green's functions are translation invariant; centred coordinates stay
        // at bunch size instead of growing with the path length.
        return SolveFrame::Centroid;
    }

    SpaceChargeSolveResult CartesianPIC3DAlgorithm::solve(const SpaceChargeSolveContext& context) {
        SpaceChargeSolveResult result;
        witnessGather_m.reset();
        chargeSnapshot_m.reset();
        SolvePlan plan = makeSolvePlan(context.stepState());

        auto fixedState = bunchState_m->fixedCartesianDomain();
        if (config_m.periodicBox > 0.0) {
            if (fixedState.has_value()) {
                throw OpalException(
                        "CartesianPIC3DAlgorithm::solve",
                        "PERIODICBOX cannot be combined with fixed Cartesian bounds set on the "
                        "bunch.");
            }
            // updateMeshGeometry() places the nodes half a cell inside the domain, so the period
            // N h is the requested box only with bounds half a cell inside its faces.
            std::array<double, 3> lower, upper;
            for (unsigned d = 0; d < 3; ++d) {
                const double h =
                        config_m.periodicBox / static_cast<double>(config_m.grid.meshSize[d]);
                lower[d] = -0.5 * config_m.periodicBox + 0.5 * h;
                upper[d] = 0.5 * config_m.periodicBox - 0.5 * h;
            }
            fixedState = BunchStateHandler::FixedCartesianDomainState{lower, upper};
        }
        const bool fixedDomain = fixedState.has_value();
        if (fixedDomain) {
            if (config_m.backend != PoissonSolverType::Open && config_m.periodicBox <= 0.0) {
                throw OpalException(
                        "CartesianPIC3DAlgorithm::solve",
                        "A fixed Cartesian domain currently requires the OPEN Poisson backend.");
            }
            if (config_m.dirichletPlane.enabled()) {
                throw OpalException(
                        "CartesianPIC3DAlgorithm::solve",
                        "A fixed Cartesian domain does not support Dirichlet planes.");
            }
            if (config_m.repartitionFrequency != 0 && config_m.periodicBox <= 0.0) {
                throw OpalException(
                        "CartesianPIC3DAlgorithm::solve",
                        "ORB redistribution must be disabled while fixed Cartesian bounds set on "
                        "the bunch are active.");
            }
        }
        // Skip trivial self-fields before a collapsed domain can violate P3M's overlap cutoff.
        // Fixed bounds remain valid and must still be applied.
        const bool solves = fixedDomain || primary_m->getTotalNum() > 1;
        {
            const ParticleContainer::FrameScope scope(
                    *primary_m, solves ? context.stepState().solveFrame : ParticleFrame(), true);
            if (solves) {
                result.redistributions += domainUpdater_m.updateForSolve(
                        DomainCoordinateFrame::Beam, context, plan.activeDirichletPlane,
                        fixedDomain ? &*fixedState : nullptr, *fieldStorage_m, *poissonSolver_m);
                const std::optional<SelfFieldRequest>& request = context.stepState().request;
                plan.chargeSnapshot = request.has_value() && !request->snapshotLabel.empty()
                                      && dataSink_m->takesChargeDensity(
                                              request->snapshotLabel,
                                              static_cast<long long>(context.stepState().step));
                if (solveInBeamFrame(context, plan, result)) {
                    keepWitnessGather(context, plan);
                    writeChargeSnapshot(context, plan);
                }
            }
        }
        if (!fixedDomain) {
            result.redistributions += domainUpdater_m.updateForSolve(
                    DomainCoordinateFrame::Reference, context, plan.activeDirichletPlane, nullptr,
                    *fieldStorage_m, *poissonSolver_m);
        }
        result.witnessFieldsReady = witnessGather_m.has_value();
        return result;
    }

    void CartesianPIC3DAlgorithm::keepWitnessGather(
            const SpaceChargeSolveContext& context, const SolvePlan& plan) {
        const std::optional<SelfFieldRequest>& request = context.stepState().request;
        if (!request.has_value() || request->witnesses.empty()) {
            return;
        }
        // The mesh is fixed in the lab for this step, also if the primary's reference frame
        // moves before the gather.
        const ParticleFrame& solveFrame           = context.stepState().solveFrame;
        const CoordinateSystemTrafo& primaryToLab = primary_m->getToLabTrafo();
        const auto& domain                        = fieldStorage_m->domain();
        WitnessGather gather;
        gather.witnesses  = request->witnesses;
        gather.region     = request->witnessRegion;
        gather.labToSolve = solveFrame.fromReference() * primaryToLab.inverted();
        gather.solveToLab = primaryToLab * solveFrame.toReference();
        gather.lower      = domain.lower();
        gather.upper      = domain.upper();
        gather.spacing    = domain.spacing();
        gather.origin     = domain.origin();
        gather.extents    = domain.layoutExtents();
        gather.composed   = particleBinTraversal_m != nullptr || plan.passCount > 1;
        witnessGather_m   = std::move(gather);
    }

    void CartesianPIC3DAlgorithm::writeChargeSnapshot(
            const SpaceChargeSolveContext& context, const SolvePlan& plan) {
        if (!chargeSnapshot_m.has_value()) {
            return;
        }
        const SpaceChargeStepState& stepState = context.stepState();
        const auto& domain                    = fieldStorage_m->domain();
        DataSink::ChargeDensitySnapshot snapshot;
        snapshot.label      = stepState.request->snapshotLabel;
        snapshot.step       = static_cast<long long>(stepState.step);
        snapshot.time       = stepState.time;
        snapshot.pathLength = primary_m->get_sPos();
        if (stepState.solveFrame.isReference()) {
            snapshot.frame = "reference";
        } else {
            switch (solveFrame()) {
                case SolveFrame::Reference:
                    snapshot.frame = "reference";
                    break;
                case SolveFrame::Centroid:
                    snapshot.frame = "solve_centroid";
                    break;
                case SolveFrame::PathLength:
                    snapshot.frame = "solve_path_length";
                    break;
            }
        }
        const auto extents = domain.layoutExtents();
        for (unsigned d = 0; d < 3; ++d) {
            snapshot.shape[d] = static_cast<long long>(extents[d]);
        }
        snapshot.origin         = domain.origin();
        snapshot.spacing        = domain.spacing();
        snapshot.lower          = domain.lower();
        snapshot.upper          = domain.upper();
        snapshot.particleCount  = static_cast<long long>(primary_m->getTotalNum());
        snapshot.particleCharge = primary_m->getTotalCharge();
        if (std::find(plan.passes.begin(), plan.passes.begin() + plan.passCount, PassKind::Mirror)
            != plan.passes.begin() + plan.passCount) {
            snapshot.mirrorPlaneZ = plan.mirrorPlaneZ;
        }
        dataSink_m->writeChargeDensity(snapshot, *chargeSnapshot_m);
        chargeSnapshot_m.reset();
    }

    void CartesianPIC3DAlgorithm::gatherOntoWitnesses(
            std::span<const std::uint8_t> trackingActive) {
        if (!witnessGather_m.has_value()) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::gatherOntoWitnesses",
                    "The last solve prepared no field for witnesses.");
        }
        if (trackingActive.size() != particles_m.size()) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::gatherOntoWitnesses",
                    "The container activity set does not match the particle containers.");
        }
        const WitnessGather& gather = *witnessGather_m;
        auto& domain                = fieldStorage_m->domain();
        if (domain.layoutExtents() != gather.extents) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::gatherOntoWitnesses",
                    "The field layout changed after the solve that prepared the witness fields.");
        }

        // The field lives on the layout of the solve; only the geometry of the mesh changed.
        const FieldStorage::Vector lower = domain.lower(), upper = domain.upper();
        const FieldStorage::Vector spacing = domain.spacing(), origin = domain.origin();
        domain.setGeometry(gather.lower, gather.upper, gather.spacing, gather.origin);
        std::vector<ParticleContainer*> gathered;
        for (const std::size_t index : gather.witnesses) {
            if (trackingActive[index] == 0) {
                continue;
            }
            gatherOntoWitness(*particles_m[index], gather);
            gathered.push_back(particles_m[index]);
        }
        domain.setGeometry(lower, upper, spacing, origin);
        for (ParticleContainer* witness : gathered) {
            witness->updateLayout(fieldStorage_m->layout(), fieldStorage_m->mesh());
            witness->update();
        }
    }

    void CartesianPIC3DAlgorithm::gatherOntoWitness(
            ParticleContainer& witness, const WitnessGather& gather) {
        const CoordinateSystemTrafo& toLab = witness.getToLabTrafo();
        const ParticleFrame frame(
                ParticleFrame::Kind::SpaceChargeSolve, gather.labToSolve * toLab,
                toLab.inverted() * gather.solveToLab);
        // E and B are replaced, so they are cleared instead of rotated into the frame.
        const ParticleContainer::FrameScope scope(witness, frame, true);
        witness.updateLayout(fieldStorage_m->layout(), fieldStorage_m->mesh());
        witness.update();

        const Kokkos::View<std::uint8_t*> inside(
                "CartesianPIC3DAlgorithm::witnessInside", witness.getLocalNum());
        markInside(
                witness.R.getView(), inside, gather.lower, gather.upper,
                WitnessRegionTest::make(gather.region, gather.solveToLab));
        if (gather.composed) {
            particleMeshTransfer_m.gatherOntoSelected(
                    witness, fieldStorage_m->accumulatedElectricField(),
                    &fieldStorage_m->accumulatedMagneticField(), inside);
        } else {
            particleMeshTransfer_m.gatherOntoSelected(
                    witness, fieldStorage_m->electricField(), nullptr, inside);
        }
    }

    bool CartesianPIC3DAlgorithm::solveInBeamFrame(
            const SpaceChargeSolveContext& context, const SolvePlan& plan,
            SpaceChargeSolveResult& result) {
        Inform m("CartesianPIC3DAlgorithm::solveInBeamFrame");
        const auto& poissonCapabilities = poissonSolver_m->capabilities();
        if (poissonCapabilities.isNoOp) {
            m << level5 << "Skipping scatter/gather and space-charge computation for NONE solver."
              << endl;
            return false;
        }

        // The global count handles early-emission ranks that own no particles.
        if (primary_m->getTotalNum() <= 1) {
            return false;
        }
        // Deposition restores dt by dividing dt*Q by Q, so reject zero charge first.
        if (primary_m->getChargePerParticle() == 0.0) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::solveInBeamFrame",
                    "Per-particle charge is zero but a space-charge solver is active (type="
                            + std::string(poissonSolver_m->name())
                            + "). This almost always means the BEAM command is missing BCHARGE. "
                              "Set BCHARGE on the BEAM definition, or use TYPE=NONE when no "
                              "space charge is intended.");
        }
        if (plan.passCount == 0) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::solveInBeamFrame",
                    "The prepared Dirichlet-plane solve plan contains no primary solve pass.");
        }

        const bool binned = particleBinTraversal_m != nullptr;
        m << level4 << "Entry: rank=" << ippl::Comm->rank()
          << ", localParticles=" << primary_m->getLocalNum()
          << ", totalParticles=" << primary_m->getTotalNum() << ", hasBins=" << (binned ? 1 : 0)
          << ", stype=" << poissonSolver_m->name() << endl;

        if (plan.dirichletPlaneExpired) {
            m << level3 << "ZEROFACE_MAXSTEPS reached (step=" << context.stepState().step
              << ", maxSteps=" << config_m.dirichletPlane.maximumSteps << "); disabling ";
            if (config_m.dirichletPlane.kind == DirichletPlaneType::ShiftedGreen) {
                m << "SHIFTED_GREENS_FUNCTION Dirichlet plane for this step." << endl;
            } else {
                m << "image charges for this step." << endl;
            }
        }

        if (binned) {
            solveBinned(context, plan, result);
        } else {
            solveWholeBunch(context, plan, result);
        }
        return true;
    }

    void CartesianPIC3DAlgorithm::solveWholeBunch(
            const SpaceChargeSolveContext& context, const SolvePlan& plan,
            SpaceChargeSolveResult& result) {
        result.reportedBins = 1;

        const bool accumulatePasses = plan.passCount > 1;
        if (accumulatePasses) {
            relativisticFieldComposer_m.clearAccumulation(*fieldStorage_m);
        }
        for (std::size_t index = 0; index < plan.passCount; ++index) {
            solvePass(context, plan, nullptr, plan.passes[index], result);
        }
        // solve() zeroed E and B on entering the solve frame; a source that does not receive
        // keeps them zero.
        if (!plan.sourceReceives) {
            return;
        }
        if (accumulatePasses) {
            relativisticFieldComposer_m.gatherAccumulated(
                    particleMeshTransfer_m, primary_m->E, primary_m->B, primary_m->R,
                    *fieldStorage_m);
        }
        // Add particle fields after the final gather so replacement gathering cannot erase them.
        if (shortRangeInteraction_m.has_value()) {
            shortRangeInteraction_m->apply(*primary_m);
        }
    }

    void CartesianPIC3DAlgorithm::solveBinned(
            const SpaceChargeSolveContext& context, const SolvePlan& plan,
            SpaceChargeSolveResult& result) {
        const long long step = static_cast<long long>(context.stepState().step);
        const bool captureSnapshots =
                dataSink_m != nullptr && config_m.binning.has_value()
                && !config_m.binning->dumpFile.empty() && config_m.binning->dumpFrequency > 0
                && step % static_cast<long long>(config_m.binning->dumpFrequency) == 0;

        const BinPreparationResult prepared = particleBinTraversal_m->prepareBins(captureSnapshots);
        if (prepared.beforeMerge.has_value()) {
            dumpBinSnapshot(context, *prepared.beforeMerge, true);
        }
        if (prepared.afterMerge.has_value()) {
            dumpBinSnapshot(context, *prepared.afterMerge, false);
        }
        result.reportedBins = prepared.mergedBinCount == config_m.binning->maximumBins
                                      ? 1
                                      : static_cast<int>(prepared.mergedBinCount);
        relativisticFieldComposer_m.clearAccumulation(*fieldStorage_m);

        Inform m("CartesianPIC3DAlgorithm::solveBinned");
        m << level4 << "Iteration mode=binned, nBins=" << static_cast<int>(prepared.mergedBinCount)
          << ", stype=" << poissonSolver_m->name() << endl;

        binStats_m.clear();
        while (const std::optional<ParticleBinType> unit =
                       particleBinTraversal_m->nextNonemptyBin()) {
            m << level4 << "binIndex=" << static_cast<int>(unit->ordinal)
              << " nPartGlobal=" << static_cast<unsigned long long>(unit->globalParticleCount)
              << " gammaBin=" << std::setprecision(10) << unit->gamma << endl;
            binStats_m.push_back(
                    BinStatsRow{
                            static_cast<long long>(unit->ordinal),
                            static_cast<unsigned long long>(unit->globalParticleCount),
                            unit->gamma});
            if (context.stepState().request.has_value()) {
                warnAboutRequestAspect(*unit);
            }

            for (std::size_t index = 0; index < plan.passCount; ++index) {
                solvePass(context, plan, &*unit, plan.passes[index], result);
            }
        }

        // solve() zeroed E and B on entering the solve frame; a source that does not receive
        // keeps them zero.
        if (plan.sourceReceives) {
            relativisticFieldComposer_m.gatherAccumulated(
                    particleMeshTransfer_m, primary_m->E, primary_m->B, primary_m->R,
                    *fieldStorage_m);
            // Add particle fields after the final gather so replacement gathering cannot erase
            // them. The particle stage uses each source's own velocity instead of the bin rest
            // frames and runs once for all bins. Image charges and the mirror receive no
            // short-range correction, as in the whole-bunch solve.
            if (shortRangeInteraction_m.has_value()) {
                P3MShortRangeInteraction::addMovingSourceField(*primary_m);
            }
        }
        if (config_m.binning->tablePrintFrequency > 0
            && step % static_cast<long long>(config_m.binning->tablePrintFrequency) == 0) {
            printBinStatsTable();
        }
    }

    void CartesianPIC3DAlgorithm::solvePass(
            const SpaceChargeSolveContext& context, const SolvePlan& plan,
            const ParticleBinType* unit, PassKind pass, SpaceChargeSolveResult& result) {
        const PassProperties policy = passProperties(pass, plan, unit != nullptr);

        const auto& capabilities = poissonSolver_m->capabilities();
        if (unit == nullptr) {
            ParticleMeshTransfer::ChargeNormalization normalization;
            normalization.timeStep              = context.stepState().timeStep;
            normalization.gamma                 = 1.0;
            normalization.selectedCharge        = primary_m->getTotalCharge();
            normalization.couplingConstant      = poissonSolver_m->couplingConstant();
            normalization.normalizeByCellVolume = capabilities.normalizeChargeByCellVolume;
            normalization.subtractNeutralizingBackground =
                    capabilities.subtractNeutralizingBackground;
            particleMeshTransfer_m.depositCharge(
                    *primary_m, *fieldStorage_m, policy.depositKind,
                    ParticleMeshTransfer::Selection::direct(0, primary_m->getLocalNum()),
                    normalization, policy.imagePolicy);
        } else {
            depositChargeForBin(context, *unit, policy);
        }

        fieldStorage_m->electricField() = 0.0;
        auto& mesh                      = fieldStorage_m->mesh();
        const auto originalSpacing      = mesh.getMeshSpacing();
        auto stretchedSpacing           = originalSpacing;
        const double gamma              = unit == nullptr ? 1.0 : unit->gamma;

        // Stretch z by gamma for the bin-rest-frame solve, following the legacy convention.
        stretchedSpacing[2] *= gamma;

        PoissonSolveRequest poissonRequest;
        if (config_m.repeatCount > 0) {
            // Neighbouring bunches are a lab distance apart along z; the rest-frame solve
            // stretches that distance with hz.
            poissonRequest.repeatSpacing = gamma * config_m.repeatSpacing;
        }
        if (primary_m->hasP3MLayout()) {
            // The mesh split follows the cutoff the domain updater gave the overlap layout.
            const double cutoff      = primary_m->getP3MLayout().getCutoff();
            poissonRequest.p3mCutoff = cutoff;
            // The rest-frame solve keeps the lab cutoff, so a long gamma*hz can leave the mesh
            // split coarser than alpha*h = 1. Report only a coarsening by at least a factor of
            // two, so a small early boost does not use up the single report.
            if (unit != nullptr && !warnedRestFrameP3MResolution_m && cutoff > 0.0) {
                const double alpha = 2.0 / cutoff;
                const double labLargest =
                        std::max({originalSpacing[0], originalSpacing[1], originalSpacing[2]});
                const double restLargest =
                        std::max({stretchedSpacing[0], stretchedSpacing[1], stretchedSpacing[2]});
                const double coarsening = restLargest / labLargest;
                if (coarsening >= 2.0 && alpha * restLargest > 1.0) {
                    warnedRestFrameP3MResolution_m = true;
                    Inform warning("CartesianPIC3DAlgorithm::solvePass");
                    warning << level1
                            << "The bin rest-frame mesh spacing gamma*hz = " << stretchedSpacing[2]
                            << " m is " << coarsening
                            << " times the largest lab-frame spacing, giving alpha*h = "
                            << alpha * restLargest << " for the P3M cutoff " << cutoff
                            << " m; mesh accuracy is reduced. Increase NZ by about this factor "
                            << "for a near-isotropic rest-frame mesh. Further occurrences are "
                            << "not reported." << endl;
                }
            }
        }
        if (policy.shiftedGreen) {
            const auto origin = mesh.getOrigin();
            const int longitudinalExtent =
                    static_cast<int>(fieldStorage_m->layout().getDomain()[2].length());
            const double zCenter =
                    origin[2] + 0.5 * static_cast<double>(longitudinalExtent) * originalSpacing[2];
            ippl::Vector<double, 3> shift(0.0);

            // Old OPAL expresses this displacement with the opposite sign. IPPL evaluates
            // G(r-shift), so the translated kernel requires +2*gamma*(zCenter-planeZ).
            shift[2]                          = 2.0 * gamma * (zCenter - policy.shiftedGreenPlaneZ);
            poissonRequest.greenFunctionShift = shift;
        }

        if (unit != nullptr) {
            mesh.setMeshSpacing(stretchedSpacing);
        }

        Inform m("CartesianPIC3DAlgorithm::solvePass");
        m << level4 << "pass=" << policy.label
          << ", binIndex=" << static_cast<int>(unit == nullptr ? 0 : unit->ordinal)
          << ", suppressFieldDump=" << (policy.suppressFieldDump ? 1 : 0);
        if (poissonRequest.hasShiftedGreenFunction()) {
            m << ", plane=" << policy.shiftedGreenPlaneZ
              << ", shift_z=" << (*poissonRequest.greenFunctionShift)[2];
        }
        if (poissonRequest.p3mCutoff.has_value()) {
            m << ", rcut=" << *poissonRequest.p3mCutoff;
        }
        m << endl;

        if (pass == PassKind::Primary && plan.chargeSnapshot) {
            // The OPEN backend writes its potential into rho.
            chargeSnapshot_m.emplace(fieldStorage_m->chargeDensity().deepCopy());
        }
        poissonSolver_m->solve(poissonRequest, {.suppressFieldDump = policy.suppressFieldDump});
        ++result.backendSolves;

        if (unit == nullptr && policy.dumpDirichletPlaneAfter) {
            dumpDirichletPlaneDiagnosticsIfRequested(
                    context, "legacy", plan.activeDirichletPlane.planeZ);
        }

        if (unit == nullptr && plan.passCount == 1) {
            if (plan.sourceReceives) {
                relativisticFieldComposer_m.gatherElectrostatic(
                        particleMeshTransfer_m, primary_m->E, primary_m->R, *fieldStorage_m);
            }
        } else {
            RelativisticFieldComposerType::Policy compositionPolicy;
            if (unit != nullptr) {
                compositionPolicy.meanMomentum = unit->meanMomentum;
                compositionPolicy.gamma        = unit->gamma;
                if (policy.reverseLongitudinalMomentum) {
                    compositionPolicy.meanMomentum[2] = -compositionPolicy.meanMomentum[2];
                }
            }
            compositionPolicy.magneticSign     = policy.magneticSign;
            compositionPolicy.sourceRule       = policy.sourceRule;
            compositionPolicy.mirrorChargeSign = policy.mirrorChargeSign;

            // Shifted Green reuses the real-charge RHS. Its image sign enters through field
            // reflection and component signs here; negating rho would invert the image twice.
            relativisticFieldComposer_m.accumulate(*fieldStorage_m, compositionPolicy);
        }

        if (unit != nullptr) {
            mesh.setMeshSpacing(originalSpacing);
        }
    }

    void CartesianPIC3DAlgorithm::warnAboutRequestAspect(const ParticleBinType& unit) {
        if (warnedRequestAspect_m) {
            return;
        }
        // The lab-frame spacing; solvePass() stretches z by gamma for the rest-frame solve.
        const auto& spacing  = fieldStorage_m->mesh().getMeshSpacing();
        const double aspectX = unit.gamma * spacing[2] / spacing[0];
        const double aspectY = unit.gamma * spacing[2] / spacing[1];
        if (!(std::max(aspectX, aspectY) > 1.0e5)) {
            return;
        }
        warnedRequestAspect_m = true;
        Inform warning("CartesianPIC3DAlgorithm::solveBinned");
        warning << level1 << "The rest-frame mesh of bin " << static_cast<int>(unit.ordinal)
                << " has gamma*hz/hx = " << aspectX << " and gamma*hz/hy = " << aspectY
                << " in a solve with a self-field request; the accuracy of the mirror and "
                << "witness fields is not established above 1e5. A larger NZ or a smaller NX "
                << "and NY lowers the ratio. Further occurrences are not reported." << endl;
    }

    void CartesianPIC3DAlgorithm::depositChargeForBin(
            const SpaceChargeSolveContext& context, const ParticleBinType& unit,
            const PassProperties& pass) {
        Inform m("CartesianPIC3DAlgorithm::depositChargeForBin");
        const auto& indexedSelection = unit.indexedSelection;
        const auto& selectionPolicy  = indexedSelection.policy();
        const auto& hash             = indexedSelection.hash();
        const std::size_t begin      = static_cast<std::size_t>(selectionPolicy.begin());
        const std::size_t end        = static_cast<std::size_t>(selectionPolicy.end());
        const std::size_t hashExtent = static_cast<std::size_t>(hash.extent(0));
        const std::size_t localCount = primary_m->getLocalNum();

        if (end > hashExtent) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::depositChargeForBin",
                    "Bin scatter policy exceeds its hash extent.");
        }
        if (unit.coversAllLocalParticles != (begin == 0 && end == localCount)) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::depositChargeForBin",
                    "The solve-unit all-local flag does not match its indexed selection.");
        }

        // Avoid hash indirection when the bin covers every local particle.
        const char* depositName = "PrimaryAndImage";
        if (pass.depositKind == ParticleMeshTransfer::DepositKind::Primary) {
            depositName = "PrimaryOnly";
        } else if (pass.depositKind == ParticleMeshTransfer::DepositKind::Image) {
            depositName = "ImageOnly";
        }
        m << level5 << "prepareRho: scatter mode=" << depositName
          << ", path=" << (unit.coversAllLocalParticles ? "all-local" : "subset")
          << ", localP=" << static_cast<unsigned long long>(localCount) << ", policy=[" << begin
          << "," << end << ")"
          << ", hashExtent=" << static_cast<unsigned long long>(hashExtent) << endl;

        const auto& capabilities = poissonSolver_m->capabilities();
        ParticleMeshTransfer::ChargeNormalization normalization;
        normalization.timeStep = context.stepState().timeStep;
        normalization.gamma    = unit.gamma;
        normalization.selectedCharge =
                primary_m->getChargePerParticle() * static_cast<double>(unit.globalParticleCount);
        normalization.couplingConstant               = poissonSolver_m->couplingConstant();
        normalization.normalizeByCellVolume          = capabilities.normalizeChargeByCellVolume;
        normalization.subtractNeutralizingBackground = capabilities.subtractNeutralizingBackground;

        particleMeshTransfer_m.depositCharge(
                *primary_m, *fieldStorage_m, pass.depositKind, unit.depositSelection(),
                normalization, pass.imagePolicy);
    }

    void CartesianPIC3DAlgorithm::dumpBinSnapshot(
            const SpaceChargeSolveContext& context, const BinConfigurationSnapshot& snapshot,
            bool beforeMerge) const {
        const std::vector<std::size_t> particleCounts(
                snapshot.particleCounts.begin(), snapshot.particleCounts.end());
        dataSink_m->dumpBinConfig(
                static_cast<long long>(context.stepState().step), context.stepState().time,
                beforeMerge, particleCounts, snapshot.widths, snapshot.lowerBound,
                config_m.binning->dumpFile);
    }

    void CartesianPIC3DAlgorithm::dumpDirichletPlaneDiagnosticsIfRequested(
            const SpaceChargeSolveContext& context, const std::string& solveTag, double planeZ) {
        const long long step        = static_cast<long long>(context.stepState().step);
        const std::size_t frequency = config_m.dirichletPlane.planeDumpFrequency;
        if (frequency == 0 || step < 0 || step % static_cast<long long>(frequency) != 0) {
            return;
        }
        Inform m("CartesianPIC3DAlgorithm::dumpDirichletPlaneDiagnosticsIfRequested");
        if (ippl::Comm->size() != 1) {
            if (!warnedPlaneDumpParallelUnsupported_m) {
                warnedPlaneDumpParallelUnsupported_m = true;
                m << level3
                  << "Dirichlet-plane diagnostics currently support only single-rank runs. "
                     "Skipping dump and statistics output."
                  << endl;
            }
            return;
        }
        if (dataSink_m == nullptr) {
            return;
        }

        const auto planeDiagnostics = dataSink_m->dumpDirichletPlane(
                step, context.stepState().time, planeZ, fieldStorage_m->chargeDensity(), solveTag);
        if (planeDiagnostics.sampleCount == 0) {
            return;
        }
        m << level2 << "Dirichlet-plane potential diagnostics (" << solveTag << ") at step " << step
          << ": z=" << planeZ << " m, mean(phi)=" << planeDiagnostics.mean
          << " V, var(phi)=" << planeDiagnostics.variance << " V^2" << endl;
    }

    void CartesianPIC3DAlgorithm::printBinStatsTable() const {
        const std::string& diagnosticName = particleBinTraversal_m->diagnosticName();
        const std::string informName =
                diagnosticName.empty()
                        ? "CartesianPIC3DAlgorithm::printBinStatsTable"
                        : "CartesianPIC3DAlgorithm::printBinStatsTable[" + diagnosticName + "]";
        Inform m(informName.c_str());
        m << level2 << std::setw(9) << "bin"
          << " | " << std::setw(13) << "nParticles"
          << " | " << std::setw(15) << "gammaBin" << endl;
        for (const BinStatsRow& row : binStats_m) {
            m << level2 << std::setw(9) << row.binNumber << " | " << std::setw(13)
              << row.particleCount << " | " << std::setw(15) << std::setprecision(10) << row.gamma
              << endl;
        }
    }

}  // namespace opalx::spacecharge
