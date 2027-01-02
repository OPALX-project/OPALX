/**
 * @file CartesianPIC3DAlgorithm.cpp
 * @brief Implements the complete CartesianPIC3D space-charge algorithm.
 */

#include "SpaceCharge/CartesianPIC3D/CartesianPIC3DAlgorithm.h"

#include "AbstractObjects/OpalData.h"
#include "Interpolation/CIC.h"
#include "Moments/BeamMoments.h"
#include "PartBunch/BunchStateHandler.h"
#include "Structure/DataSink.h"
#include "Structure/H5BeamBeamDiagnosticsWriter.h"
#include "Utilities/OpalException.h"

#include <Kokkos_Array.hpp>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <optional>
#include <sstream>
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

    }  // namespace

    CartesianPIC3DAlgorithm::CartesianPIC3DAlgorithm(
            CartesianPIC3DConfig config, std::span<ParticleContainer* const> particles,
            std::unique_ptr<FieldStorage> fieldStorage, DataSink* dataSink,
            std::shared_ptr<const BunchStateHandler> bunchState)
        : config_m(config),
          primary_m(&requirePrimaryParticles(particles)),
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

    void CartesianPIC3DAlgorithm::configure(std::optional<BeamBeamSolvePolicy> policy) {
        if (policy.has_value()
            && (config_m.backend != PoissonSolverType::Open || config_m.dirichletPlane.enabled())) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::configure",
                    "BeamBeam requires OPEN without a Dirichlet-plane model.");
        }
        beamBeamPolicy_m = policy;
        if (!policy.has_value() || !policy->captureChargeDensity) {
            chargeSnapshot_m.reset();
        }
    }

    void CartesianPIC3DAlgorithm::gatherFields(ParticleContainer& target) {
        if (!beamBeamPolicy_m.has_value() || !bunchState_m->fixedCartesianDomain().has_value()) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::gatherFields",
                    "BeamBeam witness gathering requires an active fixed-domain solve.");
        }
        // Fixed bounds are in metres in the source/solve frame, not in each
        // witness container's independent frame. The closed z interval is the
        // BeamBeam force window; finite particles outside it are retained but
        // receive zero BeamBeam E/B. Check stencils only for particles inside.
        const auto& bounds   = *bunchState_m->fixedCartesianDomain();
        const double lowerZ  = bounds.lower[2];
        const double upperZ  = bounds.upper[2];
        const auto positions = target.R.getView();
        const auto origin    = fieldStorage_m->mesh().getOrigin();
        const auto spacing   = fieldStorage_m->mesh().getMeshSpacing();
        const auto first     = fieldStorage_m->layout().getLocalNDIndex().first();
        const auto& field    = fieldStorage_m->accumulatedElectricField();
        const int ghosts     = field.getNghost();
        const auto view      = field.getView();
        const Kokkos::Array<std::size_t, 3> extents{view.extent(0), view.extent(1), view.extent(2)};
        // 0: all in window; 1: an outside particle needs the masked gather;
        // 2: an invalid coordinate or an uncovered IN-window stencil. Every rank
        // makes the same decision before entering field-halo collectives.
        int localStatus = 0;
        Kokkos::parallel_reduce(
                "BeamBeam validate CIC coverage", target.getLocalNum(),
                KOKKOS_LAMBDA(const size_t i, int& status) {
                    int particleStatus = 0;
                    for (unsigned d = 0; d < 3; ++d) {
                        if (!Kokkos::isfinite(positions(i)[d])) particleStatus = 2;
                    }
                    if (particleStatus == 0
                        && (positions(i)[2] < lowerZ || positions(i)[2] > upperZ)) {
                        particleStatus = 1;
                    }
                    if (particleStatus != 0) {
                        status = Kokkos::max(status, particleStatus);
                        return;
                    }
                    for (unsigned d = 0; d < 3; ++d) {
                        const double l = (positions(i)[d] - origin[d]) / spacing[d] + 0.5;
                        // Avoid undefined floating-to-integer conversion for nonfinite or
                        // enormous coordinates. Signed arithmetic precedes any index cast.
                        if (!Kokkos::isfinite(l) || l < -1.0e9 || l > 1.0e9) {
                            particleStatus = 2;
                            break;
                        }
                        const long index = static_cast<int>(l) - first[d] + ghosts;
                        if (index < 1 || index >= static_cast<long>(extents[d])) {
                            particleStatus = 2;
                            break;
                        }
                    }
                    status = Kokkos::max(status, particleStatus);
                },
                Kokkos::Max<int>(localStatus));
        localStatus = std::max(localStatus, 0);  // Empty-local ranks have no invalid particles.
        int globalStatus = 0;
        MPI_Allreduce(
                &localStatus, &globalStatus, 1, MPI_INT, MPI_MAX, ippl::Comm->getCommunicator());
        if (globalStatus == 2) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::gatherFields",
                    "BeamBeam witness CIC stencil lies outside the local solved field storage; "
                    "expand and re-solve the domain before gathering.");
        }
        if (globalStatus == 0) {
            // Preserve the ordinary IPPL gather and its arithmetic when nobody
            // leaves the force window (including existing Track-12 comparisons).
            relativisticFieldComposer_m.gatherAccumulated(
                    particleMeshTransfer_m, target.E, target.B, target.R, *fieldStorage_m);
            return;
        }

        // IPPL's unselected gather would access every position, including those
        // outside z. Reuse its CIC weights/stencil and halo fills, but branch
        // BEFORE any grid access. No position clamping, host staging, or particle
        // allocation/deletion: all registered attributes and IDs remain intact.
        auto& electricField = fieldStorage_m->accumulatedElectricField();
        auto& magneticField = fieldStorage_m->accumulatedMagneticField();
        auto haloTimer      = IpplTimings::getTimer("fillHalo");
        IpplTimings::startTimer(haloTimer);
        electricField.fillHalo();
        magneticField.fillHalo();
        IpplTimings::stopTimer(haloTimer);
        const auto electricGrid   = electricField.getView();
        const auto magneticGrid   = magneticField.getView();
        const auto electric       = target.E.getView();
        const auto magnetic       = target.B.getView();
        const auto inverseSpacing = 1.0 / spacing;
        auto gatherTimer          = IpplTimings::getTimer("gather");
        IpplTimings::startTimer(gatherTimer);
        Kokkos::parallel_for(
                "BeamBeam gather inside longitudinal force window", target.getLocalNum(),
                KOKKOS_LAMBDA(const size_t i) {
                    if (positions(i)[2] < lowerZ || positions(i)[2] > upperZ) {
                        electric(i) = FieldStorage::Vector(0.0);
                        magnetic(i) = FieldStorage::Vector(0.0);
                        return;
                    }
                    const FieldStorage::Vector l = (positions(i) - origin) * inverseSpacing + 0.5;
                    const ippl::Vector<int, 3> index   = l;
                    const FieldStorage::Vector whi     = l - index;
                    const FieldStorage::Vector wlo     = 1.0 - whi;
                    const ippl::Vector<size_t, 3> args = index - first + ghosts;
                    electric(i)                        = ippl::detail::gatherFromField(
                            std::make_index_sequence<8>{}, electricGrid, wlo, whi, args);
                    magnetic(i) = ippl::detail::gatherFromField(
                            std::make_index_sequence<8>{}, magneticGrid, wlo, whi, args);
                });
        IpplTimings::stopTimer(gatherTimer);
    }

    void CartesianPIC3DAlgorithm::dumpChargeDensity(
            const std::string& prefix, const std::vector<std::string>& headers) {
        if (ippl::Comm->size() != 1) {
            return;
        }
        if (!chargeSnapshot_m.has_value()) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::dumpChargeDensity",
                    "Charge-density diagnostics require captureChargeDensity on the preceding "
                    "solve.");
        }
        auto& rho          = *chargeSnapshot_m;
        const auto owned   = rho.getLayout().getLocalNDIndex();
        const int halo     = rho.getNghost();
        const auto origin  = fieldStorage_m->mesh().getOrigin();
        const auto spacing = fieldStorage_m->mesh().getMeshSpacing();
        if (Options::enableHDF5 && !Options::asciidump) {
            const auto moments =
                    opalx::moments::compute(*primary_m, opalx::moments::Moment::MeanPosition);
            H5BeamBeamDiagnosticsWriter::StepMetadata metadata;
            metadata.globalStep          = static_cast<long long>(diagnosticStep_m);
            metadata.time                = diagnosticTime_m;
            metadata.pathLengthS         = primary_m->get_sPos();
            metadata.particleTotalNum    = static_cast<long long>(primary_m->getTotalNum());
            metadata.particleTotalCharge = primary_m->getTotalCharge();
            metadata.fieldStage          = "normalized_primary_rho_before_solve";
            for (unsigned d = 0; d < 3; ++d) {
                metadata.shape[d]   = static_cast<h5_int64_t>(fieldStorage_m->layoutExtents()[d]);
                metadata.origin[d]  = origin[d];
                metadata.spacing[d] = spacing[d];
                metadata.particleMeanR[d] = moments.meanR()[d];
            }
            metadata.particleMeanR[2] += metadata.pathLengthS;
            metadata.particleMeanS = metadata.particleMeanR[2];
            for (const auto& header : headers) {
                const auto equals = header.find('=');
                if (equals == std::string::npos) continue;
                const std::string key = header.substr(0, equals);
                std::string value     = header.substr(equals + 1);
                if (key == "coordinate_frame")
                    metadata.coordinateFrame = value;
                else if (key == "snapshot_kind")
                    metadata.snapshotKind = value;
                else if (key == "interaction_window_active") {
                    metadata.interactionWindowActive = value == "1" || value == "TRUE";
                } else {
                    for (auto& character : value) {
                        if (character == '(' || character == ')' || character == ',')
                            character = ' ';
                    }
                    std::istringstream input(value);
                    if (key == "global_step")
                        input >> metadata.globalStep;
                    else if (key == "time")
                        input >> metadata.time;
                    else if (key == "path_length_s")
                        input >> metadata.pathLengthS;
                    else if (key == "interaction_point_s")
                        input >> metadata.interactionPointS;
                    else if (key == "interaction_point_local_z")
                        input >> metadata.interactionPointLocalZ;
                    else if (key == "particle_total_num")
                        input >> metadata.particleTotalNum;
                    else if (key == "particle_total_charge")
                        input >> metadata.particleTotalCharge;
                    else if (key == "ip_element_s_range") {
                        input >> metadata.beamBeamSRange[0] >> metadata.beamBeamSRange[1];
                    }
                }
            }
            const auto filename = H5BeamBeamDiagnosticsWriter::makeOutputFileName(
                    OpalData::getInstance()->getInputBasename(), "RHO", "scalar", prefix);
            H5BeamBeamDiagnosticsWriter::writeScalarQuantity(
                    filename, prefix.empty() ? "RHO" : prefix, metadata, rho);
            return;
        }
        const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rho.getView());
        std::ostringstream name;
        name << "data/" << OpalData::getInstance()->getInputBasename() << "-RHO_scalar";
        if (!prefix.empty()) name << '-' << prefix;
        name << '-' << std::setfill('0') << std::setw(6) << diagnosticSolveCount_m << ".dat";
        std::filesystem::create_directories(std::filesystem::path(name.str()).parent_path());
        std::ofstream output(name.str());
        if (!output) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::dumpChargeDensity",
                    "Cannot open charge-density diagnostic output.");
        }
        output << std::setprecision(17) << "# RHO scalar data on grid\n"
               << "# origin= " << origin << " h= " << spacing << " nghosts=" << halo << '\n';
        for (const auto& header : headers) {
            output << "# " << header << '\n';
        }
        output << "# field_stage=normalized_primary_rho_before_solve\n";
        output << "# i j k x[m] y[m] z[m] normalized_rho\n";
        for (int i = 0; i < owned[0].length(); ++i) {
            for (int j = 0; j < owned[1].length(); ++j) {
                for (int k = 0; k < owned[2].length(); ++k) {
                    output << i << ' ' << j << ' ' << k << ' '
                           << origin[0] + (owned[0].first() + i) * spacing[0] << ' '
                           << origin[1] + (owned[1].first() + j) * spacing[1] << ' '
                           << origin[2] + (owned[2].first() + k) * spacing[2] << ' '
                           << host(i + halo, j + halo, k + halo) << '\n';
                }
            }
        }
    }

    CartesianPIC3DAlgorithm::SolvePlan CartesianPIC3DAlgorithm::makeSolvePlan(
            std::size_t step) const {
        SolvePlan plan;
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
        return plan;
    }

    CartesianPIC3DAlgorithm::PassProperties CartesianPIC3DAlgorithm::passProperties(
            PassKind pass, double planeZ, bool binned) {
        using DepositKind = ParticleMeshTransfer::DepositKind;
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
                return {.shiftedGreen = true,
                        .magneticSign = -1.0,
                        .sourceRule   = FieldSourceRule::ShiftedGreenImageZ,
                        .label        = "shifted-green"};
        }
        throw OpalException("CartesianPIC3DAlgorithm::passProperties", "Unknown solve pass.");
    }

    SpaceChargeSolveResult CartesianPIC3DAlgorithm::solve(const SpaceChargeSolveContext& context) {
        SpaceChargeSolveResult result;
        diagnosticStep_m = context.stepState().step;
        ++diagnosticSolveCount_m;
        diagnosticTime_m = context.stepState().time;
        chargeSnapshot_m.reset();
        depositedCharge_m.reset();
        if (beamBeamPolicy_m.has_value()) {
            depositedCharge_m = 0.0;
            relativisticFieldComposer_m.clearAccumulation(*fieldStorage_m);
        }
        const SolvePlan plan = makeSolvePlan(context.stepState().step);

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
        if (beamBeamPolicy_m.has_value() && beamBeamPolicy_m->copyActive && !fixedDomain) {
            throw OpalException(
                    "CartesianPIC3DAlgorithm::solve",
                    "A copied BeamBeam primary requires a fixed domain symmetric about the IP.");
        }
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
            // BeamBeam freezes its interaction mesh for source/copy composition and witness
            // gathers. The domain updater already suppresses ORB for every fixed-domain call;
            // retain master's periodic-box exception for ordinary fixed-domain solves.
            if (config_m.repartitionFrequency != 0 && config_m.periodicBox <= 0.0
                && !beamBeamPolicy_m.has_value()) {
                throw OpalException(
                        "CartesianPIC3DAlgorithm::solve",
                        "ORB redistribution must be disabled while fixed Cartesian bounds set on "
                        "the bunch are active.");
            }
        }
        clearSelfFields(*primary_m);
        // Skip trivial self-fields before a collapsed domain can violate P3M's overlap cutoff.
        // Fixed bounds remain valid and must still be applied.
        if (fixedDomain || primary_m->getTotalNum() > 1) {
            // A NONE solve needs no beam axes. Roundoff in a rotation and its inverse
            // can put a newborn just outside the RF entrance before the first RK stage.
            // Keep both layout updates and ORB, using tracker coordinates for emission.
            const bool preserveBirthPlane = context.stepState().emissionActive && !fixedDomain
                                            && poissonSolver_m->capabilities().isNoOp;
            if (!preserveBirthPlane) enterSolveFrame(context.stepState().frames, *primary_m);
            result.redistributions += domainUpdater_m.updateForSolve(
                    DomainCoordinateFrame::Beam, context, plan.activeDirichletPlane,
                    fixedDomain ? &*fixedState : nullptr, *fieldStorage_m, *poissonSolver_m,
                    config_m.periodicBox > 0.0 && !beamBeamPolicy_m.has_value());

            solveInBeamFrame(context, plan, result);

            if (!preserveBirthPlane) leaveSolveFrame(context.stepState().frames, *primary_m);
        }
        if (!fixedDomain) {
            result.redistributions += domainUpdater_m.updateForSolve(
                    DomainCoordinateFrame::Reference, context, plan.activeDirichletPlane, nullptr,
                    *fieldStorage_m, *poissonSolver_m);
        }
        return result;
    }

    void CartesianPIC3DAlgorithm::solveInBeamFrame(
            const SpaceChargeSolveContext& context, const SolvePlan& plan,
            SpaceChargeSolveResult& result) {
        Inform m("CartesianPIC3DAlgorithm::solveInBeamFrame");
        if (beamBeamPolicy_m.has_value()) {
            // Layout refresh may have reallocated accumulators since entry to solve().
            relativisticFieldComposer_m.clearAccumulation(*fieldStorage_m);
        }
        const auto& poissonCapabilities = poissonSolver_m->capabilities();
        if (poissonCapabilities.isNoOp) {
            m << level5 << "Skipping scatter/gather and space-charge computation for NONE solver."
              << endl;
            return;
        }

        // The global count handles early-emission ranks that own no particles.
        if (primary_m->getTotalNum() <= 1) {
            return;
        }
        if (beamBeamPolicy_m.has_value() && !beamBeamPolicy_m->primaryActive
            && !beamBeamPolicy_m->copyActive) {
            return;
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
    }

    void CartesianPIC3DAlgorithm::solveWholeBunch(
            const SpaceChargeSolveContext& context, const SolvePlan& plan,
            SpaceChargeSolveResult& result) {
        result.reportedBins = 1;

        const bool accumulatePasses = plan.passCount > 1 || beamBeamPolicy_m.has_value();
        if (accumulatePasses) {
            relativisticFieldComposer_m.clearAccumulation(*fieldStorage_m);
        }
        for (std::size_t index = 0; index < plan.passCount; ++index) {
            solvePass(context, plan, nullptr, plan.passes[index], result);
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

            for (std::size_t index = 0; index < plan.passCount; ++index) {
                solvePass(context, plan, &*unit, plan.passes[index], result);
            }
        }

        relativisticFieldComposer_m.gatherAccumulated(
                particleMeshTransfer_m, primary_m->E, primary_m->B, primary_m->R, *fieldStorage_m);
        // Add particle fields after the final gather so replacement gathering cannot erase them.
        // The particle stage uses each source's own velocity instead of the bin rest frames and
        // runs once for all bins. Image charges receive no short-range correction, as in the
        // whole-bunch solve.
        if (shortRangeInteraction_m.has_value()) {
            P3MShortRangeInteraction::addMovingSourceField(*primary_m);
        }
        if (config_m.binning->tablePrintFrequency > 0
            && step % static_cast<long long>(config_m.binning->tablePrintFrequency) == 0) {
            printBinStatsTable();
        }
    }

    void CartesianPIC3DAlgorithm::solvePass(
            const SpaceChargeSolveContext& context, const SolvePlan& plan,
            const ParticleBinType* unit, PassKind pass, SpaceChargeSolveResult& result) {
        const double planeZ         = plan.activeDirichletPlane.planeZ;
        const PassProperties policy = passProperties(pass, planeZ, unit != nullptr);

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
            double measuredCharge = 0.0;
            particleMeshTransfer_m.depositCharge(
                    *primary_m, *fieldStorage_m, policy.depositKind,
                    ParticleMeshTransfer::Selection::direct(0, primary_m->getLocalNum()),
                    normalization, policy.imagePolicy,
                    beamBeamPolicy_m.has_value() ? &measuredCharge : nullptr);
            if (beamBeamPolicy_m.has_value()) {
                *depositedCharge_m += measuredCharge
                                      * (static_cast<int>(beamBeamPolicy_m->primaryActive)
                                         + static_cast<int>(beamBeamPolicy_m->copyActive));
            }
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
            shift[2]                          = 2.0 * gamma * (zCenter - planeZ);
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
            m << ", plane=" << planeZ << ", shift_z=" << (*poissonRequest.greenFunctionShift)[2];
        }
        if (poissonRequest.p3mCutoff.has_value()) {
            m << ", rcut=" << *poissonRequest.p3mCutoff;
        }
        m << endl;

        if (beamBeamPolicy_m.has_value() && beamBeamPolicy_m->captureChargeDensity) {
            // OPEN writes its potential into rho. Preserve only explicitly requested snapshots.
            chargeSnapshot_m.emplace(fieldStorage_m->chargeDensity().deepCopy());
        }
        poissonSolver_m->solve(poissonRequest, {.suppressFieldDump = policy.suppressFieldDump});
        ++result.backendSolves;

        if (unit == nullptr && policy.dumpDirichletPlaneAfter) {
            dumpDirichletPlaneDiagnosticsIfRequested(context, "legacy", planeZ);
        }

        if (unit == nullptr && plan.passCount == 1 && !beamBeamPolicy_m.has_value()) {
            relativisticFieldComposer_m.gatherElectrostatic(
                    particleMeshTransfer_m, primary_m->E, primary_m->R, *fieldStorage_m);
        } else {
            RelativisticFieldComposerType::Policy compositionPolicy;
            if (unit != nullptr) {
                compositionPolicy.meanMomentum = unit->meanMomentum;
                compositionPolicy.gamma        = unit->gamma;
            }
            compositionPolicy.magneticSign = policy.magneticSign;
            compositionPolicy.sourceRule   = policy.sourceRule;

            // Shifted Green reuses the real-charge RHS. Its image sign enters through field
            // reflection and component signs here; negating rho would invert the image twice.
            if (!beamBeamPolicy_m.has_value() || beamBeamPolicy_m->primaryActive) {
                relativisticFieldComposer_m.accumulate(*fieldStorage_m, compositionPolicy);
            }
            if (beamBeamPolicy_m.has_value() && beamBeamPolicy_m->copyActive) {
                // Same charge and transverse velocity; reflect only z and longitudinal velocity.
                compositionPolicy.meanMomentum[2] = -compositionPolicy.meanMomentum[2];
                compositionPolicy.sourceRule      = FieldSourceRule::MirroredPrimaryZ;
                relativisticFieldComposer_m.accumulate(*fieldStorage_m, compositionPolicy);
            }
        }

        if (unit != nullptr) {
            mesh.setMeshSpacing(originalSpacing);
        }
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

        double measuredCharge = 0.0;
        particleMeshTransfer_m.depositCharge(
                *primary_m, *fieldStorage_m, pass.depositKind, unit.depositSelection(),
                normalization, pass.imagePolicy,
                beamBeamPolicy_m.has_value() ? &measuredCharge : nullptr);
        if (beamBeamPolicy_m.has_value()) {
            *depositedCharge_m += measuredCharge
                                  * (static_cast<int>(beamBeamPolicy_m->primaryActive)
                                     + static_cast<int>(beamBeamPolicy_m->copyActive));
        }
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
