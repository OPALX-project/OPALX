/**
 * @file ParallelTracker.cpp
 * @brief Implementation of ParallelTracker (OPAL-T time-based parallel tracker).
 *
 * @copyright Copyright (c) 200x - 2014, Christof Kraus, Paul Scherrer Institut, Villigen PSI,
 * Switzerland
 * @copyright 2015 - 2016, Christof Metzger-Kraus, Helmholtz-Zentrum Berlin, Germany
 * @copyright 2017 - 2020, Christof Metzger-Kraus
 *
 * All rights reserved. This file is part of OPAL.
 *
 * OPAL is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * You should have received a copy of the GNU General Public License
 * along with OPAL. If not, see https://www.gnu.org/licenses/.
 */
#include "Algorithms/ParallelTracker.h"
#include "AbsBeamline/ScalingFFAMagnet.h"
#include "AbsBeamline/VariableRFCavity.h"

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "Algorithms/BorisMidpoint.h"
#include "Algorithms/DirectedTurnCounter.h"
#include "Algorithms/ExperimentalBoundarySample.h"
#include "Algorithms/Matrix.h"
#include "Algorithms/PassiveRingProbe.h"
#include "Algorithms/TrackReferenceStep.h"
#include "BasicActions/DumpEMFields.h"
#include "Structure/MeshGenerator.h"

#include "AbstractObjects/OpalData.h"
#include "Algorithms/CavityAutophaser.h"
#include "Algorithms/OrbitThreader.h"
#include "BasicActions/Option.h"

#include "Beamlines/Beamline.h"
#include "Beamlines/FlaggedBeamline.h"
#include "Distribution/Distribution.h"
#include "Physics/Units.h"

#include "Processes/GlobalProcesses/GlobalProcess.h"

#include "SpaceCharge/SpaceChargeSolver.h"

#include "Structure/BoundaryGeometry.h"
#include "Structure/BoundingBox.h"
#include "Structure/CheckpointFile.h"
#include "Utilities/DiagnosticOutput.h"
#include "Utilities/ExternalFieldTiming.h"
#include "Utilities/FieldEvaluationTime.h"
#include "Utilities/LogicalError.h"
#include "Utilities/OpalException.h"
#include "Utilities/Options.h"
#include "Utilities/Timer.h"
#include "Utilities/TrackingTiming.h"
#include "Utilities/Util.h"

#include "AbsBeamline/PluginElement.h"
#include "AbsBeamline/VerticalFFAMagnet.h"

extern Inform* gmsg;

using opalx::moments::Moment;

namespace {
    /// Project the bunch-frame box onto the local z axis [m], padding for boundary roundoff.
    std::pair<double, double> longitudinalBounds(
            const CoordinateSystemTrafo& toLocal, const Vector_t<double, 3>& minimum,
            const Vector_t<double, 3>& maximum) {
        const auto rotation = toLocal.getRotationMatrix();
        const auto origin   = toLocal.getOrigin();
        // A rigid transform is affine, so its local z extrema are at opposite corners.
        Vector_t<double, 3> lower, upper;
        double scale = 1.0;
        for (unsigned dim = 0; dim < 3; ++dim) {
            const bool forward = rotation(2, dim) >= 0.0;
            lower(dim)         = forward ? minimum(dim) : maximum(dim);
            upper(dim)         = forward ? maximum(dim) : minimum(dim);
            scale              = std::max(
                    {scale, std::abs(minimum(dim)), std::abs(maximum(dim)), std::abs(origin(dim))});
        }
        const double margin = 64 * std::numeric_limits<double>::epsilon() * scale;
        return {toLocal.transformTo(lower)(2) - margin, toLocal.transformTo(upper)(2) + margin};
    }

    /// Conservative overlap with a field's longitudinal support at one stage. Element
    /// kernels enforce the exact support, including any transverse aperture.
    bool fieldMayIntersect(
            const ElementBase& element, const CoordinateSystemTrafo& toLocal,
            const Vector_t<double, 3>& minimum, const Vector_t<double, 3>& maximum) {
        if (element.getType() == ElementType::CYCLOTRONSECTOR)
            return device_external::cyclotronSectorMayIntersect(
                    element.getGeometry(), toLocal, minimum, maximum);

        const auto [zMin, zMax] = longitudinalBounds(toLocal, minimum, maximum);
        if (const auto* ffa = dynamic_cast<const ScalingFFAMagnet*>(&element)) {
            // The FFA acceptance is cylindrical. Its maximum radius also bounds |local z|.
            const double radius = ffa->getConfig().rMax_m;
            return zMax >= -radius && zMin <= radius;
        }
        double begin = 0.0, end = 0.0;
        element.getFieldExtent(begin, end);
        const auto& geometry = element.getGeometry();
        if (std::abs(geometry.getCurvature()) <= 1.0e-15) return zMax >= begin && zMin <= end;

        // Sector field extents are in arc length, not entrance-frame z. Bound the
        // upstream fringe, arc body and downstream fringe by their tangent planes.
        const double length = geometry.getElementLength();
        const auto [exitMin, exitMax] =
                longitudinalBounds(geometry.getEdgeToEnd() * toLocal, minimum, maximum);
        const bool entrance = begin <= 0.0 && zMax >= begin && zMin <= 0.0;
        const bool body     = end >= 0.0 && zMax >= 0.0 && exitMin <= 0.0;
        const bool exit = end >= length && zMax >= 0.0 && exitMax >= 0.0 && exitMin <= end - length;
        return entrance || body || exit;
    }

    std::string getRingProgressString(double pathLength, double circumference) {
        const double completedTurns = std::floor(pathLength / circumference);
        double pathInTurn           = std::fmod(pathLength, circumference);
        if (pathInTurn < 0.0) {
            pathInTurn += circumference;
        }
        const double angleDegrees = 360.0 * pathInTurn / circumference;

        std::ostringstream progress;
        progress << "Turn " << static_cast<long long>(completedTurns) + 1
                 << ", angle=" << std::fixed << std::setprecision(3) << angleDegrees << " [deg]";
        return progress.str();
    }
}  // namespace

// --- Constructors ---

/**
 * @brief Construct tracker from a beamline only (see class constructor overload).
 */
ParallelTracker::ParallelTracker(const Beamline& beamline, bool revBeam)
    : Tracker(beamline, revBeam, false),
      itsDataSink_m(),
      spaceChargeSolver_m(nullptr),
      dirichletPlane_m(),
      spaceChargeContainerActivity_m(),
      itsOpalBeamline_m(beamline.getOrigin3D(), beamline.getInitialDirection()),
      globalEOL_m(false),
      sStart_m(0.0),
      ringPeriod_m(0.0),
      dtCurrentTrack_m(0.0),
      restarting_m(false),
      restartGlobalStep_m(0),
      restartDt_m(0.0),
      restartPosition_m({0, 0}),
      timeIntegrationTimer1_m(IpplTimings::getTimer("TIntegration1")),
      timeIntegrationTimer2_m(IpplTimings::getTimer("TIntegration2")),
      fieldEvaluationTimer_m(IpplTimings::getTimer("External field eval")),
      PluginElemTimer_m(IpplTimings::getTimer("PluginElements")),
      OrbThreader_m(IpplTimings::getTimer("OrbThreader")) {
    external_field_timing::initialize();
}

/**
 * @brief Construct tracker with bunch, data sink, z-segments, and optional emitters.
 */
ParallelTracker::ParallelTracker(
        const Beamline& beamline, PartBunch_t& bunch,
        opalx::spacecharge::SpaceChargeSolver& spaceChargeSolver,
        opalx::spacecharge::DirichletPlaneConfig dirichletPlane, DataSink* ds, bool revBeam,
        const std::vector<unsigned long long>& maxSteps, double sStart,
        const std::vector<double>& sStop, const std::vector<double>& dt,
        const std::vector<std::vector<std::shared_ptr<SamplingBase>>>& emittingSamplers,
        bool restarting, unsigned long long restartGlobalStep, double restartDt,
        StepSizeConfig::ResumePosition restartPosition, double ringPeriod)
    : Tracker(beamline, bunch, revBeam, false),
      itsDataSink_m(ds),
      spaceChargeSolver_m(&spaceChargeSolver),
      dirichletPlane_m(std::move(dirichletPlane)),
      spaceChargeContainerActivity_m(),
      itsOpalBeamline_m(beamline.getOrigin3D(), beamline.getInitialDirection()),
      globalEOL_m(false),
      sStart_m(sStart),
      ringPeriod_m(ringPeriod),
      dtCurrentTrack_m(0.0),
      emittingSamplers_m(emittingSamplers),
      restarting_m(restarting),
      restartGlobalStep_m(restartGlobalStep),
      restartDt_m(restartDt),
      restartPosition_m(restartPosition),
      timeIntegrationTimer1_m(IpplTimings::getTimer("TIntegration1")),
      timeIntegrationTimer2_m(IpplTimings::getTimer("TIntegration2")),
      fieldEvaluationTimer_m(IpplTimings::getTimer("External field eval")),
      OrbThreader_m(IpplTimings::getTimer("OrbThreader")) {
    external_field_timing::initialize();
    for (unsigned int i = 0; i < sStop.size(); ++i) {
        stepSizes_m.push_back(dt[i], sStop[i], maxSteps[i]);
    }

    stepSizes_m.sortAscendingSStop();
    stepSizes_m.resetIterator();
    initializeSpaceChargeContainerActivity();
}

/**
 * @copybrief ParallelTracker::~ParallelTracker
 */
ParallelTracker::~ParallelTracker() {}

void ParallelTracker::initializeSpaceChargeContainerActivity() {
    const auto& particleContainers = itsBunch_m->getParticleContainers();
    spaceChargeContainerActivity_m.assign(particleContainers.size(), 0);
    for (const auto& container : particleContainers) {
        if (!container) {
            throw OpalException(
                    "ParallelTracker::initializeSpaceChargeContainerActivity",
                    "Cannot track space charge for a null particle container.");
        }
    }
}
// --- Visit functions ---

/**
 * @copybrief ParallelTracker::visitElementBase
 */
void ParallelTracker::visitElementBase(const ElementBase& comp) {
    if (comp.getType() == ElementType::LASER) {
        throw LogicalError(
                "ParallelTracker::visitElementBase()",
                "Tracking of the \"LASER\" element is not implemented yet.");
    }
    Tracker::visitElementBase(comp);
}

void ParallelTracker::visitLaser(const Laser&) {
    throw LogicalError(
            "ParallelTracker::visitLaser()",
            "Tracking of the \"LASER\" element is not implemented yet.");
}

/**
 * @brief Iterate beamline elements and dispatch into OpalBeamline.
 * @param bl Flagged beamline whose elements are visited.
 */
void ParallelTracker::visitBeamline(const Beamline& bl) {
    const FlaggedBeamline* fbl = static_cast<const FlaggedBeamline*>(&bl);
    /*
    if (fbl->getRelativeFlag()) {
        OpalBeamline stash(fbl->getOrigin3D(), fbl->getInitialDirection());
        stash.swap(itsOpalBeamline_m);
        fbl->iterate(*this, false);
        itsOpalBeamline_m.prepareSections();
        itsOpalBeamline_m.compute3DLattice();
        stash.merge(itsOpalBeamline_m);
        stash.swap(itsOpalBeamline_m);
    } else {
        fbl->iterate(*this, false);
    }
    */
    fbl->iterate(*this, false);
}

// --- execute() ---

/**
 * @copybrief ParallelTracker::execute
 */
void ParallelTracker::execute() {
    using tracking_timing::Region;
    using tracking_timing::Stage;
    tracking_timing::initialize();
    Region setupProfile(Stage::Setup);
    Inform m("ParallelTracker::execute");
    if (external_field_timing::enabled())
        m << level1
          << "External-field profiling enabled: completed-device stage timers with "
             "Kokkos fences (OPALX_PROFILE_EXTERNAL_FIELDS=1)."
          << endl;
    if (tracking_timing::enabled())
        m << level1
          << "Tracking profiling enabled: completed-device scopes (OPALX_PROFILE_TRACKING=1)."
          << endl;
    terminalStepDt_m = 0;
    cyclotronBunchLattice_m.reset();
    auto preparationState = OpalData::getInstance()->enterPreparationState();
    StepSizeConfig::ResumePosition restartPosition{0, 0};
    if (restarting_m) {
        restartPosition = restartPosition_m;
        stepSizes_m.advanceToResumePosition(restartPosition);
        if (!stepSizes_m.reachedEnd()) {
            const double configuredDt = stepSizes_m.getdT();
            const double tolerance    = 100.0 * std::numeric_limits<double>::epsilon()
                                     * std::max(
                                             {std::abs(configuredDt), std::abs(restartDt_m),
                                              std::numeric_limits<double>::min()});
            if (std::abs(configuredDt - restartDt_m) > tolerance) {
                throw OpalException(
                        "ParallelTracker::execute",
                        "restart input changes the time-step schedule at the checkpointed global "
                        "step");
            }
        }
        m << level2 << "Restart global step " << restartGlobalStep_m << " resumes step-size "
          << "segment " << restartPosition.segment << " with "
          << restartPosition.stepsCompletedInSegment << " completed steps in that segment." << endl;
    }

    // Restart/follow-up state is process-wide so every output-producing element can select append
    // semantics before the beamline is prepared and its writers are initialized.
    if (restarting_m || OpalData::getInstance()->hasPriorTrack()) {
        OpalData::getInstance()->setOpenMode(OpalData::OpenMode::APPEND);
    }

    // PartBunch::resetPcActive() ran in the constructor while containers were still empty
    // (allocate-then-destroy for capacity). Initial particles are loaded later in TrackRun
    // without refreshing these flags, so reference updates must not skip all containers.
    if (!restarting_m || restartPosition.stepsCompletedInSegment == 0) {
        itsBunch_m->resetPcActive();
    }
    activateEmittingContainers(itsBunch_m->getT());

    // Initialize the Boris particle pusher
    BorisPusher pusher;
    m << level3 << "Initialized Boris pusher." << endl;

    // Ensure the time step is positive for the setup phase
    itsBunch_m->setdT(std::abs(itsBunch_m->getdT()));

    // Populate the OpalBeamline and calculate coordinate transformations
    prepareSections();
    if (collectiveRK4_m) {
        if (hasCyclotronGaps()) {
            throw OpalException(
                    "ParallelTracker::execute", "Collective RK4 does not step SINGLEGAP events.");
        }
        if (rk4StageSolves_m) {
            m << level1 << "* Collective RK4 with a fresh RZ solve at each of four stages." << endl;
        } else {
            m << level1 << "* Collective RK4 bunch tracking with a held self-field." << endl;
        }
    }
    if (restarting_m) {
        restoreCavityPhases();
    }

    // Build per-run behavior through the generic element interaction contract.
    // The tracker does not inspect concrete element types here.
    elementInteractions_m.initialize(itsOpalBeamline_m.getElements());
    if (collectiveRK4_m && elementInteractions_m.size() != 0) {
        throw OpalException(
                "ParallelTracker::execute",
                "Collective RK4 does not support element interactions such as BEAMBEAM.");
    }
    if (elementInteractions_m.size() != 0 && (ringPeriod_m > 0.0 || requestedTurns_m != 0)) {
        throw OpalException(
                "ParallelTracker::execute",
                "BEAMBEAM supports one interaction in a single-pass LINE only; "
                "RING/TURNS tracking cannot reuse a completed collective interaction.");
    }

    if (!probeConfigs_m.empty()) {
        if (restarting_m || OpalData::getInstance()->hasPriorTrack())
            throw OpalException(
                    "PROBE", "PROBE does not yet support restart or tracking continuation.");
        bool cyclotron = false;
        for (const auto& element : itsOpalBeamline_m.getElements())
            cyclotron |= element->getType() == ElementType::CYCLOTRONSECTOR;
        if ((!cyclotron && ringPeriod_m <= 0) || !tuneInitial_m.empty())
            throw OpalException(
                    "PROBE",
                    "PROBE requires cyclotron-sector or RING particle tracking; "
                    "spectral-tune trial tracking is unsupported.");
        // Segments are explicit laboratory observers, not repeated magnetic
        // elements. FFA reuses the same crossing/history/output path. Its ring
        // centre need not be the lab origin, so only cyclotron tracking enables
        // the legacy lab-origin radial summaries.
        for (auto& config : probeConfigs_m)
            config.radialSummaries = cyclotron;
    }

    // Select the minimal time step from the configuration
    double minTimeStep = stepSizes_m.getMinTimeStep();
    m << level3 << "Selected minimum time step from configuration: " << minTimeStep << endl;

    // Activate all beamline elements (sets ElementBase::online_m = true)
    itsOpalBeamline_m.activateElements();
    m << level3 << "Activated all beamline elements." << endl;

    if (!tuneInitial_m.empty()) {
        if (ippl::Comm->size() != 1 || itsBunch_m->getNumParticleContainers() != 1)
            throw OpalException("SpectralTunes", "Spectral tunes require one rank and one beam.");
        SpectralTunes::run(
                itsOpalBeamline_m, *itsBunch_m->getParticleContainer(0)->getReference(),
                tuneInitial_m, tuneSettings_m, OpalData::getInstance()->getInputBasename());
        return;
    }

    // A fresh run derives each reference pose from its initial distribution. A restart must keep
    // the per-container reference pose and reference-to-lab transform stored in the checkpoint.
    const auto& particleContainers = itsBunch_m->getParticleContainers();
    // Validate immutable RF transport requirements once, before reference trials
    // or particle stepping. The actual host/device choice may still follow N(t).
    prepareCyclotronTransport();
    if (!restarting_m) {
        if (initialOrbit_m) itsBunch_m->setT(initialOrbit_m->time);
        CoordinateSystemTrafo beamlineToLab = itsOpalBeamline_m.getCSTrafoLab2Local().inverted();
        for (size_t ci = 0; ci < particleContainers.size(); ++ci) {
            const auto& pc = particleContainers[ci];
            if (!pc || itsBunch_m->isFollower(ci)) {
                continue;  // a decay daughter container takes its root's reference below
            }
            if (!pc->getReference()) {
                throw OpalException(
                        "ParallelTracker::execute",
                        "Particle container has null PartData reference during lab-frame init.");
            }
            if (initialOrbit_m) {
                // Generated particles already carry orbit-local positions and full momenta.
                // Change their frame once; preserve the solved reference independently of
                // finite-sample centroid offsets. Subsequent kernels use the normal frame path.
                pc->setToLabTrafo(initialOrbit_m->frame().inverted());
                pc->getRefPartR() = initialOrbit_m->position;
                pc->getRefPartP() = initialOrbit_m->momentum;
                continue;
            }
            pc->setToLabTrafo(beamlineToLab);

            // Resolve the reference particle's pose in the beamline frame. Position and
            // momentum follow the same 3-tier rule: the bunch mean when particles already
            // exist; otherwise the input-specified emission offsets (R0, P0) reported by
            // the sampler; otherwise the design pose (lattice origin, beta*gamma along +z).
            Vector_t<double, 3> refR = 0.0;
            Vector_t<double, 3> refP = 0.0;
            if (pc->getTotalNum() > 0) {
                const auto moments =
                        opalx::moments::compute(*pc, Moment::MeanPosition | Moment::MeanMomentum);
                refR = moments.meanR();
                refP = moments.meanP();
            } else {
                // Empty container (e.g. an emitted distribution before its first emission):
                // the bunch mean is undefined, so take the emission offsets from the sampler.
                bool useSamplerPosition         = false;
                bool useSamplerMomentum         = false;
                Vector_t<double, 3> samplerRefR = 0.0;
                Vector_t<double, 3> samplerRefP = 0.0;
                if (ci < emittingSamplers_m.size()) {
                    for (const auto& sampler : emittingSamplers_m[ci]) {
                        if (!sampler) {
                            continue;
                        }
                        if (!useSamplerMomentum && sampler->hasInitialReferenceMomentum()) {
                            samplerRefP        = sampler->getInitialReferenceMomentum();
                            useSamplerMomentum = true;
                        }
                        if (!useSamplerPosition && sampler->hasInitialReferencePosition()) {
                            samplerRefR        = sampler->getInitialReferencePosition();
                            useSamplerPosition = true;
                        }
                    }
                }

                // Position: emission offset R0, else the lattice origin.
                refR = useSamplerPosition ? samplerRefR : Vector_t<double, 3>(0.0);

                // Momentum: emission offset P0, else the design beta*gamma along +z.
                if (useSamplerMomentum) {
                    if (dot(samplerRefP, samplerRefP) <= 0.0) {
                        throw OpalException(
                                "ParallelTracker::execute",
                                "Sampler-provided initial reference momentum is zero.");
                    }
                    refP = samplerRefP;
                } else {
                    const PartData& pref = *pc->getReference();
                    const double P0      = pref.getP() / pref.getM();  // beta*gamma from BEAM pc
                    refP                 = Vector_t<double, 3>(0.0, 0.0, P0);
                }
            }

            // A file distribution with PC, ENERGY or GAMMA on BEAM takes that momentum along
            // REFDIRECTION. The mean of a wide angular spread is much shorter than the particle
            // momenta.
            if (ci < beamReferenceMomenta_m.size() && beamReferenceMomenta_m[ci]) {
                refP = *beamReferenceMomenta_m[ci];
            }

            pc->getRefPartR() = beamlineToLab.transformTo(refR);
            pc->getRefPartP() = beamlineToLab.rotateTo(refP);
        }

        m << level4
          << "Transformed reference particle position and momentum to lab frame (all containers)."
          << endl;

        // Integrate reference orbits forward until all container path lengths reach sStart_m.
        findStartPositions(pusher);
        stepSizes_m.advanceToPos(sStart_m);
    } else {
        stepSizes_m.advanceToIndex(restartPosition.segment);
    }
    // Decay daughter containers use their root's reference particle, frame and path length.
    // Copy them after the start search, and after a restart in case the checkpoint differs.
    copyFollowerReferences();

    if (stepSizes_m.reachedEnd()) {
        *gmsg << level1 << "* Checkpoint is already at the end of the configured tracking "
              << "schedule; no integration steps remain." << endl;
        itsOpalBeamline_m.switchElementsOff();
        Kokkos::fence();
        return;
    }

    // Global spatial bounds: union over all containers
    Vector_t<double, 3> rmin(0.0), rmax(0.0);
    if (itsBunch_m->getTotalNumAllContainers() > 0) {
        computeInitialBounds(rmin, rmax);
        m << level4 << "Initial bunch bounds:\n"
          << "  rmin = " << rmin << "\n"
          << "  rmax = " << rmax << endl;
    }

    // Print reference particle information for all containers
    printInitialContainerRefs(m);

    // Start timing for the OrbitThreader section
    IpplTimings::startTimer(OrbThreader_m);

    // Flags to control phase space and statistics dumping for the initial step
    bool const psDump0   = 0;
    bool const statDump0 = 0;

    // Write initial phase space and statistics
    writePhaseSpace(itsBunch_m->getGlobalTrackStep(), psDump0, statDump0);
    m << level2 << "Dump initial phase space done." << endl;

    // Create one OrbitThreader per container, each threaded with its own reference orbit.
    // The first container (container 0 in the normal case) is the design beam and runs
    // the full pass (autophasing, design energy, geometry dumps); the rest build only
    // their own map and reuse that shared element state, so the design beam threads first.
    const size_t nContainers = itsBunch_m->getNumParticleContainers();
    if (requestedTurns_m) {
        if (nContainers != 1)
            throw OpalException(
                    "ParallelTracker", "Localized TURNS requires one particle container.");
        m << level1 << "TURNS: directed return counting with ordinary device Boris tracking."
          << endl;
        for (const auto& samplers : emittingSamplers_m)
            for (const auto& sampler : samplers)
                if (sampler && !sampler->isEmissionDone(itsBunch_m->getT()))
                    throw OpalException(
                            "ParallelTracker",
                            "Localized TURNS does not yet support ongoing emission.");
        for (const auto& element : itsOpalBeamline_m.getElements()) {
            const auto type = element->getType();
            if (type != ElementType::DRIFT && type != ElementType::MARKER
                && type != ElementType::MONITOR && type != ElementType::MULTIPOLE
                && type != ElementType::MULTIPOLET && type != ElementType::SBEND
                && type != ElementType::RBEND && type != ElementType::SOLENOID
                && type != ElementType::CYCLOTRONSECTOR && type != ElementType::SCALINGFFAMAGNET
                && dynamic_cast<const VariableRFCavity*>(element.get()) == nullptr)
                throw OpalException(
                        "ParallelTracker",
                        "Localized TURNS requires supported magnetic elements or "
                        "VARIABLE_RF_CAVITY; unsupported element "
                                + element->getName());
        }
    }
    std::vector<std::shared_ptr<OrbitThreader>> oths(nContainers);
    if (nContainers > 0 && !itsBunch_m->usesIndependentOrbitThreader(0)) {
        throw OpalException(
                "ParallelTracker::execute",
                "Primary container 0 must construct the design OrbitThreader; "
                "ORBITTHREADER=FALSE is supported only for secondary beams.");
    }
    bool designBeamAssigned = false;
    std::vector<std::unique_ptr<DirectedTurnCounter>> turnCounters(nContainers);
    if (kineticEnergyStop_m > 0 && (!hasCyclotronGaps() || nContainers != 1))
        throw OpalException(
                "ParallelTracker", "EKINSTOP requires the single-container cyclotron gap path.");
    for (size_t ci = 0; ci < nContainers; ++ci) {
        const auto& pc = itsBunch_m->getParticleContainer(ci);
        if (!pc || !pc->getReference() || itsBunch_m->isFollower(ci)) {
            continue;  // a decay daughter container uses its root's orbit, set below
        }
        if (!itsBunch_m->usesIndependentOrbitThreader(ci)) {
            m << level2 << "Container " << ci
              << " will reuse the primary design OrbitThreader element map." << endl;
            continue;
        }

        const bool isDesignBeam = !designBeamAssigned;
        if (kineticEnergyStop_m > 0
            && (std::sqrt(1 + dot(pc->getRefPartP(), pc->getRefPartP())) - 1)
                               * pc->getReference()->getM()
                       >= kineticEnergyStop_m)
            throw OpalException(
                    "ParallelTracker", "EKINSTOP must exceed the launch kinetic energy.");
        if (requestedTurns_m || kineticEnergyStop_m > 0) {
            turnCounters[ci] =
                    std::make_unique<DirectedTurnCounter>(pc->getRefPartR(), pc->getRefPartP());
        }
        designBeamAssigned = true;
        oths[ci]           = std::make_shared<OrbitThreader>(
                *pc->getReference(), pc->getRefPartR(), pc->getRefPartP(), pc->get_sPos(),
                -rmin(2),            // Negative minimum z bound
                itsBunch_m->getT(),  // Current bunch time
                minTimeStep,
                stepSizes_m,        // Step size configuration
                itsOpalBeamline_m,  // OpalBeamline object
                isDesignBeam, ringPeriod_m);
        oths[ci]->execute();
    }
    if (oths.empty() || !oths[0]) {
        throw OpalException(
                "ParallelTracker::execute",
                "The primary particle container requires an OrbitThreader.");
    }
    for (size_t ci = 1; ci < nContainers; ++ci) {
        if (!itsBunch_m->isFollower(ci) && !oths[ci] && itsBunch_m->getParticleContainer(ci)) {
            oths[ci] = oths[0];
        }
    }
    // Resolve independent roots first, including roots sharing the primary map,
    // so daughters also work when their root appears later in the container list.
    for (size_t ci = 0; ci < nContainers; ++ci) {
        if (itsBunch_m->isFollower(ci)) {
            oths[ci] = oths[itsBunch_m->getPcRoot(ci)];
        }
    }
    m << level4 << "Orbit threader execution done." << endl;
    // Spatial field selection belongs to compatible ring geometry, not to TURNS
    // or to a solver's ability to repeat an uncommitted midpoint solve.
    // General field-map/RF paths retain their existing device element kernels.
    bool emitted = true;
    for (const auto& samplers : emittingSamplers_m)
        for (const auto& sampler : samplers)
            if (sampler && !sampler->isEmissionDone(itsBunch_m->getT())) emitted = false;
    spatialRing_m = ringPeriod_m > 0 && !hasCyclotronGaps()
                    && device_external::Builder::supports(itsOpalBeamline_m);
    // Checkpoints currently persist the ordinary step duration, not a pending
    // subdivision schedule. Keep fresh checkpoint runs and their restarts on
    // the same fixed-step integration path.
    boundaryControlled_m =
            spatialRing_m && allowBoundaryControl_m && nContainers == 1 && !restarting_m
            && Options::checkpointFreq <= 0
            && !itsBunch_m->getBunchStateHandler()->fixedCartesianDomain().has_value() && emitted
            && !particleContainers.front()->hasSpin() && stepSizes_m.getdT() > 0;
    if (spatialRing_m) {
        deviceRingFields_m = device_external::Builder::build(itsOpalBeamline_m);
    }
    if (boundaryControlled_m) {
        // Explicit sandbox experiment only. Rank zero chooses the same immutable
        // ID predicate for all ranks; ordinary runs retain every particle.
        if (ippl::Comm->rank() == 0)
            boundaryControlStride_m = experimental_boundary::parseStride(
                    std::getenv("OPALX_TEST_BOUNDARY_CONTROL_STRIDE"));
        MPI_Bcast(
                &boundaryControlStride_m, 1, MPI_UNSIGNED_LONG_LONG, 0,
                ippl::Comm->getCommunicator());
        if (boundaryControlStride_m == 0)
            throw OpalException(
                    "ParallelTracker::execute",
                    "OPALX_TEST_BOUNDARY_CONTROL_STRIDE must be 0 or an unsigned power of two.");
        m << level1 << "Ring boundary control: synchronized ordinary Boris/PIC substeps." << endl;
        if (boundaryControlStride_m > 1) {
            const auto pc                    = itsBunch_m->getParticleContainer();
            const auto ids                   = pc->ID.getView();
            const auto stride                = boundaryControlStride_m;
            unsigned long long localSelected = 0, totalSelected = 0;
            Kokkos::parallel_reduce(
                    "Boris::countBoundarySample", pc->getLocalNum(),
                    KOKKOS_LAMBDA(size_t i, unsigned long long& count) {
                        if (experimental_boundary::selected(ids(i), stride)) ++count;
                    },
                    localSelected);
            ippl::Comm->allreduce(localSelected, totalSelected, 1, std::plus<unsigned long long>());
            m << level1 << "EXPERIMENTAL boundary sample: stride=" << stride
              << ", selected=" << totalSelected << ", reference=always; full bunch PIC/Boris."
              << endl;
        }
    } else if (spatialRing_m) {
        m << level1
          << "Ring tracking: spatial device field selection with fixed ordinary Boris/PIC steps. "
          << "Boundary refinement is disabled by:"
          << (Options::checkpointFreq > 0 ? " checkpoint output;" : "")
          << (restarting_m ? " checkpoint restart;" : "")
          << (!allowBoundaryControl_m ? " solver, binning, or image-charge configuration;" : "")
          << (nContainers != 1 ? " multiple particle containers;" : "")
          << (itsBunch_m->getBunchStateHandler()->fixedCartesianDomain().has_value()
                      ? " fixed Cartesian domain;"
                      : "")
          << (!emitted ? " ongoing emission;" : "")
          << (particleContainers.front()->hasSpin() ? " spin tracking;" : "")
          << (stepSizes_m.getdT() <= 0 ? " nonpositive timestep;" : "") << endl;
    }

    // Passive diagnostics only read accepted endpoint states. In particular,
    // their ID selection must never select particles for boundary refinement.
    // The first milestone is restricted to fresh supported bare rings; the
    // cyclotron and collective-field integration infrastructure is untouched.
    auto passiveProbes = PassiveRingProbe::fromEnvironment(
            spatialRing_m && bareTracking_m && nContainers == 1 && !restarting_m && emitted
            && !particleContainers.front()->hasSpin() && stepSizes_m.getdT() > 0);
    if (passiveProbes) {
        passiveProbes->observe(particleContainers.front(), itsBunch_m->getT());
        m << level1 << "Passive ring probes: accepted endpoint interpolation; tracking unchanged."
          << endl;
    }

    // Stop timing for the OrbitThreader section
    IpplTimings::stopTimer(OrbThreader_m);

    // Bounding box spanning every species' threaded orbit (duplicates re-add the same
    // box, which is idempotent).
    BoundingBox globalBoundingBox;
    for (const auto& oth : oths) {
        if (oth) {
            globalBoundingBox.enlargeToContainBoundingBox(oth->getBoundingBox());
        }
    }

    // Set the time view of the particle bunch
    setTime();
    m << level4 << "Set time view of particle bunch." << endl;

    // Legacy OPAL emission starts a fresh tracker before the RF reference time for centered
    // flat-top pulses. Checkpoint time already contains this shift and must not be shifted again.
    double time = itsBunch_m->getT();
    if (!restarting_m) {
        time -= OpalData::getInstance()->getGlobalPhaseShift();
        itsBunch_m->setT(time);
    }
    m << level4 << "Reset bunch time to " << time << "." << endl;

    // Get the current global tracking step and the position within the step-size schedule.
    unsigned long long step  = itsBunch_m->getGlobalTrackStep();
    std::size_t segmentIndex = stepSizes_m.getCurrentIndex();
    unsigned long long stepsCompletedInSegment =
            restarting_m ? restartPosition.stepsCompletedInSegment : 0;
    OPALTimer::Timer myt1;
    *gmsg << level1 << "* Track start at: " << myt1.time() << ", t= " << Util::getTimeString(time)
          << "; "
          << "sStart at: " << Util::getLengthString(itsBunch_m->getParticleContainer(0)->get_sPos())
          << endl
          << "* Initial dt = " << Util::getTimeString(itsBunch_m->getdT()) << endl
          << "* Max integration steps = " << stepSizes_m.getMaxSteps() << ", next step = " << step
          << endl;

    globalEOL_m = false;
    // wakeStatus_m       = false;

    stepSizes_m.printDirect(*gmsg);

    // Handle any dump field requests
    DumpEMFields::writeFields(itsOpalBeamline_m.getElements());

    // OrbitThreader and the other setup stages may cross diagnostic elements while constructing
    // the reference map. Only crossings produced by the real tracking loop may write output.
    preparationState.finish();
    std::unique_ptr<CyclotronProbeRecorder> probeRecorder;
    std::vector<std::unique_ptr<DirectedTurnCounter>> probeTurns(nContainers);
    if (!probeConfigs_m.empty()) {
        probeRecorder = std::make_unique<CyclotronProbeRecorder>(probeConfigs_m);
        probeRecorder->initialize(particleContainers);
        for (std::size_t i = 0; i < nContainers; ++i) {
            probeTurns[i] = std::make_unique<DirectedTurnCounter>(
                    particleContainers[i]->getRefPartR(), particleContainers[i]->getRefPartP());
            probeRecorder->observe(
                    particleContainers[i], itsBunch_m->getT(), static_cast<short>(i), 0);
        }
    }

    // Main tracking loop over step size configurations
    m << level5 << ">>>>>>>>>>>>>>>>>> Starting Tracking Loop >>>>>>>>>>>>>>>>>>" << endl;
    setupProfile.stop();
    Region loopProfile(Stage::Loop);
    bool firstSegment = true;
    while (!stepSizes_m.reachedEnd()) {
        step                                    = itsBunch_m->getGlobalTrackStep();
        const unsigned long long stepsInSegment = stepSizes_m.getNumSteps();
        const unsigned long long trackSteps     = step + (stepsInSegment - stepsCompletedInSegment);
        dtCurrentTrack_m                        = stepSizes_m.getdT();

        // Select global dt from dtCurrentTrack_m and copy to all container dt views.
        changeDT();
        if (!(restarting_m && firstSegment && stepsCompletedInSegment > 0)) {
            itsBunch_m->resetPcActive();
        }
        activateEmittingContainers(itsBunch_m->getT());
        firstSegment = false;
        // A container can resume after being inactive while another container
        // advanced the global clock. Refresh its stationary accepted endpoint
        // before the first new interval, without resetting crossing hysteresis.
        if (probeRecorder)
            for (std::size_t i = 0; i < nContainers; ++i)
                if (itsBunch_m->isPcActive(i)) {
                    const auto turns = probeTurns[i]->count();
                    if (turns > static_cast<unsigned long long>(std::numeric_limits<int>::max()))
                        throw OpalException(
                                "PROBE", "Reference turn exceeds output integer range.");
                    probeRecorder->observe(
                            particleContainers[i], itsBunch_m->getT(), static_cast<short>(i),
                            static_cast<int>(turns));
                }

        // Inner loop over the number of steps for the current configuration
        m << level2 << "Starting track with dt = " << Util::getTimeString(dtCurrentTrack_m)
          << ", track steps = " << step << " to " << trackSteps << "." << endl;
        std::optional<boris_step::Control> boundarySchedule;
        double boundaryNominalStart = 0;
        while (stepsCompletedInSegment < stepsInSegment) {
            Region stepProfile(Stage::Step);
            Region phaseProfile(Stage::Control);
            if (boundaryControlled_m) {
                if (!boundarySchedule || boundarySchedule->done()) {
                    const auto refR = particleContainers.front()->getRefPartR();
                    const auto refP = particleContainers.front()->getRefPartP();
                    // The supported ring solve frame is centred on the
                    // tracking origin; it has no accumulated-path translation.
                    const double coordinateScale = euclidean_norm(refR);
                    const double floor           = boris_step::positionTimeFloor(
                            coordinateScale,
                            Physics::c * euclidean_norm(refP) / Util::getGamma(refP));
                    boundarySchedule.emplace(dtCurrentTrack_m, floor);
                    boundaryNominalStart = itsBunch_m->getT();
                }
                boundaryStepDt_m = boundarySchedule->step();
                terminalStepDt_m = 0;
                changeDT();
            } else {
                // Resolve emission-dependent dt before reference trials so the reference,
                // particle transport and self-field evaluation share the accepted duration.
                changeDT();
            }
            step = itsBunch_m->getGlobalTrackStep();
            if (!itsBunch_m->anyPcActive()) {
                m << level4 << "No active particle containers; ending inner track segment." << endl;
                break;
            }

            // Particle R and mesh are in the reference frame for the whole step except during
            // solver-owned frame transformations inside computeSpaceChargeFields().

            // Reset EOL flag each step: transient OutOfBounds (e.g. from invalid mesh
            // bounds immediately after first emission) must not persist across steps.
            globalEOL_m = false;

            // Localize the reference terminal event before the PIC predictor and
            // gather, so every particle and self-field uses the accepted duration.
            if (kineticEnergyStop_m > 0 && hasCyclotronGaps()) {
                const auto pc = particleContainers.front();
                // Trial only on root, then publish success/failure before any
                // rank enters PIC or particle collectives. A failed trial must
                // flush previously accepted probe endpoints on every rank.
                const double actual = track_reference::collectiveTerminalStep(
                        ippl::Comm->getCommunicator(),
                        [&] {
                            pendingReferenceR_m = pc->getRefPartR();
                            pendingReferenceP_m = pc->getRefPartP();
                            return advanceCyclotronGaps(
                                    pendingReferenceR_m, pendingReferenceP_m, itsBunch_m->getT(),
                                    itsBunch_m->getdT(), pc->getReference()->getM(), true);
                        },
                        [&] {
                            if (probeRecorder) probeRecorder->save();
                        });
                // All ranks use the same outgoing reference state, terminal
                // decision and duration, including the one-particle host path.
                double reference[7]{};
                if (ippl::Comm->rank() == 0) {
                    for (unsigned d = 0; d < 3; ++d) {
                        reference[d]     = pendingReferenceR_m(d);
                        reference[3 + d] = pendingReferenceP_m(d);
                    }
                    reference[6] = energyTargetReached_m ? 1. : 0.;
                }
                MPI_Bcast(reference, 7, MPI_DOUBLE, 0, ippl::Comm->getCommunicator());
                for (unsigned d = 0; d < 3; ++d) {
                    pendingReferenceR_m(d) = reference[d];
                    pendingReferenceP_m(d) = reference[3 + d];
                }
                energyTargetReached_m    = reference[6] != 0;
                pendingEnergyReference_m = true;
                if (actual < itsBunch_m->getdT()) {
                    terminalStepDt_m = actual;
                    itsBunch_m->setdT(actual);
                    pc->dt = actual;
                }
            }

            if (requestedTurns_m && turnCounters.front()->count() == requestedTurns_m - 1) {
                // Trial only the replicated reference on rank zero. Publish failures and
                // the accepted duration before any rank enters the particle kernels.
                const double duration =
                        track_reference::collectiveTerminalStep(ippl::Comm->getCommunicator(), [&] {
                            const auto& pc = particleContainers.front();
                            const track_reference::State start{
                                    pc->getRefPartR(), pc->getRefPartP()};
                            return turnCounters.front()->terminalStep(
                                    requestedTurns_m, start.position, itsBunch_m->getdT(),
                                    [&](double dt) {
                                        return track_reference::advanceInBeamline(
                                                itsOpalBeamline_m, *pc->getReference(), start, dt,
                                                itsBunch_m->getT() + dt, false);
                                    });
                        });
                if (duration < itsBunch_m->getdT()) {
                    terminalStepDt_m = duration;
                    if (boundaryControlled_m) {
                        const auto refP = particleContainers.front()->getRefPartP();
                        boundarySchedule.emplace(
                                duration,
                                boris_step::positionTimeFloor(
                                        euclidean_norm(particleContainers.front()->getRefPartR()),
                                        Physics::c * euclidean_norm(refP) / Util::getGamma(refP)));
                        boundaryNominalStart = itsBunch_m->getT();
                        boundaryStepDt_m     = duration;
                    }
                    changeDT();  // Global clock and per-particle dt before the first half drift.
                }
            }

            if (collectiveRK4_m) {
                advanceCollectiveRK4(oths, phaseProfile);
            } else if (boundaryControlled_m) {
                phaseProfile.switchTo(Stage::Boundary);
                prepareBoundaryStep(pusher, oths, *boundarySchedule);
            } else {
                // Historical OPAL evaluated the self-field at R_n and carried the gathered
                // per-particle field through the first half drift. Keep this as an explicit
                // compatibility mode; the default evaluates the field at R_{n+1/2} below.
                if (spaceChargeFieldUpdate_m == SpaceChargeFieldUpdate::PRESTEP) {
                    phaseProfile.switchTo(Stage::SpaceCharge);
                    resetFields();
                    m << level4 << "E and B fields reset before the first half drift at step "
                      << step << "." << endl;
                    computeSpaceChargeFields(*oths[0]);
                    m << level4 << "Pre-step space charge field computation done at step " << step
                      << "." << endl;
                }

                // First half of the time integration
                phaseProfile.switchTo(Stage::Transport1);
                timeIntegration1(pusher);
                m << level4 << "timeIntegration1 done at step " << step << "." << endl;

                const bool midpoint = spaceChargeFieldUpdate_m == SpaceChargeFieldUpdate::MIDPOINT;
                const bool emitBeforeSolve = axisymmetricSpaceCharge_m && midpoint;
                const auto emit            = [&] {
                    phaseProfile.switchTo(Stage::Control);
                    emitFromEmissionSources(itsBunch_m->getT(), itsBunch_m->getdT());
                    m << level4 << "Emit particles from emission sources done at step " << step
                      << "." << endl;
                };
                bool birthsIncluded = false;
                if (emitBeforeSolve) {
                    // Include new charge during the birth step, with the fractional source
                    // weight and the shortened push already supplied by the native sampler.
                    const auto before = itsBunch_m->getTotalNumAllContainers();
                    emit();
                    birthsIncluded = itsBunch_m->getTotalNumAllContainers() > before;
                }
                if (midpoint) {
                    phaseProfile.switchTo(Stage::SpaceCharge);
                    resetFields();
                    m << level4 << "E and B fields reset at step " << step << "." << endl;
                    computeSpaceChargeFields(*oths[0], birthsIncluded);
                    m << level4 << "Midpoint space charge field computation done at step " << step
                      << "." << endl;
                }
                ElementInteractionContext diagnosticsContext{*itsBunch_m};
                diagnosticsContext.message = &m;
                elementInteractions_m.execute(
                        ElementInteractionPhase::Diagnostics, diagnosticsContext);

                if (!emitBeforeSolve) emit();
                ElementInteractionContext afterEmissionContext{*itsBunch_m};
                afterEmissionContext.message           = &m;
                afterEmissionContext.spaceChargeSolver = spaceChargeSolver_m;
                elementInteractions_m.execute(
                        ElementInteractionPhase::AfterEmission, afterEmissionContext);

                // External field computation
                phaseProfile.switchTo(Stage::External);
                computeExternalFields(oths);
                m << level4 << "External field computation done at step " << step << "." << endl;
            }

            if (!collectiveRK4_m) {
                phaseProfile.switchTo(Stage::Spin);
                // The second half of spin rotation uses the momentum after the Boris kick.
                evolveSpinTBMT();
                m << level5 << "Spin T-BMT update done at step " << step << "." << endl;

                phaseProfile.switchTo(Stage::Transport2);
                try {
                    timeIntegration2(pusher);
                } catch (const OpalException&) {
                    // SINGLEGAP device failures are collective. Flush accepted endpoints only.
                    if (probeRecorder && hasCyclotronGaps()) probeRecorder->save();
                    throw;
                }
                m << level4 << "timeIntegration2 done at step " << step << "." << endl;
            }

            phaseProfile.switchTo(Stage::Processes);
            // Apply global processes (e.g. decay) and mark afftected particles for deletion
            const size_t nProcessMarked = applyGlobalProcesses(itsBunch_m->getdT());
            m << level5 << "Applied global processes at step " << step << "." << endl;
            if (nProcessMarked > 0) {
                // Decay-like global processes may have created daughters and marked parents
                // invalid. Delete the parents before time/reference updates so they do not
                // contribute to post-step moments.
                deleteInvalidParticles(false, m, "global processes");
            }

            phaseProfile.switchTo(Stage::Control);
            // Small sanity check
            if (itsBunch_m->getTotalNumAllContainers() == 0) {
                m << level5 << "WARNING: No particles in the bunch at step " << step << " on rank "
                  << ippl::Comm->rank() << ". This has no effect on the simulation." << endl;
            }

            // Update the bunch time
            if (boundaryControlled_m) {
                boundarySchedule->accept();
                itsBunch_m->setT(boundaryNominalStart + boundarySchedule->elapsed());
            } else {
                itsBunch_m->incrementT();
            }
            m << level5 << "Incremented bunch time to " << Util::getTimeString(itsBunch_m->getT())
              << "." << endl;

            phaseProfile.switchTo(Stage::Reference);
            // Update reference particle
            if (itsBunch_m->getT() > 0.0) {
                updateReference(pusher);
                m << level4 << "Updated reference particle at step " << step << "." << endl;
            }

            const auto& particleContainersStep = itsBunch_m->getParticleContainers();
            for (size_t i = 0; i < particleContainersStep.size(); ++i) {
                const auto& pc = particleContainersStep[i];
                if (!pc || !itsBunch_m->isPcActive(i)) {
                    continue;
                }
                m << level4 << "Current path length (container " << i << ") is " << pc->get_sPos()
                  << "." << endl;
            }

            phaseProfile.switchTo(Stage::Apertures);
            // Enforce the transverse aperture of every nearby element (collective call).
            size_t nStepMarked = applyElementApertures(oths);
            if (nStepMarked > 0) {
                m << level2 << "Marked " << nStepMarked
                  << " particles outside a transverse aperture for deletion." << endl;
            }

            phaseProfile.switchTo(Stage::Losses);
            bool const psDump = Options::psDumpFreq > 0
                                && ((itsBunch_m->getGlobalTrackStep() % Options::psDumpFreq) + 1
                                    == Options::psDumpFreq);
            bool const statDump = Options::statDumpFreq > 0
                                  && ((itsBunch_m->getGlobalTrackStep() % Options::statDumpFreq) + 1
                                      == Options::statDumpFreq);

            // The outlier box and the outputs of this step read one computation per container,
            // unless particles are deleted in between.
            const double sigmas = Options::boundpDestroy;
            std::vector<opalx::moments::BeamMoments> stepMoments(particleContainersStep.size());
            for (size_t i = 0; i < particleContainersStep.size(); ++i) {
                const auto& pc = particleContainersStep[i];
                if (!pc || !itsBunch_m->isPcActive(i) || sigmas <= 0.0 || pc->getTotalNum() == 0) {
                    continue;
                }
                stepMoments[i] = opalx::moments::compute(
                        *pc, Moment::MeanPosition | Moment::Spread
                                     | outputMomentsDue(*pc, psDump, statDump, stepLogDue()));
                const Vector_t<double, 3> halfWidth = sigmas * stepMoments[i].rmsR();
                const size_t nMarked                = pc->markParticlesOutside(
                        stepMoments[i].meanR() - halfWidth, stepMoments[i].meanR() + halfWidth);
                nStepMarked += nMarked;
                if (nMarked > 0) {
                    m << level2 << "Marked " << nMarked << " particles outside " << sigmas
                      << "-sigma boundary for deletion (container " << i << ")." << endl;
                }
            }

            // Single flush of all marks accumulated this step.
            if (nStepMarked > 0) {
                deleteInvalidParticles(
                        true, m,
                        "transverse aperture / " + std::to_string(sigmas) + "-sigma boundary");
                stepMoments.assign(particleContainersStep.size(), {});
            }

            // if (hasEndOfLineReached(globalBoundingBox)) break;

            phaseProfile.switchTo(Stage::Probes);
            // Observe after acceptance and loss processing. These endpoint
            // records cannot feed back into fields, the pusher or its schedule.
            if (passiveProbes)
                passiveProbes->observe(particleContainers.front(), itsBunch_m->getT());
            if (probeRecorder)
                for (std::size_t i = 0; i < nContainers; ++i)
                    if (itsBunch_m->isPcActive(i)) {
                        const auto turns = probeTurns[i]->count();
                        if (turns
                            > static_cast<unsigned long long>(std::numeric_limits<int>::max()))
                            throw OpalException(
                                    "PROBE", "Reference turn exceeds output integer range.");
                        probeRecorder->observe(
                                particleContainers[i], itsBunch_m->getT(), static_cast<short>(i),
                                static_cast<int>(turns));
                        probeTurns[i]->update(
                                particleContainers[i]->getRefPartR(),
                                particleContainers[i]->getRefPartP());
                    }

            phaseProfile.switchTo(Stage::ProbeSave);
            // Bound buffered probe data and retain accepted crossings on disk
            // even if a later step aborts. Every rank reaches this common cadence.
            if (probeRecorder && itsBunch_m->getGlobalTrackStep() % 100 == 0) probeRecorder->save();

            phaseProfile.switchTo(Stage::Output);
            // Dump phase space and statistics at configured intervals
            dumpStats(step, psDump, statDump, stepMoments);

            phaseProfile.switchTo(Stage::EndStep);
            if (Options::printRankDistrFreq > 0
                && (itsBunch_m->getGlobalTrackStep() % Options::printRankDistrFreq) + 1
                           == Options::printRankDistrFreq) {
                const auto& containers = itsBunch_m->getParticleContainers();
                for (size_t i = 0; i < containers.size(); ++i) {
                    const auto& pc = containers[i];
                    if (!pc || !itsBunch_m->isPcActive(i)) {
                        continue;
                    }
                    pc->printRankLoadInfo("container[" + std::to_string(i) + "]");
                }
            }

            // Increment the global track step counter at the end of the step
            itsBunch_m->incTrackSteps();
            if (!boundaryControlled_m || boundarySchedule->done()) ++stepsCompletedInSegment;
            m << level5 << "Track steps incremented." << endl;

            // Check if active containers have reached the end of the current step size
            // configuration (sStop), and if so prepare to switch to the next configuration on the
            // next iteration.
            for (size_t i = 0; i < particleContainers.size(); ++i) {
                const auto& pc = particleContainers[i];
                if (!pc || !itsBunch_m->isPcActive(i)) {
                    continue;
                }
                ippl::Vector<double, 3> pdivg =
                        pc->getRefPartP() / Util::getGamma(pc->getRefPartP());
                double beta             = euclidean_norm(pdivg);
                double driftPerTimeStep = std::abs(itsBunch_m->getdT()) * Physics::c * beta;
                m << level4 << "Calculated drift per time step (container " << i
                  << "): " << Util::getLengthString(driftPerTimeStep) << "." << endl;

                if (requestedTurns_m || kineticEnergyStop_m > 0) {
                    if (turnCounters[i]->update(pc->getRefPartR(), pc->getRefPartP())) {
                        m << level1 << "* RING container " << i << ": completed directed turn "
                          << turnCounters[i]->count() << ", path length = " << pc->get_sPos()
                          << " m." << endl;
                    }
                    if ((requestedTurns_m && turnCounters[i]->count() >= requestedTurns_m)
                        || energyTargetReached_m) {
                        itsBunch_m->setPcAtSStop(i);
                    }
                } else if (
                        std::abs(stepSizes_m.getSStop() - pc->get_sPos())
                        < 0.5 * driftPerTimeStep) {
                    m << level2
                      << "Approaching end of current step size configuration for container " << i
                      << " (sStop = " << Util::getLengthString(stepSizes_m.getSStop())
                      << ", path length = " << Util::getLengthString(pc->get_sPos()) << ")."
                      << endl;
                    itsBunch_m->setPcAtSStop(i);
                }
            }
            const bool segmentComplete =
                    !itsBunch_m->anyPcActive() || stepsCompletedInSegment == stepsInSegment;

            if (Options::checkpointFreq > 0 && (!boundaryControlled_m || boundarySchedule->done())
                && itsBunch_m->getGlobalTrackStep() % Options::checkpointFreq == 0) {
                const std::size_t nextSegment = segmentComplete ? segmentIndex + 1 : segmentIndex;
                const unsigned long long nextSegmentSteps =
                        segmentComplete ? 0 : stepsCompletedInSegment;
                const std::string checkpointPath =
                        CheckpointFile::defaultPath(OpalData::getInstance()->getInputBasename());
                CheckpointFile::write(checkpointPath, *itsBunch_m, nextSegment, nextSegmentSteps);
                m << level2 << "Wrote checkpoint '" << checkpointPath << "' after global step "
                  << itsBunch_m->getGlobalTrackStep() << "." << endl;
            }

            if (!itsBunch_m->anyPcActive()) {
                m << level2
                  << "All active containers reached current sStop. Preparing to switch to "
                  << "next configuration." << endl;
                break;
            }
        }

        // globalEOL_m is reset at the start of each step, so if it is still true
        // here the last step genuinely ended with an out-of-bounds or reference
        // particle hitting an element. Synchronize across ranks before deciding.
        ippl::Comm->allreduce(globalEOL_m, 1, std::logical_and<bool>());

        if (globalEOL_m) break;
        ++stepSizes_m;
        ++segmentIndex;
        stepsCompletedInSegment = 0;
    }
    loopProfile.stop();
    Region finalProfile(Stage::Final);
    if (tracking_timing::enabled() && ippl::Comm->rank() == 0)
        tracking_timing::printBatchCounts(std::cout);
    if (kineticEnergyStop_m > 0 && !energyTargetReached_m)
        throw OpalException(
                "ParallelTracker::execute",
                "EKINSTOP was not reached within MAXSTEPS or field bounds.");
    if (requestedTurns_m) {
        for (const auto& counter : turnCounters) {
            if (counter && counter->count() < requestedTurns_m) {
                throw OpalException(
                        "ParallelTracker::execute",
                        "RING did not complete requested directed turns within MAXSTEPS or field "
                        "bounds.");
            }
        }
    }
    if (probeRecorder) probeRecorder->save();
    bool const psDump = Options::psDumpFreq > 0
                        && (((itsBunch_m->getGlobalTrackStep() - 1) % Options::psDumpFreq) + 1
                            != Options::psDumpFreq);
    bool const statDump = Options::statDumpFreq > 0
                          && (((itsBunch_m->getGlobalTrackStep() - 1) % Options::statDumpFreq) + 1
                              != Options::statDumpFreq);

    writePhaseSpace(itsBunch_m->getGlobalTrackStep(), psDump, statDump);

    if (psDump) {
        *gmsg << level2 << "* Dump phase space of last step" << endl;
    }

    *gmsg << level1 << "Boris boundary trials=" << boundaryTrials_m
          << ", rejected=" << boundaryRejected_m << endl;
    itsOpalBeamline_m.switchElementsOff();

    // Ensure all Kokkos operations are complete
    Kokkos::fence();

    if (spaceChargeSolver_m != nullptr) {
        m << level2 << "Total FieldSolver calls: " << spaceChargeSolver_m->backendSolveCount()
          << endl;
    }
    if (ippl::Comm->size() > 1) {
        m << level2 << "Total binary repartitions: " << spaceChargeSolver_m->redistributionCount()
          << endl;
    }

    OPALTimer::Timer myt3;
    *gmsg << level1 << endl
          << "* Done executing ParallelTracker at " << myt3.time() << endl
          << endl;
}

// --- PIC integration and fields ---

bool ParallelTracker::hasCyclotronGaps() {
    for (const auto& element : itsOpalBeamline_m.getElements())
        if (auto* cavity = dynamic_cast<RFCavity*>(element.get()))
            if (cavity->isCyclotronGap()) return true;
    return false;
}

double ParallelTracker::advanceCyclotronGaps(
        Vector_t<double, 3>& r, Vector_t<double, 3>& p, double t, double dt, double mass,
        bool report, bool terminalEndpoint, unsigned long long frameSteps) {
    const auto all = itsOpalBeamline_m.getElements();
    std::vector<std::shared_ptr<ElementBase>> gaps;
    for (const auto& element : all) {
        auto* cavity = dynamic_cast<RFCavity*>(element.get());
        if (cavity && cavity->isCyclotronGap())
            gaps.push_back(element);
        else if (element->getType() != ElementType::CYCLOTRONSECTOR)
            throw OpalException(
                    "ParallelTracker",
                    "The initial SINGLEGAP path supports cyclotron sectors and gaps only.");
    }
    const BorisPusher pusher;
    std::sort(gaps.begin(), gaps.end(), [](const auto& a, const auto& b) {
        return a->getName() < b->getName();
    });
    rf_event::HostPolicy policy;
    policy.number          = gaps.size();
    policy.magneticAdvance = [&](Vector_t<double, 3>& x, Vector_t<double, 3>& v, double h,
                                 double time, double restMass) {
        x += (0.5 * h * Physics::c / std::sqrt(1 + dot(v, v))) * v;
        Vector_t<double, 3> e(0), b(0);
        bool supported = false;
        for (const auto& element : all) {
            if (element->getType() != ElementType::CYCLOTRONSECTOR) continue;
            const auto& transform = itsOpalBeamline_m.getCSTrafoLab2Local(element);
            Vector_t<double, 3> localE(0), localB(0);
            const auto localR = transform.transformTo(x);
            supported         = supported || element->isInside(localR);
            element->apply(localR, transform.rotateTo(v), time, localE, localB);
            b += transform.rotateFrom(localB);
        }
        if (!supported)
            throw OpalException(
                    "ParallelTracker", "SINGLEGAP trajectory left cyclotron field support.");
        pusher.kick(x, v, e, b, h, restMass, 1);
        x += (0.5 * h * Physics::c / std::sqrt(1 + dot(v, v))) * v;
        return true;
    };
    policy.planeDistance = [&](size_t j, const auto& position) {
        return itsOpalBeamline_m.getCSTrafoLab2Local(gaps[j]).transformTo(position)[2];
    };
    policy.inProfile = [&](size_t j, const auto& position) {
        const auto& transform = itsOpalBeamline_m.getCSTrafoLab2Local(gaps[j]);
        return static_cast<RFCavity*>(gaps[j].get())
                ->gapSupports(transform.transformTo(position)[0]);
    };
    policy.applyKick = [&](size_t j, const auto& position, auto& momentum, double time,
                           double restMass) {
        const auto& transform = itsOpalBeamline_m.getCSTrafoLab2Local(gaps[j]);
        auto localP           = transform.rotateTo(momentum);
        if (!static_cast<RFCavity*>(gaps[j].get())
                     ->applyGapKick(transform.transformTo(position)[0], time, restMass, localP))
            throw OpalException("ParallelTracker", "Unsupported or unphysical SINGLEGAP kick.");
        momentum = transform.rotateFrom(localP);
        return true;
    };
    // Host storage remains unrestricted; device policies separately retain a 64-gap mask.
    std::set<ElementBase*> visited;
    policy.wasVisited = [&](size_t j) {
        return visited.count(gaps[j].get()) != 0;
    };
    policy.mark = [&](size_t j) {
        visited.insert(gaps[j].get());
    };
    policy.onAccepted = [&](size_t j, const auto&, const auto& momentum, double time) {
        if (report)
            *gmsg << level2 << "Cyclotron gap " << gaps[j]->getName() << " t=" << time
                  << " s K=" << (std::sqrt(1 + dot(momentum, momentum)) - 1) * mass * 1e-6 << " MeV"
                  << endl;
        // Only the reference owns EKINSTOP. An off-reference physical particle
        // may exceed the target earlier and must still finish the common step,
        // exactly like particles transported by the device EventPolicy.
        if (report && kineticEnergyStop_m > 0
            && (std::sqrt(1 + dot(momentum, momentum)) - 1) * mass >= kineticEnergyStop_m) {
            energyTargetReached_m = true;
            *gmsg << level1 << "EKINSTOP reached after complete gap kick " << gaps[j]->getName()
                  << " at t=" << time
                  << " s; K=" << (std::sqrt(1 + dot(momentum, momentum)) - 1) * mass * 1e-6
                  << " MeV" << endl;
            return true;
        }
        return false;
    };
    const auto result =
            rf_event::advance(r, p, t, dt, mass, policy, nullptr, terminalEndpoint, frameSteps);
    if (!result.success)
        throw OpalException(
                "ParallelTracker",
                "Invalid SINGLEGAP event step or terminal roundoff accumulation.");
    return result.duration;
}

/**
 * @copybrief ParallelTracker::timeIntegration1
 */
void ParallelTracker::timeIntegration1(BorisPusher& pusher) {
    if (hasCyclotronGaps()) {
        // PIC gathers at a ballistic midpoint; undo this prediction before the
        // split self-field/external step. PRESTEP deliberately samples R_n.
        if (!bareTracking_m && spaceChargeFieldUpdate_m == SpaceChargeFieldUpdate::MIDPOINT) {
            auto pc      = itsBunch_m->getParticleContainer();
            const auto r = pc->R.getView(), p = pc->P.getView();
            const double h = itsBunch_m->getdT();
            Kokkos::parallel_for(
                    "Cyclotron::predictMidpoint", pc->getLocalNum(), KOKKOS_LAMBDA(size_t i) {
                        r(i) += (.5 * h * Physics::c / Kokkos::sqrt(1 + dot(p(i), p(i)))) * p(i);
                    });
        }
        return;
    }
    Inform m("ParallelTracker::timeIntegration1");
    IpplTimings::startTimer(timeIntegrationTimer1_m);
    const size_t n = itsBunch_m->getNumParticleContainers();
    for (size_t i = 0; i < n; ++i) {
        if (!itsBunch_m->isPcActive(i)) {
            continue;
        }
        auto pc = itsBunch_m->getParticleContainer(i);
        if (!pc) {
            continue;
        }
        pushParticles(pusher, *pc);
    }
    IpplTimings::stopTimer(timeIntegrationTimer1_m);
    m << level4 << "Push particles done for all containers." << endl;
}

bool ParallelTracker::usesHostCyclotronTransport() const {
    return bareTracking_m && ippl::Comm->size() == 1 && itsBunch_m->getTotalNumAllContainers() == 1;
}

void ParallelTracker::prepareCyclotronTransport() {
    if (!hasCyclotronGaps()) return;
    if (itsBunch_m->getNumParticleContainers() != 1)
        throw OpalException("ParallelTracker", "SINGLEGAP currently requires one container.");
    const auto pc = itsBunch_m->getParticleContainer();
    if (!pc || !pc->getReference())
        throw OpalException("ParallelTracker", "SINGLEGAP requires a particle reference.");
    if (pc->hasSpin() || pc->getReference()->getQ() != 1 || restarting_m
        || std::abs(pc->getReference()->getM() / (Physics::m_p * 1e9) - 1) > 1e-12)
        throw OpalException(
                "ParallelTracker",
                "SINGLEGAP requires an unpolarized positive proton and does not support restart.");
    // Preserve the unrestricted host gap count. Only device transport needs
    // uploaded descriptors and the 64-gap visit mask.
    if (!usesHostCyclotronTransport()) prepareCyclotronBunchLattice();
}

void ParallelTracker::prepareCyclotronBunchLattice() {
    std::vector<device_external::MappedCyclotronSector> sectors;
    std::vector<std::pair<std::string, device_external::CyclotronGap>> gaps;
    for (const auto& element : itsOpalBeamline_m.getElements()) {
        const auto frame =
                element->getMisalignment() * itsOpalBeamline_m.getCSTrafoLab2Local(element);
        const device_external::Rigid rigid{frame.getOrigin(), frame.getRotationMatrix()};
        if (auto* sector = dynamic_cast<CyclotronSector*>(element.get()))
            sectors.push_back({rigid, sector->deviceField()});
        else if (auto* gap = dynamic_cast<RFCavity*>(element.get()); gap && gap->isCyclotronGap())
            gaps.push_back({gap->getName(), {rigid, gap->deviceGap()}});
    }
    std::sort(gaps.begin(), gaps.end(), [](const auto& a, const auto& b) {
        return a.first < b.first;
    });
    if (sectors.empty() || gaps.size() > 64)
        throw OpalException(
                "ParallelTracker", "SINGLEGAP requires magnetic sectors and at most 64 gaps.");
    device_external::CyclotronLattice lattice;
    lattice.sectors = decltype(lattice.sectors)("cyclotron_sectors", sectors.size());
    lattice.gaps    = decltype(lattice.gaps)("cyclotron_gaps", gaps.size());
    auto hs         = Kokkos::create_mirror_view(lattice.sectors);
    auto hg         = Kokkos::create_mirror_view(lattice.gaps);
    for (size_t j = 0; j < sectors.size(); ++j)
        hs(j) = sectors[j];
    for (size_t j = 0; j < gaps.size(); ++j)
        hg(j) = gaps[j].second;
    Kokkos::deep_copy(lattice.sectors, hs);
    Kokkos::deep_copy(lattice.gaps, hg);
    cyclotronBunchLattice_m = lattice;
    cyclotronFailure_m      = decltype(cyclotronFailure_m)("cyclotron_failure");
}

void ParallelTracker::advanceCyclotronParticle() {
    auto pc           = itsBunch_m->getParticleContainer();
    auto r            = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
    auto p            = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->P.getView());
    const auto& toLab = pc->getToLabTrafo();
    Vector_t<double, 3> position = toLab.transformTo(r(0)), momentum = toLab.rotateTo(p(0));
    const double requestedDt = itsBunch_m->getdT();
    // The preliminary reference trial has already selected the common
    // duration. Include its terminal endpoint even if a coordinate round trip
    // places this otherwise coincident particle a few ulps before the plane.
    advanceCyclotronGaps(
            position, momentum, itsBunch_m->getT(), requestedDt, pc->getReference()->getM(), false,
            energyTargetReached_m,
            static_cast<unsigned long long>(itsBunch_m->getGlobalTrackStep()) + 1);
    r(0) = toLab.transformFrom(position);
    p(0) = toLab.rotateFrom(momentum);
    Kokkos::deep_copy(pc->R.getView(), r);
    Kokkos::deep_copy(pc->P.getView(), p);
}

/**
 * @copybrief ParallelTracker::timeIntegration2
 */
void ParallelTracker::timeIntegration2(BorisPusher& pusher) {
    if (hasCyclotronGaps()) {
        if (usesHostCyclotronTransport()) {
            advanceCyclotronParticle();
            return;
        }
        // Keep the device lambda in this existing public entry point: NVCC's
        // extended-lambda wrapper must be able to name the enclosing function.
        // Emission or loss may change the single-particle fast-path eligibility.
        // Keep the immutable setup lazy for that transition as well as preparation.
        if (!cyclotronBunchLattice_m) prepareCyclotronBunchLattice();
        auto pc                  = itsBunch_m->getParticleContainer();
        const auto& toLab        = pc->getToLabTrafo();
        const double requestedDt = itsBunch_m->getdT();
        double actualDt          = requestedDt;
        const auto lattice       = *cyclotronBunchLattice_m;
        const auto r = pc->R.getView(), p = pc->P.getView(), e = pc->E.getView(),
                   b = pc->B.getView();
        const device_external::Rigid frame{toLab.getOrigin(), toLab.getRotationMatrix()};
        const double time = itsBunch_m->getT(), mass = pc->getReference()->getM();
        const bool charged          = !bareTracking_m;
        const bool terminalEndpoint = energyTargetReached_m;
        // The common clock includes every accepted reference-frame composition;
        // accumulation depends on their count, not on the timestep duration.
        const auto frameSteps =
                static_cast<unsigned long long>(itsBunch_m->getGlobalTrackStep()) + 1;
        const bool predicted =
                charged && spaceChargeFieldUpdate_m == SpaceChargeFieldUpdate::MIDPOINT;
        // Fixed-size storage is allocated with the device lattice, not per particle
        // or per step. Successful particles never write a global diagnostic record.
        const auto failure = cyclotronFailure_m;
        Kokkos::deep_copy(failure, rf_event::ParticleFailure{});
        const auto ids = pc->ID.getView();
        int failures   = 0;
        Kokkos::parallel_reduce(
                "Cyclotron::bunchStep", pc->getLocalNum(),
                KOKKOS_LAMBDA(size_t i, int& failed) {
                    auto localR       = r(i);
                    const auto localP = p(i);
                    if (predicted)
                        localR -= (.5 * requestedDt * Physics::c
                                   / Kokkos::sqrt(1 + dot(localP, localP)))
                                  * localP;
                    auto position = frame.pointTo(localR), momentum = frame.vectorTo(localP);
                    rf_event::Diagnostic diagnostic;
                    const bool ok = charged ? lattice.advanceWithSelfFields(
                                                      position, momentum, frame.vectorTo(e(i)),
                                                      frame.vectorTo(b(i)), time, actualDt, mass,
                                                      &diagnostic, terminalEndpoint, frameSteps)
                                            : lattice.advance(
                                                      position, momentum, time, actualDt, mass,
                                                      &diagnostic, terminalEndpoint, frameSteps);
                    if (!ok) {
                        ++failed;
                        failure().capture(ids(i), diagnostic);
                        return;
                    }
                    r(i) = frame.pointFrom(position);
                    p(i) = frame.vectorFrom(momentum);
                },
                failures);
        int globalFailures = 0;
        MPI_Allreduce(
                &failures, &globalFailures, 1, MPI_INT, MPI_SUM, ippl::Comm->getCommunicator());
        if (globalFailures) {
            const auto captured =
                    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), failure)();
            if (captured.claimed) {
                const auto& d = captured.diagnostic;
                *gmsg << level1 << "SINGLEGAP failure rank=" << ippl::Comm->rank()
                      << " id=" << captured.id << " cause="
                      << (d.failure == rf_event::Failure::FieldSupport ? "field-support"
                          : d.failure == rf_event::Failure::GapKick    ? "RF-kick"
                                                                       : "invalid-step")
                      << " gap-index=" << d.gap << " t[s]=" << d.time << " Rlab[m]=" << d.position
                      << " Plab[beta*gamma]=" << d.momentum << endl;
            }
            throw OpalException(
                    "ParallelTracker",
                    "SINGLEGAP particle transport failed; see cause, ID and laboratory state "
                    "above.");
        }
        if (energyTargetReached_m) {
            itsBunch_m->setdT(actualDt);
            pc->dt = actualDt;
        }
        return;
    }
    // The sampler supplies each newborn's remaining time for the kick and half drift.
    // execute() places emission relative to the configured space-charge update.
    Inform m("ParallelTracker::timeIntegration2");

    IpplTimings::startTimer(timeIntegrationTimer2_m);
    const size_t n = itsBunch_m->getNumParticleContainers();
    for (size_t i = 0; i < n; ++i) {
        if (!itsBunch_m->isPcActive(i)) {
            continue;
        }
        auto pc = itsBunch_m->getParticleContainer(i);
        if (!pc) {
            continue;
        }
        kickParticles(pusher, *pc);
        if (pc->hasSpin()) {
            evolveSpinHalfStep(*pc);  // second half of the spin rotation, momentum after the kick
        }
        pushParticles(pusher, *pc);
        pc->dt = itsBunch_m->getdT();
    }
    m << level4 << "Kick/push particles done for all containers." << endl;

    // Put the update directly into pushParticles instead!...
    // double newdT = itsBunch_m->getdT();
    // itsBunch_m->getParticleContainer()->dt = newdT;
    // m << "Update particle time step done." << endl;

    IpplTimings::stopTimer(timeIntegrationTimer2_m);
}

opalx::spacecharge::CoordinateFrameTransforms ParallelTracker::makeSpaceChargeFrameTransforms()
        const {
    const auto primary = itsBunch_m->getParticleContainer();
    if (axisymmetricSpaceCharge_m) {
        // Keep the cylindrical axis and cathode plane in the same fixed beamline frame
        // used to launch particles. A moving mean-momentum axis would tilt the plane.
        const auto trackerToAxis =
                itsOpalBeamline_m.getCSTrafoLab2Local() * primary->getToLabTrafo();
        return {trackerToAxis, trackerToAxis.inverted()};
    }
    constexpr double momentumTolerance = 1e-12;
    Vector_t<double, 3> meanMomentum =
            opalx::moments::compute(*primary, Moment::MeanMomentum).meanP();
    double momentumLengthSquared = dot(meanMomentum, meanMomentum);

    // The bunch mean can vanish with zero or one particle, or on an empty MPI rank. Prefer the
    // reference-particle direction in that case and finally use +z so getQuaternion always
    // receives a well-defined direction.
    if (momentumLengthSquared < momentumTolerance * momentumTolerance) {
        meanMomentum          = primary->getRefPartP();
        momentumLengthSquared = dot(meanMomentum, meanMomentum);
    }
    if (momentumLengthSquared < momentumTolerance * momentumTolerance) {
        meanMomentum = Vector_t<double, 3>(0, 0, 1);
    }

    const Quaternion alignment = getQuaternion(meanMomentum, Vector_t<double, 3>(0, 0, 1));
    // Eligible bare NONE ring solves have no fixed/image boundary. Keep their
    // particles near the tracking origin
    // instead of translating a microscopic bunch by the ever-growing sPos;
    // that round trip quantizes R and biases repeated boundary trials.
    // All other configurations, including PIC and cyclotron tracking, retain
    // the established longitudinal origin.
    const double originZ = boundaryControlled_m ? 0.0 : primary->get_sPos();
    const CoordinateSystemTrafo solveToTracker(
            Vector_t<double, 3>(0, 0, originZ), alignment.conjugate());
    return {solveToTracker.inverted(), solveToTracker};
}

ParallelTracker::SpaceChargeEmissionProgress ParallelTracker::spaceChargeEmissionProgress() const {
    SpaceChargeEmissionProgress progress;
    const double currentTime = itsBunch_m->getT();

    // While emission is active, CartesianPIC3D stretches its beam-frame mesh over the full source
    // pulse length, matching old OPAL. For example, 5 percent emission produces approximately a
    // factor-20 longitudinal stretch. Without it, early charge is compressed onto an artificially
    // short mesh and can receive excessive self-field kicks, including kicks back into the source.
    // The least-complete active source determines the required stretch.
    for (const auto& samplers : emittingSamplers_m) {
        for (const auto& sampler : samplers) {
            if (!sampler || sampler->isEmissionDone(currentTime)) {
                continue;
            }
            const double samplerFraction = sampler->getEmittedFraction();
            if (samplerFraction < 1.0) {
                progress.active   = true;
                progress.fraction = std::min(progress.fraction, samplerFraction);
            }
        }
    }

    if (Options::aggressiveStateSync) {
        // Preserve legacy state convergence across ranks: any active source keeps stretching
        // enabled, and the minimum emitted fraction supplies the most conservative domain length.
        bool globallyActive = progress.active;
        ippl::Comm->allreduce(progress.active, globallyActive, 1, std::logical_or<bool>());
        const double localFraction =
                progress.active ? std::clamp(progress.fraction, 0.0, 1.0) : 1.0;
        double globalFraction = localFraction;
        ippl::Comm->allreduce(localFraction, globalFraction, 1, std::less<double>());
        progress.active   = globallyActive;
        progress.fraction = globallyActive ? globalFraction : 1.0;
    } else {
        progress.fraction = progress.active ? std::clamp(progress.fraction, 0.0, 1.0) : 1.0;
    }
    return progress;
}

void ParallelTracker::computeSpaceChargeFields(OrbitThreader& sourceOth, bool birthsIncluded) {
    solveSpaceChargeFields(sourceOth, birthsIncluded, std::nullopt);
}

/**
 * @copybrief ParallelTracker::computeSpaceChargeFields
 *
 * @par Frame of reference
 * - Entry: @f$R@f$, @f$E@f$, @f$B@f$ in the reference (lab) frame.
 * - After transform to beam: @f$R@f$ in the beam frame (origin at reference, z along momentum).
 * - Inside the selected algorithm: temporary solver-specific frames are restored on success.
 * - After transform back: @f$R@f$, @f$E@f$, @f$B@f$ in the reference frame again.
 */
bool ParallelTracker::solveSpaceChargeFields(
        OrbitThreader& sourceOth, bool birthsIncluded,
        std::optional<SpaceChargeEmissionProgress> progressBeforeBirth,
        opalx::spacecharge::SpaceChargeStepState* rk4Step) {
    Inform m("ParallelTracker::computeSpaceChargeFields");
    if (spaceChargeSolver_m == nullptr) {
        throw OpalException(
                "ParallelTracker::computeSpaceChargeFields",
                "No space-charge solver is available. Use TYPE=NONE for a configured no-op "
                "solver.");
    }

    if (elementInteractions_m.suppressesDefaultSelfField()) {
        return false;
    }

    const size_t totalParticles = itsBunch_m->getTotalNumAllContainers();
    bool interactionHandled     = false;
    const bool solved           = spaceChargeSolver_m->solveForPopulation(
            totalParticles, static_cast<size_t>(Options::minBinEmitted),
            [&] {
                // Ends when the context is returned, before the solve.
                tracking_timing::Region prepareProfile(tracking_timing::Stage::SCPrepare);
                const auto frames = makeSpaceChargeFrameTransforms();
                const auto emission =
                        progressBeforeBirth ? *progressBeforeBirth : spaceChargeEmissionProgress();

                for (std::size_t index = 0; index < spaceChargeContainerActivity_m.size();
                     ++index) {
                    spaceChargeContainerActivity_m[index] = itsBunch_m->isPcActive(index) ? 1 : 0;
                }

                using namespace opalx::spacecharge;
                const std::size_t step = static_cast<std::size_t>(itsBunch_m->getGlobalTrackStep());

                // Algorithms borrow the stable containers at construction; this context supplies
                // step state.
                SpaceChargeStepState stepState{
                        step,
                        itsBunch_m->getT(),
                        itsBunch_m->getdT(),
                        emission.active || birthsIncluded,
                        emission.fraction,
                        ippl::Comm->size(),
                        frames};
                if (rk4Step) *rk4Step = stepState;
                return SpaceChargeSolveContext(
                        spaceChargeContainerActivity_m, std::move(stepState));
            },
            [&](const opalx::spacecharge::SpaceChargeSolveContext& context) {
                if (elementInteractions_m.size() == 0) return false;
                using namespace opalx::spacecharge;
                auto stepState = context.stepState();
                // Collective fixed domains use reference-local coordinates: rotate only.
                // Ordinary solves retain master's translated frame and cathode convention.
                const CoordinateSystemTrafo interactionToBeam(
                        Vector_t<double, 3>(0.0), stepState.frames.trackerToSolve.getRotation());
                const CoordinateFrameTransforms interactionFrames{
                        interactionToBeam, interactionToBeam.inverted()};
                stepState.frames = interactionFrames;
                const SpaceChargeSolveContext interactionSolveContext(
                        context.trackingActive(), std::move(stepState));
                ElementInteractionContext interactionContext{*itsBunch_m};
                interactionContext.sourceOrbitThreader    = &sourceOth;
                interactionContext.referenceToBeamCSTrafo = &interactionFrames.trackerToSolve;
                interactionContext.beamToReferenceCSTrafo = &interactionFrames.solveToTracker;
                interactionContext.message                = &m;
                interactionContext.endOfLine              = &globalEOL_m;
                interactionContext.spaceChargeSolver      = spaceChargeSolver_m;
                interactionContext.spaceChargeContext     = &interactionSolveContext;
                interactionHandled =
                        elementInteractions_m
                                .execute(ElementInteractionPhase::SelfField, interactionContext)
                                .selfFieldHandled;
                return interactionHandled;
            });
    if (!solved) {
        m << level4
          << "Skipping space charge until more than MINBINEMITTED=" << Options::minBinEmitted
          << " particles are present (total=" << totalParticles << ")." << endl;
        return false;
    }
    if (!interactionHandled) {
        dumpSpaceChargePrimaryFieldH5();
    }
    m << level3 << "Compute space-charge fields done." << endl;
    return !interactionHandled;
}

void ParallelTracker::dumpSpaceChargePrimaryFieldH5() const {
    if (!itsDataSink_m || !itsBunch_m) {
        return;
    }

    const long long step = itsBunch_m->getGlobalTrackStep();
    if (!opalx::diagnostics::spaceChargeFieldDumpRequested(
                std::getenv("OPALX_SC_FIELD_H5_STEPS"), step)) {
        return;
    }

    const size_t nContainers = itsBunch_m->getNumParticleContainers();
    std::vector<std::array<Vector_t<double, 3>, 2>> fdByContainer(nContainers);
    const auto moments = momentsOfContainers(true, false, false, {});
    for (auto& fields : fdByContainer) {
        fields[0] = Vector_t<double, 3>(0.0);
        fields[1] = Vector_t<double, 3>(0.0);
    }
    itsDataSink_m->dumpH5(*itsBunch_m, fdByContainer, moments);
}

void ParallelTracker::advanceCollectiveRK4(
        const std::vector<std::shared_ptr<OrbitThreader>>& oths,
        tracking_timing::Region& phaseProfile) {
    using tracking_timing::Stage;
    phaseProfile.switchTo(Stage::Control);
    const double time = itsBunch_m->getT();
    const double dt   = itsBunch_m->getdT();
    applySourcePlaneLoss();
    const auto progress   = spaceChargeEmissionProgress();
    const auto population = itsBunch_m->getTotalNumAllContainers();
    emitFromEmissionSources(time, dt, true);
    const bool birthsIncluded = itsBunch_m->getTotalNumAllContainers() > population;
    phaseProfile.switchTo(Stage::SpaceCharge);
    resetFields();
    opalx::spacecharge::SpaceChargeStepState stageState;
    const bool solved = solveSpaceChargeFields(
            *oths[0], birthsIncluded, progress, rk4StageSolves_m ? &stageState : nullptr);

    phaseProfile.switchTo(Stage::Transport1);
    rk4Stepper_m.advance(*itsBunch_m, [&](double fraction, bool recordMonitors) {
        if (solved && rk4StageSolves_m && fraction != 0.0) {
            // R/P now hold this stage. Keep the outer step index, fractional birth weights
            // and beamline transform (including the fixed cathode). Both midpoint states
            // need their own solve. Population, diagnostics and emission advance only once.
            phaseProfile.switchTo(Stage::SpaceCharge);
            stageState.time = time + fraction * dt;
            spaceChargeSolver_m->solve({spaceChargeContainerActivity_m, stageState});
        }
        const opalx::FieldEvaluationTime stageTime{time, dt, fraction, birthsIncluded};
        phaseProfile.switchTo(Stage::External);
        computeExternalFields(oths, recordMonitors, &stageTime);
        phaseProfile.switchTo(Stage::Transport1);
    });
}

void ParallelTracker::applySourcePlaneLoss() {
    const external_field_timing::Region timer(external_field_timing::Stage::SourceLoss);
    const size_t marked = boundaryControlled_m ? 0 : markBackwardParticlesAtSourcePlane();
    if (marked > 0) {
        Inform msg("ParallelTracker ", *gmsg);
        deleteInvalidParticles(
                true, msg, "backward source-plane particles during field evaluation");
    }
}

/**
 * @copybrief ParallelTracker::computeExternalFields
 */
void ParallelTracker::computeExternalFields(
        const std::vector<std::shared_ptr<OrbitThreader>>& oths, bool recordMonitors,
        const opalx::FieldEvaluationTime* stageTime) {
    // Event integration evaluates fields spatially at each substep, without the
    // coasting threader's path-length index. No continuous RF impulse is added.
    if (hasCyclotronGaps()) return;
    const external_field_timing::Context context;
    using external_field_timing::Region;
    using external_field_timing::Stage;
    // Do not charge previously queued PIC work to the external-field parent.
    if (external_field_timing::inExternalFields) Kokkos::fence();
    IpplTimings::startTimer(fieldEvaluationTimer_m);

    // Source-plane loss has to be handled here, before external fields are evaluated. Deferring it
    // to the post-step invalid-particle cleanup would let particles behind the cathode receive one
    // more field kick.
    //
    // "Source-plane" refers to the X/Y plane at z=R0Z defined through the emitting EMISSIONSOURCE,
    // from where particles are emitted. It can happen that particles land behind the source plane
    // because e.g. of space-charge kicks. Particles with negative z momentum located behind R0Z
    // (with a certain threshold) are then removed from the simulation.
    if (!collectiveRK4_m) applySourcePlaneLoss();

    {
        const Region timer(Stage::FieldPass);
        forEachElementInBunchFrame(
                oths,
                [this, recordMonitors, stageTime](
                        const std::shared_ptr<ElementBase>& element,
                        const std::shared_ptr<ParticleContainer_t>& pc) {
                    // Trial steps must not append monitor records.
                    if (element->getType() != ElementType::MONITOR
                        || (recordMonitors && !spatialRing_m)) {
                        if (stageTime)
                            element->applyAtTime(pc, *stageTime);
                        else
                            element->apply(pc);
                    }
                },
                spatialRing_m, {}, true, stageTime);
    }

    if (recordMonitors && spatialRing_m && !boundaryControlled_m && hasMonitors_m) {
        const Region timer(Stage::MonitorPass);
        // Monitors predict a crossing during dt; unlike field support, their
        // selection must include nearby planes outside the current midpoint.
        forEachElementInBunchFrame(oths, [](const auto& element, const auto& pc) {
            if (element->getType() == ElementType::MONITOR) element->apply(pc);
        });
    }

    if (external_field_timing::inExternalFields) Kokkos::fence();
    IpplTimings::stopTimer(fieldEvaluationTimer_m);
}

/**
 * @copybrief ParallelTracker::forEachElementInBunchFrame
 */
void ParallelTracker::forEachElementInBunchFrame(
        const std::vector<std::shared_ptr<OrbitThreader>>& oths,
        const std::function<void(
                const std::shared_ptr<ElementBase>&, const std::shared_ptr<ParticleContainer_t>&)>&
                func) {
    forEachElementInBunchFrame(oths, func, false);
}

void ParallelTracker::forEachElementInBunchFrame(
        const std::vector<std::shared_ptr<OrbitThreader>>& oths,
        const std::function<void(
                const std::shared_ptr<ElementBase>&, const std::shared_ptr<ParticleContainer_t>&)>&
                func,
        bool spatialCandidates,
        const std::function<void(
                const std::shared_ptr<ElementBase>&, const std::shared_ptr<ParticleContainer_t>&,
                const CoordinateSystemTrafo&)>& apertureFunc,
        bool frameAwareFields, const opalx::FieldEvaluationTime* stageTime) {
    using external_field_timing::Region;
    using external_field_timing::Stage;
    const auto cyclotronSectors =
            ringPeriod_m > 0 ? itsOpalBeamline_m.getElementByType(ElementType::CYCLOTRONSECTOR)
                             : ElementList{};
    const size_t nContainers = itsBunch_m->getNumParticleContainers();
    for (size_t ci = 0; ci < nContainers; ++ci) {
        if (!itsBunch_m->isPcActive(ci)) {
            continue;
        }
        auto pc = itsBunch_m->getParticleContainer(ci);
        if (!pc) {
            continue;
        }
        // Each container queries its own species' threaded orbit / IndexMap.
        if (ci >= oths.size() || !oths[ci]) {
            continue;
        }

        tracking_timing::Region apertureQuery(
                tracking_timing::Stage::ApertureQuery, tracking_timing::inApertures);
        // Bunch bounds for this container; an empty container queries the path length itself.
        // The spatial candidate search reads them only to select cyclotron sectors.
        Vector_t<double, 3> rmin(0.0), rmax(0.0);
        if (pc->getTotalNum() > 0
            && (stageTime || !spatialCandidates || !cyclotronSectors.empty())) {
            const Region timer(Stage::Bounds);
            const auto bounds = opalx::moments::compute(*pc, Moment::Bounds);
            rmin              = bounds.minR();
            rmax              = bounds.maxR();
        }

        // Get elements at bunch position. The bunch's local-Z bounds are mapped to a path-length
        // centre + half-width for the s-keyed IndexMap query. Short-bunch / straight-reference-path
        // approximation: local-Z adds linearly to the path length s (exact only for a straight
        // reference path).
        IndexMap::value_t elements;
        if (spatialCandidates && !stageTime) {
            const Region candidateTimer(Stage::Candidates);
            // Conservative spatial candidate set for curved trajectories. The
            // existing per-element device kernels apply their exact support test.
            const auto all     = itsOpalBeamline_m.getElements();
            const auto lattice = deviceRingFields_m;
            Kokkos::View<int*> active;
            {
                const Region timer(Stage::CandidateAlloc);
                active = Kokkos::View<int*>("Boris::activeElements", all.size());
            }
            const auto r      = pc->R.getView();
            const auto& frame = pc->getToLabTrafo();
            const device_external::Rigid toLab{frame.getOrigin(), frame.getRotationMatrix()};
            Region scanTimer(Stage::CandidateScan);
            Kokkos::parallel_for(
                    "Boris::spatialCandidates", pc->getLocalNum(), KOKKOS_LAMBDA(size_t i) {
                        const auto lab = toLab.pointTo(r(i));
                        for (size_t j = 0; j < lattice.elements.extent(0); ++j)
                            if (lattice.elements(j).contains(lab))
                                Kokkos::atomic_exchange(&active(j), 1);
                    });
            scanTimer.stop();
            Region copyTimer(Stage::CandidateCopy);
            auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), active);
            copyTimer.stop();
            // Element application and frame changes operate on local particles
            // only. Keep these flags local: this pointer-ordered element set
            // has no common index across MPI ranks. The timestep decision is
            // separately collective in boundaryCrossed().
            const Region hostTimer(Stage::CandidateHost);
            size_t j = 0;
            for (const auto& element : all) {
                if (host(j++)) elements.insert(element);
            }
        } else
            try {
                const Region timer(Stage::PathQuery);
                const double centre = pc->get_sPos() + 0.5 * (rmax(2) + rmin(2));
                elements            = oths[ci]->query(centre, rmax(2) - rmin(2));
            } catch (IndexMap::OutOfBounds& e) {
                globalEOL_m = true;
                if (!stageTime) continue;
            }

        if (stageTime) {
            // The path index still provides end-of-line and monitor lookup. Field candidates
            // come from the actual stage box, identical on every rank after the bounds reduction.
            const Region timer(Stage::Candidates);
            std::erase_if(elements, [](const auto& element) {
                return element->getType() != ElementType::MONITOR;
            });
            if (pc->getTotalNum() > 0) {
                for (const auto& element : rk4StageElements_m) {
                    const auto toLocal = itsOpalBeamline_m.getMisalignment(element)
                                         * (itsOpalBeamline_m.getCSTrafoLab2Local(element)
                                            * pc->getToLabTrafo());
                    if (fieldMayIntersect(*element, toLocal, rmin, rmax)) elements.insert(element);
                }
            }
        }

        // The threader's measured first-turn period is not TRACK's orbit or
        // every physical particle's orbit. Select mapped sectors spatially at
        // the current midpoint, even when their path-index membership differs.
        if (!stageTime && !cyclotronSectors.empty())
            elements = device_external::selectCyclotronCandidates(
                    cyclotronSectors, pc->getToLabTrafo(), rmin, rmax, std::move(elements));

        // Frame round trips do not commute exactly in floating point. Use the
        // prepared occurrence order for spatial cyclotron callbacks as well as
        // bare analytic rings. RK4 also uses the same order on every rank for field
        // kernels that perform bunch-wide collectives.
        Region orderTimer(Stage::CandidateOrder);
        const auto ordered =
                (stageTime || !cyclotronSectors.empty() || (spatialRing_m && bareTracking_m))
                        ? device_external::orderedCandidates(itsOpalBeamline_m, elements)
                        : std::vector<std::shared_ptr<ElementBase>>(
                                  elements.begin(), elements.end());
        orderTimer.stop();
        apertureQuery.stop();
        for (const auto& element : ordered) {
            if (apertureFunc && !element->getFlagDeleteOnTransverseExit()) continue;
            Region setupTimer(Stage::FrameSetup);
            CoordinateSystemTrafo refToLocalCSTrafo =
                    (itsOpalBeamline_m.getMisalignment(element)
                     * (itsOpalBeamline_m.getCSTrafoLab2Local(element) * pc->getToLabTrafo()));

            setupTimer.stop();
            if (apertureFunc) {
                const tracking_timing::Region apertureMark(tracking_timing::Stage::ApertureMark);
                apertureFunc(element, pc, refToLocalCSTrafo);
                continue;
            }
            if (frameAwareFields) {
                const Region timer(Stage::ElementApply);
                if (device_external::applyInBunchFrame(*element, pc, refToLocalCSTrafo, stageTime))
                    continue;
            }
            CoordinateSystemTrafo localToRefCSTrafo = refToLocalCSTrafo.inverted();

            {
                const Region timer(Stage::ToLocal);
                const tracking_timing::Region apertureFrame(
                        tracking_timing::Stage::ApertureFrames, tracking_timing::inApertures);
                pc->transformBunch(refToLocalCSTrafo);
            }

            {
                const Region timer(Stage::ElementApply);
                const tracking_timing::Region apertureMark(
                        tracking_timing::Stage::ApertureMark, tracking_timing::inApertures);
                func(element, pc);
            }

            {
                const Region timer(Stage::ToBunch);
                const tracking_timing::Region apertureFrame(
                        tracking_timing::Stage::ApertureFrames, tracking_timing::inApertures);
                pc->transformBunch(localToRefCSTrafo);
            }
        }
    }
}

/**
 * @copybrief ParallelTracker::applyElementApertures
 */
size_t ParallelTracker::applyElementApertures(
        const std::vector<std::shared_ptr<OrbitThreader>>& oths) {
    // The restricted sector/gap path checks its own field support during stepping.
    if (hasCyclotronGaps()) return 0;
    const tracking_timing::ApertureContext apertureContext;
    size_t localMarked = 0;
    forEachElementInBunchFrame(
            oths, {}, false,
            [&localMarked](
                    const std::shared_ptr<ElementBase>& element,
                    const std::shared_ptr<ParticleContainer_t>& pc,
                    const CoordinateSystemTrafo& toLocal) {
                // Keep the same element-specific virtual aperture predicate.
                localMarked += element->markOutsideAperture(pc, &toLocal);
            });

    size_t globalMarked = 0;
    ippl::Comm->allreduce(localMarked, globalMarked, 1, std::plus<size_t>());
    return globalMarked;
}

/**
 * @copybrief ParallelTracker::emitFromEmissionSources
 */
void ParallelTracker::emitFromEmissionSources(double t, double dt, bool atBirth) {
    const auto& containers = itsBunch_m->getParticleContainers();
    for (size_t ci = 0; ci < containers.size(); ++ci) {
        const auto& pc = containers[ci];
        if (!pc) {
            continue;
        }
        if (itsBunch_m->pcAtSStop(ci)) {
            continue;
        }

        // Record the extent of the position array before emission. If an internal resize
        // (Kokkos::realloc) happens during emission, the extent of R will change and we can
        // flag this as an error.
        const size_t extentBeforeEmission = pc->R.size();

        CoordinateSystemTrafo refToGun =
                itsOpalBeamline_m.getCSTrafoLab2Local() * pc->getToLabTrafo();
        pc->transformBunch(refToGun);
        if (ci < emittingSamplers_m.size()) {
            for (const auto& sampler : emittingSamplers_m[ci]) {
                if (sampler) {
                    if (atBirth)
                        sampler->emitParticlesAtBirth(t, dt);
                    else
                        sampler->emitParticles(t, dt);
                }
            }
        }
        pc->transformBunch(refToGun.inverted());

        pc->setM(pc->getMassPerParticle());
        pc->setQ(pc->getChargePerParticle());
        // itsBunch_m->updateNumTotal(); // handled internally by ippl

        // Sanity guard: the total number of macroparticles in the bunch must
        // never exceed the globally configured BEAM::NALLOC value. Overshooting
        // this limit would trigger internal reallocations in the particle
        // container and silently drop already-tracked particles/delete their data in the particle
        // attributes. This is only a check for the number of local particles.
        const size_t extentAfterEmission = pc->R.size();
        if (extentAfterEmission != extentBeforeEmission) {
            throw OpalException(
                    "ParallelTracker::emitFromEmissionSources",
                    "Local particle storage was resized during emission (likely due to "
                    "over-emission causing a Kokkos::realloc). This leads to loss of "
                    "previously tracked particles. Please increase the total number of "
                    "macroparticles or adjust NPARTDIST / the emission profile. If you are "
                    "using emission sources, please check the emission profile and adjust "
                    "the number of particles emitted.");
        }
    }
    itsBunch_m->refreshPcActiveAfterEmit();
}

size_t ParallelTracker::applyGlobalProcesses(double dt) {
    const size_t nContainers        = itsBunch_m->getNumParticleContainers();
    const long long globalTrackStep = itsBunch_m->getGlobalTrackStep();
    size_t nMarked                  = 0;

    for (size_t ci = 0; ci < nContainers; ++ci) {
        auto pc = itsBunch_m->getParticleContainer(ci);
        if (!pc) {
            continue;
        }
        const auto& processes = pc->getGlobalProcesses();
        if (processes.empty()) {
            continue;
        }
        for (const auto& process : processes) {
            if (process) {
                nMarked += process->apply(*pc, dt, globalTrackStep, ci);
            }
        }
    }
    // A decay may have put the first particles into an empty daughter container. Switch it on
    // now, so its particles take part in the next step's first push. nMarked is the global
    // count, so every rank does the same.
    if (nMarked > 0) {
        itsBunch_m->refreshPcActiveAfterEmit();
    }
    return nMarked;
}

size_t ParallelTracker::deleteInvalidParticles(
        bool activeOnly, Inform& m, const std::string& reason) {
    const size_t nContainers = itsBunch_m->getNumParticleContainers();
    size_t nDeleted          = 0;

    for (size_t ci = 0; ci < nContainers; ++ci) {
        if (activeOnly && !itsBunch_m->isPcActive(ci)) {
            continue;
        }
        auto pc = itsBunch_m->getParticleContainer(ci);
        if (!pc) {
            continue;
        }

        const size_t nContainerDeleted = pc->deleteInvalidParticles();
        nDeleted += nContainerDeleted;
        if (nContainerDeleted > 0) {
            m << level2 << "Deleted " << nContainerDeleted << " particles marked by " << reason
              << ", " << pc->getTotalNum() << " remaining (container " << ci << ")." << endl;
        }
    }

    return nDeleted;
}

size_t ParallelTracker::markBackwardParticlesAtSourcePlane() {
    /// \todo this function should probably be integrated as a GunSource element similar to old
    /// OPAL.
    if (spaceChargeSolver_m == nullptr) {
        return 0;
    }

    using namespace opalx::spacecharge;
    if (dirichletPlane_m.kind == DirichletPlaneType::None) {
        return 0;
    }

    const double sourcePlaneZ = dirichletPlane_m.planeZ;
    // Legacy OPAL's SOURCE element is 5 cm long and is shifted upstream from ELEMEDGE.
    // Source::apply deletes only once a particle crosses the element-local entrance plane
    // (Rz <= 0), not when it crosses the cathode/image plane at ELEMEDGE.
    constexpr double legacySourceLength = 0.05;
    const double sourceLossPlaneZ       = sourcePlaneZ - legacySourceLength;

    size_type localTotalMarked = 0;
    const size_t nContainers   = itsBunch_m->getNumParticleContainers();
    for (size_t ci = 0; ci < nContainers; ++ci) {
        if (!itsBunch_m->isPcActive(ci)) {
            continue;
        }

        auto pc = itsBunch_m->getParticleContainer(ci);
        if (!pc || pc->getLocalNum() == 0) {
            continue;
        }

        const CoordinateSystemTrafo refToSource =
                itsOpalBeamline_m.getCSTrafoLab2Local() * pc->getToLabTrafo();
        const matrix3x3_t rotation       = refToSource.getRotationMatrix();
        const Vector_t<double, 3> origin = refToSource.getOrigin();

        auto Rview   = pc->R.getView();
        auto Pview   = pc->P.getView();
        auto invalid = pc->InvalidMask.getView();

        size_type localMarked  = 0;
        const size_type nLocal = static_cast<size_type>(pc->getLocalNum());
        Kokkos::parallel_reduce(
                "ParallelTracker::markBackwardParticlesAtSourcePlane", nLocal,
                KOKKOS_LAMBDA(const size_type i, size_type& count) {
                    Vector_t<double, 3> delta(0.0);
                    for (unsigned d = 0; d < 3; ++d) {
                        delta[d] = Rview(i)[d] - origin[d];
                    }
                    const Vector_t<double, 3> localR = prod_vector(rotation, delta);
                    const Vector_t<double, 3> localP = prod_vector(rotation, Pview(i));
                    const bool backwards   = localR[2] <= sourceLossPlaneZ && localP[2] < 0.0;
                    const bool newlyMarked = backwards && !invalid(i);
                    invalid(i)             = invalid(i) || backwards;
                    count += newlyMarked ? 1 : 0;
                },
                localMarked);
        Kokkos::fence();

        localTotalMarked += localMarked;
    }

    size_type globalTotalMarked = 0;
    ippl::Comm->allreduce(localTotalMarked, globalTotalMarked, 1, std::plus<size_type>());
    return static_cast<size_t>(globalTotalMarked);
}

/** Trial support checks use the same total midpoint E/B as the eventual kick.
 * No particle is kicked here. All flags are reduced before choosing a shared dt.
 */
bool ParallelTracker::boundaryCrossed(double dt) {
    const auto pc     = itsBunch_m->getParticleContainer();
    const auto& frame = pc->getToLabTrafo();
    const device_external::Rigid toLab{frame.getOrigin(), frame.getRotationMatrix()};
    const auto lattice = deviceRingFields_m;
    const auto r = pc->R.getView(), p = pc->P.getView();
    const auto e = pc->E.getView(), b = pc->B.getView();
    const auto ids           = pc->ID.getView();
    const auto controlStride = boundaryControlStride_m;
    const double mass = pc->getReference()->getM(), charge = pc->getReference()->getQ();
    int local = 0, localInvalid = 0;
    Kokkos::parallel_reduce(
            "Boris::supportTrial", pc->getLocalNum(),
            KOKKOS_LAMBDA(size_t i, int& crossed, int& invalid) {
                const auto start = boris_midpoint::halfDrift(r(i), p(i), -dt);
                const auto end = boris_midpoint::endpoint(r(i), p(i), e(i), b(i), dt, mass, charge);
                const auto labStart    = toLab.pointTo(start);
                const auto labMidpoint = toLab.pointTo(r(i));
                const auto labEnd      = toLab.pointTo(end.position);
                bool finite            = Kokkos::isfinite(dot(p(i), p(i)))
                              && Kokkos::isfinite(dot(end.momentum, end.momentum));
                for (unsigned d = 0; d < 3; ++d) {
                    finite = finite && Kokkos::isfinite(r(i)(d)) && Kokkos::isfinite(p(i)(d))
                             && Kokkos::isfinite(e(i)(d)) && Kokkos::isfinite(b(i)(d))
                             && Kokkos::isfinite(labStart(d)) && Kokkos::isfinite(labMidpoint(d))
                             && Kokkos::isfinite(labEnd(d)) && Kokkos::isfinite(end.momentum(d));
                }
                if (!finite) {
                    ++invalid;
                    return;
                }
                if (!experimental_boundary::selected(ids(i), controlStride)) return;
                if (lattice.differentSupport(labStart, labMidpoint)
                    || lattice.differentSupport(labStart, labEnd))
                    ++crossed;
            },
            Kokkos::Sum<int>(local), Kokkos::Sum<int>(localInvalid));
    int invalid = 0;
    ippl::Comm->allreduce(localInvalid, invalid, 1, std::plus<int>());
    if (invalid)
        throw OpalException(
                "ParallelTracker::boundaryCrossed",
                "Nonfinite particle state or fields in a Boris midpoint trial.");
    // The existing collective trial wrapper publishes a root-only exception
    // before any rank enters the final reduction. Encode the Boolean as 1/2
    // because that wrapper validates a finite, strictly positive result.
    const double referenceCrossing =
            track_reference::collectiveTerminalStep(ippl::Comm->getCommunicator(), [&] {
                const auto r0  = pc->getRefPartR();
                const auto rm  = boris_midpoint::halfDrift(r0, pc->getRefPartP(), dt);
                const auto end = track_reference::advanceInBeamline(
                        itsOpalBeamline_m, *pc->getReference(), {r0, pc->getRefPartP()}, dt,
                        itsBunch_m->getT() + dt, false);
                for (unsigned d = 0; d < 3; ++d)
                    if (!std::isfinite(r0(d)) || !std::isfinite(rm(d))
                        || !std::isfinite(end.position(d)) || !std::isfinite(end.momentum(d)))
                        throw std::runtime_error(
                                "Nonfinite reference state in a Boris midpoint trial");
                const auto initial = itsOpalBeamline_m.getElements(r0);
                return initial != itsOpalBeamline_m.getElements(rm)
                                       || initial != itsOpalBeamline_m.getElements(end.position)
                               ? 2.
                               : 1.;
            });
    if (ippl::Comm->rank() == 0 && referenceCrossing == 2.) ++local;
    int global = 0;
    ippl::Comm->allreduce(local, global, 1, std::plus<int>());
    return global != 0;
}

/** Undo only an uncommitted first drift. PIC may have migrated particles, so
 * reconstruct on current ownership from midpoint R and unchanged P, never from
 * index-matched scratch views. Solver frame roundoff is not exactly reversible.
 */
void ParallelTracker::reverseTrialDrift(double dt) {
    const auto pc = itsBunch_m->getParticleContainer();
    const auto r = pc->R.getView(), p = pc->P.getView();
    Kokkos::parallel_for(
            "Boris::rejectHalfDrift", pc->getLocalNum(),
            KOKKOS_LAMBDA(size_t i) { r(i) = boris_midpoint::halfDrift(r(i), p(i), -dt); });
    Kokkos::fence();
}

void ParallelTracker::prepareBoundaryStep(
        BorisPusher& pusher, const std::vector<std::shared_ptr<OrbitThreader>>& oths,
        boris_step::Control& schedule) {
    for (;;) {
        ++boundaryTrials_m;
        boundaryStepDt_m = schedule.step();
        changeDT();
        if (schedule.canSplit() && boundaryStepDt_m > deviceRingFields_m.maximumStep) {
            ++boundaryRejected_m;
            schedule.split();
            continue;
        }
        if (spaceChargeFieldUpdate_m == SpaceChargeFieldUpdate::PRESTEP) {
            resetFields();
            computeSpaceChargeFields(*oths[0]);
        }
        timeIntegration1(pusher);
        if (spaceChargeFieldUpdate_m == SpaceChargeFieldUpdate::MIDPOINT) {
            resetFields();
            computeSpaceChargeFields(*oths[0]);
        }
        computeExternalFields(oths);
        const bool crossed = boundaryCrossed(boundaryStepDt_m);
        if (!schedule.canSplit() || !crossed) {
            // Commit monitor records once at the accepted midpoint. Passive
            // PROBEs are recorded separately and do not require this traversal.
            if (hasMonitors_m)
                forEachElementInBunchFrame(oths, [](const auto& element, const auto& pc) {
                    if (element->getType() == ElementType::MONITOR) element->apply(pc);
                });
            return;
        }
        reverseTrialDrift(boundaryStepDt_m);
        ++boundaryRejected_m;
        schedule.split();
    }
}

/**
 * @copybrief ParallelTracker::resetFields
 */
void ParallelTracker::resetFields() {
    const size_t n = itsBunch_m->getNumParticleContainers();
    for (size_t i = 0; i < n; ++i) {
        if (!itsBunch_m->isPcActive(i)) {
            continue;
        }
        auto pc = itsBunch_m->getParticleContainer(i);
        if (!pc) {
            continue;
        }
        pc->E = 0;
        pc->B = 0;
    }
}

/**
 * @brief Boris position push in unitless coordinates (per-particle dt via pusher internals).
 * @param pusher Boris pusher.
 * @param pc     Non-null target particle container.
 */
void ParallelTracker::pushParticles(
        const BorisPusher& pusher, PartBunch_t::ParticleContainer_t& pc) {
    // Per-particle dt is used so that newly emitted particles with fractional dt
    // (sampled during emission) are pushed proportionally to their sub-timestep fraction.
    pc.switchToUnitlessPositions();

    const auto Rview  = pc.R.getView();
    const auto Pview  = pc.P.getView();
    const auto dtview = pc.dt.getView();

    Kokkos::parallel_for(
            "pushParticles", pc.getLocalNum(), KOKKOS_LAMBDA(const size_t i) {
                if (dtview(i) == 0.0) return;
                // Half drift: x_{n+1/2} = x_n + (dt/2) * v; unitless form via pusher.push(..., 0).
                // TODO: verify sign convention for half-step push.
                Vector_t<double, 3> x = Rview(i);
                pusher.push(
                        x, Pview(i),
                        0);  // this 0 is "dt" that is not used with unitless positions!
                Rview(i) = x;
            });

    pc.switchOffUnitlessPositions();
    // TODO: pc->update() changes results on single rank; keep disabled until investigated.
    // itsBunch_m->getParticleContainer()->update();
    Kokkos::fence();
    ippl::Comm->barrier();
}

/**
 * @brief Boris velocity kick from E and B using per-particle dt.
 * @param pusher Boris pusher.
 * @param pc     Non-null target particle container.
 */
void ParallelTracker::kickParticles(
        const BorisPusher& pusher, PartBunch_t::ParticleContainer_t& pc) {
    Inform m("ParallelTracker::kickParticles");

    // auto Rview  = pc.R.getView();
    auto Pview  = pc.P.getView();
    auto dtview = pc.dt.getView();
    auto Efview = pc.E.getView();
    auto Bfview = pc.B.getView();
    m << level5 << "Got particle views for kick operation." << endl;
    // Mass (eV) and charge (proton charges) from this container's reference particle,
    // passed explicitly into BorisPusher::kick for GPU-safe kernels.

    const PartData& ref = *pc.getReference();
    const double mass   = ref.getM();
    const double charge = ref.getQ();
    Kokkos::parallel_for(
            "kickParticles", pc.getLocalNum(), KOKKOS_LAMBDA(const size_t i) {
                // Boris kick: Birdsall & Langdon (1985), ch. 4-4 (non-relativistic) and ch. 15-4
                // (relativistic); scaled P = (v/c)*gamma, mass in rest energy units.
                Vector_t<double, 3> p = Pview(i);
                // TODO: consider dropping unused R/dt arguments from kick when API allows.
                pusher.kick(0, p, Efview(i), Bfview(i), dtview(i), mass, charge);
                Pview(i) = p;
            });
    /*
    Wait until everyone completed the kick operation before proceeding. For now,
    this is just a precaution and could be removed for a small performance gain
    (technically, these shouldn't be necessary!).
    */
    Kokkos::fence();
    ippl::Comm->barrier();

    m << level5 << "Completed parallel kick operation." << endl;
}

void ParallelTracker::evolveSpinTBMT() {
    const size_t n = itsBunch_m->getNumParticleContainers();
    for (size_t i = 0; i < n; ++i) {
        if (!itsBunch_m->isPcActive(i)) {
            continue;
        }
        auto pc = itsBunch_m->getParticleContainer(i);
        if (!pc || !pc->hasSpin()) {
            continue;
        }
        evolveSpinHalfStep(*pc);
    }
}

void ParallelTracker::evolveSpinHalfStep(PartBunch_t::ParticleContainer_t& pc) {
    const PartData& ref = *pc.getReference();
    const double mass   = ref.getM();
    const double charge = ref.getQ();
    const double anom   = ref.getAnomaly();

    auto Polview = pc.Pol.getView();
    auto Pview   = pc.P.getView();
    auto Efview  = pc.E.getView();
    auto Bfview  = pc.B.getView();
    auto dtview  = pc.dt.getView();

    SpinTBMTPusher spinPusher;
    Kokkos::parallel_for(
            "evolveSpinHalfStep", pc.getLocalNum(), KOKKOS_LAMBDA(const size_t j) {
                spinPusher.evolve(
                        Polview(j), Pview(j), Efview(j), Bfview(j), 0.5 * dtview(j), mass, charge,
                        anom);
            });
    Kokkos::fence();
}

// --- Helpers (beamline, dt, bounds, I/O) ---

/**
 * @copybrief ParallelTracker::prepareSections
 */
void ParallelTracker::prepareSections() {
    // Calls ParallelTracker::visitBeamline() -> TBeamline::iterate() ->
    // For each element:
    // FlaggedElemPtr::accept() -> DefaultVisitor::visitFlaggedElmPtr() ->
    // ElementBase::accept() -> ParallelTracker::visit[ElemName]() ->
    // OpalBeamline::visit([ElemName], bunch):
    // This initialises the ElementList elements_m object of OpalBeamline
    // with clones of all the elements
    probeConfigs_m.clear();
    itsBeamline_m.accept(*this);

    // Sorts the elements in OpalBeamline::elements_m by starting position
    itsOpalBeamline_m.prepareSections();

    // Cache the occurrences after cloning each prepared beamline.
    hasMonitors_m = !itsOpalBeamline_m.getElementByType(ElementType::MONITOR).empty();
    rk4StageElements_m.clear();
    if (collectiveRK4_m) {
        for (const auto& element : itsOpalBeamline_m.getElementByType(ElementType::ANY)) {
            switch (element->getType()) {
                case ElementType::BOX:
                case ElementType::COLLIMATOR:
                case ElementType::DRIFT:
                case ElementType::LASER:
                case ElementType::MARKER:
                case ElementType::MONITOR:
                case ElementType::PROBE:
                case ElementType::SOURCE:
                case ElementType::VACUUM:
                    break;  // Passive elements and diagnostics do not add a Lorentz force.
                default:
                    rk4StageElements_m.push_back(element);
            }
        }
    }

    // Computes the coordinate transformations for non-straight sections
    itsOpalBeamline_m.compute3DLattice();

    // Write 3D Lattice
    // Passive PROBEs are not lattice elements. Add their already-global display
    // planes only to the export mesh, never to field selection or placement.
    MeshGenerator displayMesh;
    if (ippl::Comm->rank() == 0)
        for (const auto& probe : probeConfigs_m)
            displayMesh.addProbe(probe.segment.start, probe.segment.end);
    itsOpalBeamline_m.save3DLattice(displayMesh);
    itsOpalBeamline_m.save3DInput();
}

/**
 * @copybrief ParallelTracker::selectDT
 */
void ParallelTracker::selectDT() {
    double selectedDt        = dtCurrentTrack_m;
    double emissionDt        = std::numeric_limits<double>::max();
    bool hasEmissionDt       = false;
    const double currentTime = itsBunch_m->getT();

    for (const auto& samplers : emittingSamplers_m) {
        for (const auto& sampler : samplers) {
            if (!sampler || sampler->isEmissionDone(currentTime)) {
                continue;
            }
            const double samplerDt = sampler->getEmissionTimeStep();
            if (samplerDt > 0.0) {
                emissionDt    = std::min(emissionDt, samplerDt);
                hasEmissionDt = true;
            }
        }
    }

    if (hasEmissionDt) {
        selectedDt = emissionDt;
    }
    if (terminalStepDt_m > 0) selectedDt = std::min(selectedDt, terminalStepDt_m);
    if (boundaryStepDt_m > 0) selectedDt = std::min(selectedDt, boundaryStepDt_m);
    itsBunch_m->setdT(selectedDt);
}

/**
 * @copybrief ParallelTracker::changeDT
 */
void ParallelTracker::changeDT() {
    Inform m("ParallelTracker::changeDT");
    selectDT();
    double newdT = itsBunch_m->getdT();
    for (const auto& pc : itsBunch_m->getParticleContainers()) {
        if (pc) {
            pc->dt = newdT;
        }
    }
    m << level5 << "Changed particle container time step to " << newdT << "." << endl;
}

/**
 * @copybrief ParallelTracker::activateEmittingContainers
 */
void ParallelTracker::activateEmittingContainers(double t) {
    for (size_t i = 0; i < emittingSamplers_m.size(); ++i) {
        for (const auto& sampler : emittingSamplers_m[i]) {
            if (sampler && !sampler->isEmissionDone(t)) {
                itsBunch_m->setPcActive(i);
                break;
            }
        }
    }
}

/**
 * @copybrief ParallelTracker::computeInitialBounds
 */
void ParallelTracker::computeInitialBounds(Vector_t<double, 3>& rmin, Vector_t<double, 3>& rmax) {
    std::vector<const ParticleContainer_t*> containers;
    for (const auto& pc : itsBunch_m->getParticleContainers()) {
        if (pc) {
            containers.push_back(pc.get());
        }
    }
    // Empty containers contribute nothing; without any particle the box is a point at the origin.
    const auto bounds = opalx::moments::compute(containers, Moment::Bounds);
    rmin              = bounds.minR();
    rmax              = bounds.maxR();
}

/**
 * @copybrief ParallelTracker::printInitialContainerRefs
 */
void ParallelTracker::printInitialContainerRefs(Inform& m) const {
    const auto& particleContainers = itsBunch_m->getParticleContainers();
    for (size_t i = 0; i < particleContainers.size(); ++i) {
        const auto& pc = particleContainers[i];
        if (!pc) {
            m << level3 << "ParallelTrack: container " << i << " is null." << endl;
            continue;
        }
        if (pc->getTotalNum() > 0) {
            // Collective; evaluated on every rank before the rank-filtered log line.
            const double meanPz = opalx::moments::compute(*pc, Moment::MeanMomentum).meanP()(2);
            m << level3 << "ParallelTrack (container " << i << "): momentum z = " << meanPz << "\n"
              << "RefPartR (container " << i << ") = " << pc->getRefPartR() << "\n"
              << "RefPartP (container " << i << ") = " << pc->getRefPartP() << endl;
        } else {
            m << level3 << "ParallelTrack: container " << i
              << " empty; total particles = " << itsBunch_m->getTotalNumAllContainers() << "\n"
              << "RefPartR (container " << i << ") = " << pc->getRefPartR() << "\n"
              << "RefPartP (container " << i << ") = " << pc->getRefPartP() << endl;
        }
    }
}

/**
 * @copybrief ParallelTracker::updateReference
 */
void ParallelTracker::updateReference(const BorisPusher& pusher) {
    Inform m("ParallelTracker::updateReference");
    tracking_timing::timed(tracking_timing::Stage::RefAdvance, [&] {
        updateReferenceParticles(pusher);
    });
    tracking_timing::timed(tracking_timing::Stage::RefFrame, [&] {
        updateRefToLabCSTrafo();
    });
    m << level5 << "Updated reference particles." << endl;
}

/**
 * @copybrief ParallelTracker::updateReferenceParticles
 */
void ParallelTracker::updateReferenceParticles(const BorisPusher& /*pusher*/) {
    const double dt = std::min(itsBunch_m->getT(), itsBunch_m->getdT());

    const size_t n = itsBunch_m->getNumParticleContainers();
    for (size_t i = 0; i < n; ++i) {
        // A decay daughter container has no reference particle of its own. Its root keeps
        // moving while any of its daughter containers is tracked, even when the root is empty.
        if (itsBunch_m->isFollower(i) || !itsBunch_m->referenceMoves(i)) {
            continue;
        }
        auto pcPtr = itsBunch_m->getParticleContainer(i);
        if (!pcPtr) {
            continue;
        }
        auto& pc                = *pcPtr;
        const PartData& refKick = *pc.getReference();
        if (hasCyclotronGaps()) {
            if (pendingEnergyReference_m) {
                pc.getRefPartR()         = pendingReferenceR_m;
                pc.getRefPartP()         = pendingReferenceP_m;
                pendingEnergyReference_m = false;
                continue;
            }
            advanceCyclotronGaps(
                    pc.getRefPartR(), pc.getRefPartP(), itsBunch_m->getT() - dt, dt, refKick.getM(),
                    true);
            continue;
        }
        const track_reference::State start{pc.getRefPartR(), pc.getRefPartP()};
        const auto end =
                collectiveRK4_m
                        ? track_reference::advanceRK4InBeamline(
                                  itsOpalBeamline_m, refKick, start, dt, itsBunch_m->getT())
                        : track_reference::advanceInBeamline(
                                  itsOpalBeamline_m, refKick, start, dt, itsBunch_m->getT(), true);
        pc.getRefPartR() = end.position;
        pc.getRefPartP() = end.momentum;
        if (end.hitMaterial) {
            *gmsg << level1 << "The reference particle hit an element" << endl;
            globalEOL_m = true;
        }
    }
}

/**
 * @copybrief ParallelTracker::updateRefToLabCSTrafo
 */
void ParallelTracker::updateRefToLabCSTrafo() {
    // Map the lab-frame reference position and momentum into the current bunch frame, then
    // move and turn the bunch frame onto them. Momentum is only rotated, not translated.
    const double bunchDT = itsBunch_m->getdT();
    const size_t n       = itsBunch_m->getNumParticleContainers();
    std::vector<CoordinateSystemTrafo> updates(n);  // identity unless the container moved
    for (size_t i = 0; i < n; ++i) {
        if (itsBunch_m->isFollower(i) || !itsBunch_m->referenceMoves(i)) {
            continue;
        }
        auto pc = itsBunch_m->getParticleContainer(i);
        if (pc) {
            updates[i] = pc->updateRefToLabCSTrafo(bunchDT);
        }
    }
    // Decay daughter containers take the same frame change as their root, active or not, so
    // daughters created in this step end up in the root's new frame too.
    for (size_t i = 0; i < n; ++i) {
        if (!itsBunch_m->isFollower(i)) {
            continue;
        }
        const size_t root = itsBunch_m->getPcRoot(i);
        auto pc           = itsBunch_m->getParticleContainer(i);
        auto rootPc       = itsBunch_m->getParticleContainer(root);
        if (pc && rootPc) {
            pc->followFrameOf(*rootPc, updates[root]);
        }
    }
}

/**
 * @copybrief ParallelTracker::copyFollowerReferences
 */
void ParallelTracker::copyFollowerReferences() {
    const size_t n = itsBunch_m->getNumParticleContainers();
    for (size_t i = 0; i < n; ++i) {
        if (!itsBunch_m->isFollower(i)) {
            continue;
        }
        auto pc     = itsBunch_m->getParticleContainer(i);
        auto rootPc = itsBunch_m->getParticleContainer(itsBunch_m->getPcRoot(i));
        if (pc && rootPc) {
            pc->copyReferenceOf(*rootPc);
        }
    }
}

/**
 * @copybrief ParallelTracker::findStartPositions
 */
void ParallelTracker::findStartPositions(const BorisPusher& pusher) {
    // Primary container (index 0) drives segment advances.
    auto primary = itsBunch_m->getParticleContainer(0);

    if (sStart_m <= primary->get_sPos()) {
        return;
    }

    StepSizeConfig stepSizesCopy(stepSizes_m);

    double t = 0.0;
    itsBunch_m->setT(t);

    dtCurrentTrack_m = stepSizesCopy.getdT();
    selectDT();

    const auto& containers = itsBunch_m->getParticleContainers();

    while (true) {
        autophaseCavities(pusher);

        t += itsBunch_m->getdT();
        itsBunch_m->setT(t);

        std::vector<Vector_t<double, 3>> oldRs(containers.size());
        for (size_t i = 0; i < containers.size(); ++i) {
            if (containers[i]) {
                oldRs[i] = containers[i]->getRefPartR();
            }
        }

        updateReferenceParticles(pusher);

        for (size_t i = 0; i < containers.size(); ++i) {
            if (!containers[i] || itsBunch_m->isFollower(i)) {
                continue;
            }
            Vector_t<double, 3> dR = containers[i]->getRefPartR() - oldRs[i];
            containers[i]->set_sPos(containers[i]->get_sPos() + euclidean_norm(dR));
        }

        Vector_t<double, 3> tmp =
                primary->getRefPartP() * Physics::c / Util::getGamma(primary->getRefPartP());
        double speed = euclidean_norm(tmp);

        if (primary->get_sPos() > stepSizesCopy.getSStop()) {
            ++stepSizesCopy;

            if (stepSizesCopy.reachedEnd()) {
                --stepSizesCopy;
                const double sTarget    = stepSizesCopy.getSStop();
                const double tauPrimary = (sTarget - primary->get_sPos()) / speed;
                itsBunch_m->setT(itsBunch_m->getT() + tauPrimary);
                for (size_t i = 0; i < containers.size(); ++i) {
                    const auto& pc = containers[i];
                    if (!pc || itsBunch_m->isFollower(i)) {
                        continue;
                    }
                    Vector_t<double, 3> pv =
                            pc->getRefPartP() * Physics::c / Util::getGamma(pc->getRefPartP());
                    double speed_i = euclidean_norm(pv);
                    double tau_i   = (sTarget - pc->get_sPos()) / speed_i;
                    pc->applyFractionalStep(pusher, tau_i, sStart_m);
                }

                break;
            }

            dtCurrentTrack_m = stepSizesCopy.getdT();
            selectDT();
        }

        if (std::abs(primary->get_sPos() - sStart_m) <= 0.5 * itsBunch_m->getdT() * speed) {
            const double sTarget    = sStart_m;
            const double tauPrimary = (sTarget - primary->get_sPos()) / speed;
            itsBunch_m->setT(itsBunch_m->getT() + tauPrimary);
            for (size_t i = 0; i < containers.size(); ++i) {
                const auto& pc = containers[i];
                if (!pc || itsBunch_m->isFollower(i)) {
                    continue;
                }
                Vector_t<double, 3> pv =
                        pc->getRefPartP() * Physics::c / Util::getGamma(pc->getRefPartP());
                double speed_i = euclidean_norm(pv);
                double tau_i   = (sTarget - pc->get_sPos()) / speed_i;
                pc->applyFractionalStep(pusher, tau_i, sStart_m);
            }

            break;
        }
    }

    changeDT();
}

bool ParallelTracker::stepLogDue() const {
    return Options::stepInfoFreq > 0
           && itsBunch_m->getGlobalTrackStep() % Options::stepInfoFreq == 0;
}

opalx::moments::Request ParallelTracker::outputMomentsDue(
        const ParticleContainer_t& pc, bool psDump, bool statDump, bool stepLog) const {
    const opalx::moments::Request log =
            stepLog ? opalx::moments::Request(Moment::MeanMomentum) : opalx::moments::Request{};
    return log | DataSink::requiredMoments(psDump, statDump, pc.hasSpin());
}

std::vector<opalx::moments::BeamMoments> ParallelTracker::momentsOfContainers(
        bool psDump, bool statDump, bool stepLog,
        std::span<const opalx::moments::BeamMoments> computed) const {
    const auto& containers = itsBunch_m->getParticleContainers();
    std::vector<opalx::moments::BeamMoments> moments(containers.size());
    for (size_t i = 0; i < containers.size(); ++i) {
        if (!containers[i] || containers[i]->getTotalNum() == 0) {
            continue;
        }
        const opalx::moments::Request request =
                outputMomentsDue(*containers[i], psDump, statDump, stepLog);
        if (request.empty()) {
            continue;
        }
        const bool reuse = i < computed.size() && computed[i].available().contains(request);
        moments[i]       = reuse ? computed[i] : opalx::moments::compute(*containers[i], request);
    }
    return moments;
}

/**
 * @copybrief ParallelTracker::dumpStats
 */
void ParallelTracker::dumpStats(
        long long step, bool psDump, bool statDump,
        std::span<const opalx::moments::BeamMoments> computed) {
    OPALTimer::Timer myt2;
    const size_t totalAll      = itsBunch_m->getTotalNumAllContainers();
    const long long globalStep = itsBunch_m->getGlobalTrackStep();
    const bool printStepInfo   = stepLogDue();

    if (totalAll == 0 && printStepInfo) {
        *gmsg << level1 << "* " << myt2.time() << " "
              << "Step " << std::setw(6) << globalStep << "; "
              << "   -- no emission yet --     "
              << "t= " << Util::getTimeString(itsBunch_m->getT()) << endl;
    }

    // One request per container covers the step log and every output due now.
    tracking_timing::Region outputProfile(tracking_timing::Stage::OutputMoments);
    const auto moments = momentsOfContainers(psDump, statDump, printStepInfo, computed);
    outputProfile.switchTo(tracking_timing::Stage::OutputLog);

    bool anyLogged         = false;
    const auto& containers = itsBunch_m->getParticleContainers();
    for (size_t ci = 0; ci < containers.size(); ++ci) {
        const auto& pc = containers[ci];
        if (!pc || pc->getTotalNum() == 0) {
            continue;
        }
        const double sPos = pc->get_sPos();
        if (std::isnan(sPos) || std::isinf(sPos)) {
            throw OpalException(
                    "ParallelTracker::dumpStats()",
                    "invalid path length s for particle container " + std::to_string(ci));
        }
        if (printStepInfo) {
            *gmsg << level1 << "* " << myt2.time() << " "
                  << "Step " << std::setw(6) << globalStep << " "
                  << "container[" << ci << "] ";
            if (ringPeriod_m > 0.0 && !requestedTurns_m && kineticEnergyStop_m == 0
                && !hasCyclotronGaps()) {
                *gmsg << getRingProgressString(sPos, ringPeriod_m) << ", ";
            } else {
                *gmsg << "at " << Util::getLengthString(sPos) << ", ";
            }
            *gmsg << "t= " << Util::getTimeString(itsBunch_m->getT()) << ", "
                  << "E=" << Util::getEnergyString(moments[ci].meanKineticEnergy()) << endl;
        }
        anyLogged = true;
    }

    outputProfile.stop();
    if (anyLogged || statDump) {
        writePhaseSpace(step, psDump, statDump, moments);
    }
}

/**
 * @copybrief ParallelTracker::hasEndOfLineReached
 */
bool ParallelTracker::hasEndOfLineReached(const BoundingBox& globalBoundingBox) {
    // Old IPPL used OpBitwiseAndAssign() via reduce(); new IPPL needs allreduce
    // so that all ranks receive the result (reduce sends only to root).
    // In-place allreduce avoids the aliased-buffer error of MPI_Reduce.
    ippl::Comm->allreduce(globalEOL_m, 1, std::logical_and<bool>());
    globalEOL_m = globalEOL_m
                  || globalBoundingBox.isOutside(itsBunch_m->getParticleContainer()->getRefPartR());
    return globalEOL_m;
}

/**
 * @copybrief ParallelTracker::setTime
 */
void ParallelTracker::setTime() {
    double newdT = itsBunch_m->getdT();
    for (const auto& pc : itsBunch_m->getParticleContainers()) {
        if (pc) {
            pc->dt = newdT;
        }
    }
}

/**
 * @copybrief ParallelTracker::writePhaseSpace
 */
void ParallelTracker::writePhaseSpace(
        const long long /*step*/, bool psDump, bool statDump,
        std::span<const opalx::moments::BeamMoments> computed) {
    Inform m("ParallelTracker::writePhaseSpace");
    Vector_t<double, 3> externalE, externalB;

    const size_t nContainers = itsBunch_m->getNumParticleContainers();
    std::vector<std::array<Vector_t<double, 3>, 2>> fdByContainer(nContainers);
    tracking_timing::Region outputProfile(tracking_timing::Stage::OutputMoments);
    const auto moments = momentsOfContainers(psDump, statDump, false, computed);
    outputProfile.switchTo(tracking_timing::Stage::OutputFields);

    if (psDump || statDump) {
        for (size_t i = 0; i < nContainers; ++i) {
            auto pc = itsBunch_m->getParticleContainer(i);
            if (!pc || pc->getTotalNum() == 0) {
                fdByContainer[i][0] = Vector_t<double, 3>(0.0);
                fdByContainer[i][1] = Vector_t<double, 3>(0.0);
                continue;
            }
            externalB = Vector_t<double, 3>(0.0);
            externalE = Vector_t<double, 3>(0.0);
            itsOpalBeamline_m.getFieldAt(
                    pc->getRefPartR(), pc->getRefPartP(),
                    itsBunch_m->getT() - 0.5 * itsBunch_m->getdT(), externalE, externalB);
            fdByContainer[i][0] = externalB;
            fdByContainer[i][1] = externalE * Units::Vpm2MVpm;
            m << level5 << "External fields (container " << i << "): externalE = " << externalE
              << ", externalB = " << externalB << endl;
        }
    }

    outputProfile.switchTo(tracking_timing::Stage::OutputWrite);
    if (statDump) {
        const int reportedBinCount =
                spaceChargeSolver_m == nullptr ? 1 : spaceChargeSolver_m->reportedBinCount();
        itsDataSink_m->dumpSDDS(*itsBunch_m, fdByContainer, moments, reportedBinCount, -1.0);
        *gmsg << level3 << "* Wrote beam statistics." << endl;
    }

    if (psDump && itsBunch_m->getTotalNumAllContainers() > 0) {
        itsDataSink_m->dumpH5(*itsBunch_m, fdByContainer, moments);
        *gmsg << level3 << "* Wrote beam phase space." << endl;
    }
}

// --- Autophasing (RF and traveling-wave cavities) ---

/**
 * @copybrief ParallelTracker::updateRFElement
 */
void ParallelTracker::updateRFElement(std::string elName, double maxPhase) {
    Inform m("ParallelTracker::updateRFElement");
    ElementList cavities       = itsOpalBeamline_m.getElementByType(ElementType::RFCAVITY);
    ElementList travelingwaves = itsOpalBeamline_m.getElementByType(ElementType::TRAVELINGWAVE);
    cavities.insert(cavities.end(), travelingwaves.begin(), travelingwaves.end());
    m << level5 << "Got cavities and traveling waves." << endl;

    for (ElementList::iterator fit = cavities.begin(); fit != cavities.end(); ++fit) {
        if ((*fit)->getName() == elName) {
            RFCavity* element = static_cast<RFCavity*>((*fit).get());

            element->setPhasem(maxPhase);
            element->setAutophaseVeto();

            m << level3 << "Restored cavity phase from the h5 file. Name: " << element->getName()
              << ", phase: " << maxPhase << " rad" << endl;
            return;
        }
    }
}

/**
 * @copybrief ParallelTracker::saveCavityPhases
 */
void ParallelTracker::saveCavityPhases() { itsDataSink_m->storeCavityInformation(); }

/**
 * @copybrief ParallelTracker::restoreCavityPhases
 */
void ParallelTracker::restoreCavityPhases() {
    typedef std::vector<MaxPhasesT>::iterator iterator_t;

    if (OpalData::getInstance()->hasPriorTrack() || OpalData::getInstance()->inRestartRun()) {
        iterator_t it  = OpalData::getInstance()->getFirstMaxPhases();
        iterator_t end = OpalData::getInstance()->getLastMaxPhases();
        for (; it < end; ++it) {
            updateRFElement((*it).first, (*it).second);
        }
    }
}

/**
 * @copybrief ParallelTracker::autophaseCavities
 */
void ParallelTracker::autophaseCavities(const BorisPusher& pusher) {
    const PartData& ref = *itsBunch_m->getParticleContainer()->getReference();
    double t            = itsBunch_m->getT();
    Vector_t<double, 3> nextR =
            itsBunch_m->getParticleContainer()->getRefPartR() / (Physics::c * itsBunch_m->getdT());
    pusher.push(nextR, itsBunch_m->getParticleContainer()->getRefPartP(), itsBunch_m->getdT());
    nextR *= Physics::c * itsBunch_m->getdT();

    auto elementSet = itsOpalBeamline_m.getElements(nextR);
    for (auto element : elementSet) {
        if (element->getType() == ElementType::TRAVELINGWAVE) {
            const TravelingWave* TWelement = static_cast<const TravelingWave*>(element.get());
            if (!TWelement->getAutophaseVeto()) {
                CavityAutophaser ap(ref, element);
                ap.getPhaseAtMaxEnergy(
                        itsOpalBeamline_m.transformToLocalCS(
                                element, itsBunch_m->getParticleContainer()->getRefPartR()),
                        itsOpalBeamline_m.rotateToLocalCS(
                                element, itsBunch_m->getParticleContainer()->getRefPartP()),
                        t, itsBunch_m->getdT());
            }

        } else if (element->getType() == ElementType::RFCAVITY) {
            const RFCavity* RFelement = static_cast<const RFCavity*>(element.get());
            if (!RFelement->getAutophaseVeto()) {
                CavityAutophaser ap(ref, element);
                ap.getPhaseAtMaxEnergy(
                        itsOpalBeamline_m.transformToLocalCS(
                                element, itsBunch_m->getParticleContainer()->getRefPartR()),
                        itsOpalBeamline_m.rotateToLocalCS(
                                element, itsBunch_m->getParticleContainer()->getRefPartP()),
                        t, itsBunch_m->getdT());
            }
        }
    }
}

// --- Commented-out legacy / not-in-use implementations (reference only) ---
/*
void ParallelTracker::visitScalingFFAMagnet(const ScalingFFAMagnet& //bend) {
    *gmsg << level4 << "Adding ScalingFFAMagnet" << endl;
    *gmsg << level4 << "passed ScalingFFAMagnet argument not used in
ParallelTracker::visitScalingFFAMagnet" << endl;
}

void ParallelTracker::visitRing(const Ring& ring) {
    *gmsg << level4 << "* ----------------------------- Ring -------------------------------------
*" << endl;

    delete opalRing_m;
    opalRing_m = dynamic_cast<Ring*>(ring.clone());
    myElements.push_back(opalRing_m);
    opalRing_m->initialise(itsBunch_m);

    referenceR     = opalRing_m->getBeamRInit();
    referencePr    = opalRing_m->getBeamPRInit();
    referenceTheta = opalRing_m->getBeamPhiInit();

    if (referenceTheta <= -180.0 || referenceTheta > 180.0) {
        throw OpalException(
            "Error in ParallelTracker::visitRing", "PHIINIT is out of [-180, 180)!");
    }

    referenceZ  = 0.0;
    referencePz = 0.0;

    referencePtot = itsReference.getGamma() * itsReference.getBeta();
    referencePt   = std::sqrt(referencePtot * referencePtot - referencePr * referencePr);

    if (referencePtot < 0.0)
        referencePt *= -1.0;

    sinRefTheta_m = std::sin(referenceTheta * Units::deg2rad);
    cosRefTheta_m = std::cos(referenceTheta * Units::deg2rad);

    double BcParameter[8] = {};
    buildupFieldList(BcParameter, ElementType::RING, opalRing_m);
}

void ParallelTracker::visitVerticalFFAMagnet(const VerticalFFAMagnet& mag) {
    *gmsg << level4 << "Adding Vertical FFA Magnet" << endl;
    if (opalRing_m != nullptr)
        opalRing_m->appendElement(mag);
    else
        throw OpalException(
            "ParallelCyclotronTracker::visitVerticalFFAMagnet",
            "Need to define a RINGDEFINITION to use VerticalFFAMagnet element");
}

void ParallelTracker::buildupFieldList(
    double BcParameter[], ElementType elementType, ElementBase* elptr) {
    beamline_list::iterator sindex;
    type_pair* localpair = new type_pair();
    localpair->first     = elementType;

    for (int i = 0; i < 8; i++)
        *(((localpair->second).first) + i) = *(BcParameter + i);

    (localpair->second).second = elptr;
    if (elementType == ElementType::RING) {
        sindex = FieldDimensions.begin();
    } else {
        sindex = FieldDimensions.end();
    }
    FieldDimensions.insert(sindex, localpair);
}

bool ParallelTracker::applyPluginElements(const double dt) {
    IpplTimings::startTimer(PluginElemTimer_m);

    bool flag = false;
    for (PluginElement* element : pluginElements_m) {
        bool tmp = element->check(itsBunch_m, turnnumber_m, itsBunch_m->getT(), dt);
        flag |= tmp;
    }

    IpplTimings::stopTimer(PluginElemTimer_m);
    return flag;
}
*/
