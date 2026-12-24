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

#include <cmath>
#include <string>
#include <vector>

#include "Structure/EMFieldDumpWriter.h"

#include "SpaceCharge/SpaceChargeSolver.h"

#include "Structure/ClosedOrbitWriter.h"
#include "Structure/DataSink.h"
#include "Utilities/Timer.h"
#include "Utilities/Util.h"

extern Inform* gmsg;

// --- Constructors ---

/**
 * @brief Construct the tracker from what buildTracking() built for one RUN.
 */
ParallelTracker::ParallelTracker(TrackingSetup setup)
    : itsBunch_m(setup.bunch),
      options_m(std::move(setup.options)),
      itsDataSink_m(setup.dataSink),
      spaceChargeSolver_m(setup.spaceChargeSolver),
      itsOpalBeamline_m(std::move(setup.beamline)),
      beamStops_m(std::move(setup.beamStops)),
      emittingSamplers_m(std::move(setup.emittingSamplers)),
      dtCurrentTrack_m(0.0),
      sStart_m(setup.sStart),
      globalPhaseShift_m(setup.globalPhaseShift),
      closedOrbit_m(setup.closedOrbit),
      matches_m(std::move(setup.matches)),
      inputBasename_m(std::move(setup.inputBasename)),
      emFieldDumps_m(std::move(setup.emFieldDumps)),
      trackStartTimer_m(IpplTimings::getTimer("Track: start")),
      stepTimeStepTimer_m(IpplTimings::getTimer("Step: time step")),
      integrator_m(makeNumericalIntegrator(
              setup.timeIntegrator,
              {*setup.bunch, itsOpalBeamline_m, *setup.spaceChargeSolver, emittingSamplers_m,
               setup.dirichletPlane, options_m.minBinEmitted, options_m.aggressiveStateSync})),
      stepProcessesTimer_m(IpplTimings::getTimer("Step: processes")),
      stepReferenceTimer_m(IpplTimings::getTimer("Step: reference")),
      stepRemoveLostTimer_m(IpplTimings::getTimer("Step: remove lost")),
      stepOutputTimer_m(IpplTimings::getTimer("Step: output")),
      stepStopRulesTimer_m(IpplTimings::getTimer("Step: stop rules")),
      trackFinishTimer_m(IpplTimings::getTimer("Track: finish")),
      references_m(
              *setup.bunch, itsOpalBeamline_m, *integrator_m, std::move(setup.beamReferenceMomenta),
              options_m.autoPhase, setup.closedLine) {
    for (unsigned int i = 0; i < setup.sStop.size(); ++i) {
        stepSizes_m.push_back(setup.dt[i], setup.sStop[i], setup.maxSteps[i]);
    }

    stepSizes_m.sortAscendingSStop();
    stepSizes_m.resetIterator();
}

// --- execute() ---

void ParallelTracker::execute() {
    IpplTimings::startTimer(trackStartTimer_m);
    startTracking();
    IpplTimings::stopTimer(trackStartTimer_m);
    trackSteps();
}

void ParallelTracker::startTracking() {
    Inform m("ParallelTracker::startTracking");
    // PartBunch::resetPcActive() ran in the constructor while containers were still empty
    // (allocate-then-destroy for capacity). Initial particles are loaded later in TrackRun
    // without refreshing these flags, so reference updates must not skip all containers.
    itsBunch_m->resetPcActive();
    emittingSamplers_m.activateEmittingContainers(*itsBunch_m, itsBunch_m->getT());

    // Ensure the time step is positive for the setup phase (buildTracking() did so as well,
    // before the elements were initialised).
    itsBunch_m->setdT(std::abs(itsBunch_m->getdT()));

    double minTimeStep = stepSizes_m.getMinTimeStep();
    m << level3 << "Selected minimum time step from configuration: " << minTimeStep << endl;

    placeReferences();

    references_m.referencePass(stepSizes_m, minTimeStep);

    // Legacy OPAL emission starts the tracker before the RF reference time for centered
    // flat-top pulses.
    const double time = itsBunch_m->getT() - globalPhaseShift_m;
    itsBunch_m->setT(time);
    m << level4 << "Reset bunch time to " << time << "." << endl;

    printTrackStart(time);

    // Handle any dump field requests
    writeEMFieldDumps(emFieldDumps_m, itsOpalBeamline_m.getElements());
}

void ParallelTracker::placeReferences() {
    // Each reference pose comes from the initial distribution of its container.
    references_m.setInitialPoses(emittingSamplers_m);

    // Integrate reference orbits forward until all container path lengths reach sStart_m.
    const auto selectTimeStep = [this](double dt) {
        dtCurrentTrack_m = dt;
        itsBunch_m->setdT(selectDT());
    };
    if (references_m.findStartPositions(sStart_m, stepSizes_m, selectTimeStep)) changeDT();
    stepSizes_m.advanceToPos(sStart_m);

    // On a RING each reference counts its turns through the plane it starts on.
    references_m.setLaunchPlanes();

    if (closedOrbit_m) {
        const auto orbits     = references_m.findClosedOrbits(stepSizes_m, matches_m);
        const size_t numBeams = orbits.size();
        for (size_t i = 0; i < numBeams; ++i) {
            if (!orbits[i]) continue;
            ClosedOrbitWriter(
                    DataSink::diagnosticStemForContainer(inputBasename_m, numBeams, i)
                    + "_closedorbit.sdds")
                    .write(*orbits[i]);
        }
    }

    // Decay daughter containers use their root's reference particle, frame and path length.
    // Copy them after the start search and the closed orbit search.
    references_m.copyFollowers();
}

void ParallelTracker::printTrackStart(double time) {
    const unsigned long long step = itsBunch_m->getGlobalTrackStep();
    OPALTimer::Timer myt1;
    *gmsg << level1 << "* Track start at: " << myt1.time() << ", t= " << Util::getTimeString(time)
          << "; "
          << "sStart at: " << Util::getLengthString(itsBunch_m->getParticleContainer(0)->get_sPos())
          << endl
          << "* Initial dt = " << Util::getTimeString(itsBunch_m->getdT()) << endl
          << "* Max integration steps = " << stepSizes_m.getMaxSteps() << ", next step = " << step
          << endl;

    beamStops_m.announce(itsBunch_m->getNumParticleContainers());

    stepSizes_m.printDirect(*gmsg);
}

void ParallelTracker::trackSteps() {
    Inform m("ParallelTracker::trackSteps");

    bool stopRun = false;
    while (!stepSizes_m.reachedEnd()) {
        IpplTimings::startTimer(stepTimeStepTimer_m);
        const unsigned long long stepsInSegment    = stepSizes_m.getNumSteps();
        unsigned long long stepsCompletedInSegment = 0;
        startSegment();

        while (stepsCompletedInSegment < stepsInSegment) {
            // In the first pass the timer still runs from startSegment(); starting a running
            // timer does nothing.
            IpplTimings::startTimer(stepTimeStepTimer_m);
            // Resolve emission-dependent dt before the step so the reference, particle
            // transport and self-field evaluation share the same duration.
            changeDT();
            if (!itsBunch_m->anyPcActive()) {
                m << level4 << "No active particle containers; ending inner track segment." << endl;
                IpplTimings::stopTimer(stepTimeStepTimer_m);
                break;
            }
            IpplTimings::stopTimer(stepTimeStepTimer_m);

            advanceParticles();

            IpplTimings::startTimer(stepReferenceTimer_m);
            advanceReference();
            IpplTimings::stopTimer(stepReferenceTimer_m);

            IpplTimings::startTimer(stepRemoveLostTimer_m);
            const auto due         = itsDataSink_m->outputsDue(itsBunch_m->getGlobalTrackStep());
            const auto stepMoments = removeLostParticles(due);
            IpplTimings::stopTimer(stepRemoveLostTimer_m);

            IpplTimings::startTimer(stepOutputTimer_m);
            itsDataSink_m->writeStep(
                    *itsBunch_m, due, stepMoments, referenceFields(),
                    spaceChargeSolver_m->reportedBinCount());
            IpplTimings::stopTimer(stepOutputTimer_m);

            IpplTimings::startTimer(stepStopRulesTimer_m);
            itsBunch_m->incTrackSteps();
            ++stepsCompletedInSegment;

            const auto stop =
                    beamStops_m.applyStopRules(*itsBunch_m, stepSizes_m, references_m.hitElement());
            IpplTimings::stopTimer(stepStopRulesTimer_m);

            if (stop.runFinished) {
                stopRun = true;
                break;
            }
            if (stop.switchSegment) break;
            if (!itsBunch_m->anyPcActive()) {
                m << level2
                  << "All active containers reached current sStop. Preparing to switch to "
                  << "next configuration." << endl;
                break;
            }
        }
        // Still running if the inner loop body never ran.
        IpplTimings::stopTimer(stepTimeStepTimer_m);

        if (stopRun) break;
        ++stepSizes_m;
    }
    IpplTimings::startTimer(trackFinishTimer_m);
    finishTracking();
    IpplTimings::stopTimer(trackFinishTimer_m);
}

void ParallelTracker::startSegment() {
    Inform m("ParallelTracker::startSegment");
    const unsigned long long step       = itsBunch_m->getGlobalTrackStep();
    const unsigned long long trackSteps = step + stepSizes_m.getNumSteps();
    dtCurrentTrack_m                    = stepSizes_m.getdT();

    // Select global dt from dtCurrentTrack_m and copy to all container dt views.
    changeDT();
    itsBunch_m->resetPcActive();
    emittingSamplers_m.activateEmittingContainers(*itsBunch_m, itsBunch_m->getT());

    m << level2 << "Starting track with dt = " << Util::getTimeString(dtCurrentTrack_m)
      << ", track steps = " << step << " to " << trackSteps << "." << endl;
}

void ParallelTracker::advanceParticles() {
    Inform m("ParallelTracker::advanceParticles");
    const long long step = itsBunch_m->getGlobalTrackStep();

    integrator_m->advance();

    // Emitted particles used a fraction of the step as their dt in their creation step; from here
    // on they use the bunch dt. Decay copies dt to the daughters.
    IpplTimings::startTimer(stepTimeStepTimer_m);
    itsBunch_m->setTimeStep(itsBunch_m->getdT());
    IpplTimings::stopTimer(stepTimeStepTimer_m);

    // Apply global processes (e.g. decay) and mark affected particles for deletion
    IpplTimings::startTimer(stepProcessesTimer_m);
    const size_t nProcessMarked = itsBunch_m->applyGlobalProcesses();
    if (nProcessMarked > 0) {
        // Decay-like global processes may have created daughters and marked parents
        // invalid. Delete the parents before time/reference updates so they do not
        // contribute to post-step moments.
        itsBunch_m->deleteInvalidParticles(false, m, "global processes");
    }

    // Small sanity check
    if (itsBunch_m->getTotalNumAllContainers() == 0) {
        m << level5 << "WARNING: No particles in the bunch at step " << step << " on rank "
          << ippl::Comm->rank() << ". This has no effect on the simulation." << endl;
    }
    IpplTimings::stopTimer(stepProcessesTimer_m);
}

void ParallelTracker::advanceReference() {
    Inform m("ParallelTracker::advanceReference");
    itsBunch_m->incrementT();
    m << level5 << "Incremented bunch time to " << Util::getTimeString(itsBunch_m->getT()) << "."
      << endl;

    references_m.advance();
}

std::vector<opalx::moments::BeamMoments> ParallelTracker::removeLostParticles(
        const DataSink::StepOutputs& due) {
    Inform m("ParallelTracker::removeLostParticles");

    // Every frame change of this step is closed: moments, output and the next step read
    // reference-frame data.
    itsBunch_m->requireReferenceFrame("ParallelTracker::removeLostParticles");

    // Enforce the transverse aperture of every nearby element (collective call).
    size_t nStepMarked = itsOpalBeamline_m.applyElementApertures(*itsBunch_m);
    if (nStepMarked > 0) {
        m << level2 << "Marked " << nStepMarked
          << " particles outside a transverse aperture for deletion." << endl;
    }

    // The outlier box and the outputs of this step read one computation per container,
    // unless particles are deleted in between.
    const double sigmas = options_m.boundpDestroy;
    const auto outputs  = [&](const ParticleContainer_t& pc) {
        return itsDataSink_m->requiredMoments(due, pc.hasSpin());
    };
    auto stepMoments = itsBunch_m->markOutliers(sigmas, outputs, nStepMarked);

    // Single flush of all marks accumulated this step.
    if (nStepMarked > 0) {
        itsBunch_m->deleteInvalidParticles(
                true, m, "transverse aperture / " + std::to_string(sigmas) + "-sigma boundary");
        stepMoments.assign(stepMoments.size(), {});
    }
    return stepMoments;
}

void ParallelTracker::finishTracking() {
    Inform m("ParallelTracker::finishTracking");
    beamStops_m.reportUnfinishedStops(*itsBunch_m);
    itsDataSink_m->writeLastStep(
            *itsBunch_m, referenceFields(), spaceChargeSolver_m->reportedBinCount());

    itsOpalBeamline_m.switchElementsOff();

    // Ensure all Kokkos operations are complete
    Kokkos::fence();

    m << level2 << "Total FieldSolver calls: " << spaceChargeSolver_m->backendSolveCount() << endl;
    if (ippl::Comm->size() > 1) {
        m << level2 << "Total binary repartitions: " << spaceChargeSolver_m->redistributionCount()
          << endl;
    }

    OPALTimer::Timer myt3;
    *gmsg << level1 << endl
          << "* Done executing ParallelTracker at " << myt3.time() << endl
          << endl;
}

// --- Time step ---

double ParallelTracker::selectDT() const {
    return emittingSamplers_m.emissionTimeStep(itsBunch_m->getT()).value_or(dtCurrentTrack_m);
}

void ParallelTracker::changeDT() {
    Inform m("ParallelTracker::changeDT");
    const std::vector<BeamStop>& stops = beamStops_m.stops();
    const double dt                    = references_m.stepToLaunchPlane(
            selectDT(), stops.empty() ? std::nullopt : stops[0].turns);
    itsBunch_m->setTimeStep(references_m.stepToKineticEnergy(
            dt, stops.empty() || stops[0].done ? std::nullopt : stops[0].ekinStop));
    m << level5 << "Changed particle container time step to " << itsBunch_m->getdT() << "." << endl;
}

std::function<DataSink::ReferenceFields()> ParallelTracker::referenceFields() {
    return [this] {
        return itsOpalBeamline_m.getReferenceFields(*itsBunch_m);
    };
}
