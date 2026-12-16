//
// Class TrackCmd
//   The class for the OPAL TRACK command.
//
// Copyright (c) 200x - 2022, Paul Scherrer Institut, Villigen PSI, Switzerland
// All rights reserved
//
// This file is part of OPAL.
//
// OPAL is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// You should have received a copy of the GNU General Public License
// along with OPAL. If not, see <https://www.gnu.org/licenses/>.
//
#include "Track/TrackCmd.h"
#include <cmath>
#include "Track/CofCmd.h"

#include "AbstractObjects/BeamSequence.h"
#include "AbstractObjects/OpalData.h"
#include "Attributes/Attributes.h"
#include "Beamlines/Beamline.h"
#include "Distribution/Distribution.h"
#include "Lines/EmissionSourceList.h"
#include "Structure/Beam.h"
#include "Track/MatchedSource.h"
#include "Track/Track.h"
#include "Track/TrackParser.h"
#include "Utilities/OpalException.h"
#include "Utilities/Options.h"

namespace {
    // The attributes of class TrackCmd
    enum {
        LINE,      // The name of lattice to be tracked.
        SOURCES,   // The name of the emission sources list (EMISSIONSOURCELIST).
        BEAM,      // The name of beam to be used.
        BEAMS,     // The names of beams to be used (replaces BEAM for input).
        DT,        // The integration timestep in second.
                   // In case of the adaptive integrator, time step guideline for
                   // external field integration.
        DTSCINIT,  // Only for adaptive integrator: Initial time step for space charge integration.
        DTAU,      // Only for adaptive integrator: Alternative way to set accuracy of space
                   // charge integration. Has no direct interpretation like DTSCINIT, but lower
                   // means smaller steps and more accurate. If given, DTSCINIT is not used. Useful
                   // for continuing with same step size in follow-up tracks.
        T0,        // The elapsed time (sec) of the bunch
        MAXSTEPS,  // The maximum timesteps we integrate
        ZSTART,    // Defines a z-location [m] where the reference particle starts
        ZSTOP,     // Defines a z-location [m], after which the simulation stops when the last
                   // particles passes
        STEPSPERTURN,    // Return the timsteps per revolution period. ONLY available for OPAL-cycl.
        TIMEINTEGRATOR,  // the name of time integrator
        EKINSTOP,        // Optional SINGLEGAP reference kinetic-energy target [GeV].
        INITIALORBIT,
        SIZE
    };
}  // namespace

const std::map<std::string, Steppers::TimeIntegrator> TrackCmd::stringTimeIntegrator_s = {
        {"RK-4", Steppers::TimeIntegrator::RK4},
        {"RK4", Steppers::TimeIntegrator::RK4},
        {"LF-2", Steppers::TimeIntegrator::LF2},
        {"LF2", Steppers::TimeIntegrator::LF2},
        {"MTS", Steppers::TimeIntegrator::MTS}};

TrackCmd::TrackCmd() : Action(SIZE, "TRACK", "The \"TRACK\" command initiates tracking.") {
    itsAttr[INITIALORBIT] = Attributes::makeString(
            "INITIALORBIT", "Named COF launch for orbit-local generated distributions.");
    itsAttr[LINE] = Attributes::makeString("LINE", "Name of lattice to be tracked.");

    itsAttr[SOURCES] = Attributes::makeString(
            "SOURCES", "Name of the emission sources list (EMISSIONSOURCELIST).");

    itsAttr[BEAM] = Attributes::makeString("BEAM", "Name of beam to be used.", "UNNAMED_BEAM");

    itsAttr[BEAMS] =
            Attributes::makeStringArray("BEAMS", "Names of beams to be used (replaces BEAM).");

    itsAttr[DT] = Attributes::makeRealArray("DT", "The integration timestep in [s].");

    itsAttr[DTSCINIT] = Attributes::makeReal(
            "DTSCINIT",
            "Only for adaptive integrator: Initial time step for space charge integration.", 1e-12);

    itsAttr[DTAU] = Attributes::makeReal(
            "DTAU",
            "Only for adaptive integrator: Alternative way to set accuracy of space integration.",
            -1.0);

    itsAttr[T0] = Attributes::makeReal("T0", "The elapsed time of the bunch in seconds", 0.0);

    itsAttr[MAXSTEPS] = Attributes::makeRealArray(
            "MAXSTEPS",
            "The maximum number of integration steps dt, should be larger ZSTOP/(beta*c average).");

    itsAttr[ZSTART] = Attributes::makeReal(
            "ZSTART", "Defines a z-location [m] where the reference particle starts.", 0.0);

    itsAttr[ZSTOP] = Attributes::makeRealArray(
            "ZSTOP",
            "Defines a z-location [m], after which the simulation stops when the last particles "
            "passes.");

    itsAttr[STEPSPERTURN] = Attributes::makeReal(
            "STEPSPERTURN", "The time steps per revolution period, only for opal-cycl.", 720);
    itsAttr[EKINSTOP] = Attributes::makeReal(
            "EKINSTOP", "Stop after the first complete RF kick reaching this kinetic energy [GeV].",
            0.0);

    itsAttr[TIMEINTEGRATOR] = Attributes::makePredefinedString(
            "TIMEINTEGRATOR",
            "Bunch integrator. LF2 uses Boris; RK4 holds one self-field per step.",
            {"RK-4", "RK4", "LF-2", "LF2", "MTS"}, "LF2");

    registerOwnership(AttributeHandler::COMMAND);
    AttributeHandler::addAttributeOwner("TRACK", AttributeHandler::COMMAND, "RUN");
    AttributeHandler::addAttributeOwner("TRACK", AttributeHandler::COMMAND, "ENDTRACK");
}

TrackCmd::TrackCmd(const std::string& name, TrackCmd* parent) : Action(name, parent) {}

TrackCmd::~TrackCmd() {}

TrackCmd* TrackCmd::clone(const std::string& name) { return new TrackCmd(name, this); }

std::vector<double> TrackCmd::getDT() const {
    std::vector<double> dTs = Attributes::getRealArray(itsAttr[DT]);
    if (dTs.size() == 0) {
        dTs.push_back(1e-12);
    }
    for (double dt : dTs) {
        if (dt < 0.0) {
            throw OpalException(
                    "TrackCmd::getDT", "The time steps provided with DT have to be positive");
        }
    }
    return dTs;
}

double TrackCmd::getDTSCINIT() const { return Attributes::getReal(itsAttr[DTSCINIT]); }

double TrackCmd::getDTAU() const { return Attributes::getReal(itsAttr[DTAU]); }

double TrackCmd::getT0() const { return Attributes::getReal(itsAttr[T0]); }

double TrackCmd::getZStart() const { return Attributes::getReal(itsAttr[ZSTART]); }

std::vector<double> TrackCmd::getZStop() const {
    std::vector<double> zstop = Attributes::getRealArray(itsAttr[ZSTOP]);
    if (zstop.size() == 0) {
        zstop.push_back(1000000.0);
    }
    return zstop;
}

std::vector<unsigned long long> TrackCmd::getMaxSteps() const {
    std::vector<double> maxsteps_d = Attributes::getRealArray(itsAttr[MAXSTEPS]);
    std::vector<unsigned long long> maxsteps_i;
    if (maxsteps_d.size() == 0) {
        maxsteps_i.push_back(10ul);
    }
    for (double numSteps : maxsteps_d) {
        if (numSteps < 0) {
            throw OpalException(
                    "TrackCmd::getMAXSTEPS",
                    "The number of steps provided with MAXSTEPS has to be positive");
        } else {
            unsigned long long value = numSteps;
            maxsteps_i.push_back(value);
        }
    }

    return maxsteps_i;
}

int TrackCmd::getStepsPerTurn() const { return (int)Attributes::getReal(itsAttr[STEPSPERTURN]); }

Steppers::TimeIntegrator TrackCmd::getTimeIntegrator() {
    std::string name = Attributes::getString(itsAttr[TIMEINTEGRATOR]);
    return stringTimeIntegrator_s.at(name);
}

void TrackCmd::execute() {
    if (Options::parseOnly) {
        TrackParser parser;
        parser.runParseOnly();
        return;
    }

    // Find BeamSequence
    BeamSequence* theLineToTrack = BeamSequence::find(Attributes::getString(itsAttr[LINE]));

    // TRACK,SOURCES is optional (and ignored); emission sources come from the selected BEAM.
    EmissionSourceList* emissionSourcesList = nullptr;

    // Resolve beams (BEAMS has precedence over BEAM).
    std::vector<std::string> beamNames = Attributes::getStringArray(itsAttr[BEAMS]);
    if (beamNames.empty()) {
        beamNames.push_back(Attributes::getString(itsAttr[BEAM]));
    }
    if (beamNames.empty()) {
        throw OpalException("TrackCmd::execute", "Neither \"BEAMS\" nor \"BEAM\" was specified.");
    }

    std::vector<Beam*> beams;
    beams.reserve(beamNames.size());
    for (const auto& name : beamNames) {
        if (name.empty()) {
            throw OpalException("TrackCmd::execute", "Empty beam name in \"BEAMS\".");
        }
        beams.push_back(Beam::find(name));  // fail fast
    }

    // Resolve MOMENTS for the actual source, not while a reusable Distribution is
    // defined. Keep a value snapshot; a later MATCH rerun must not alter this TRACK.
    std::optional<MatchCmd::Result> matchedMoments;
    std::string matchedMomentsName;
    for (auto* selectedBeam : beams) {
        if (!selectedBeam->hasEmissionSources()) continue;
        auto* list = dynamic_cast<EmissionSourceList*>(
                OpalData::getInstance()->find(selectedBeam->getEmissionSourceListName()));
        if (!list) continue;  // Ordinary source lookup keeps its existing RUN validation.
        const auto& sources = list->fetchSources();
        for (auto* source : sources) {
            auto* distribution = dynamic_cast<Distribution*>(
                    OpalData::getInstance()->find(source->getDistributionName()));
            if (!distribution || distribution->getMomentsName().empty()) continue;
            if (beams.size() != 1 || sources.size() != 1 || matchedMoments.has_value()
                || OpalData::getInstance()->inRestartRun()
                || OpalData::getInstance()->hasBunchAllocated()
                || theLineToTrack->fetchLine()->getBeamlineTopology() != BeamlineTopology::RING)
                throw OpalException(
                        "MOMENTS",
                        "Requires exactly one fresh beam and source in a RING; no restart or "
                        "populated bunch.");
            if (!selectedBeam->getGlobalProcessNames().empty()
                || !selectedBeam->getDaughterBeamName().empty())
                throw OpalException(
                        "MOMENTS", "Global processes and decay chains are unsupported.");
            distribution->execute();
            validateMatchedSource(*source);
            matchedMomentsName = distribution->getMomentsName();
            matchedMoments     = MatchCmd::findResult(matchedMomentsName);
            if (!selectedBeam->hasExplicitEnergy())
                throw OpalException("MOMENTS", "BEAM requires explicit energy.");
            matchedMoments->source.launch.validateLattice(*theLineToTrack->fetchLine());
            matchedMoments->source.launch.validate(
                    theLineToTrack->getOpalName(), selectedBeam->getParticleName(),
                    selectedBeam->getReference());
        }
    }

    // Current tracker supports only a single beam; use the first one for now.
    Beam* beam = beams.front();

    // std::cout << "TrackCmd::execute" << std::endl;
    // std::cout << *theLineToTrack << std::endl;

    std::vector<double> dt                   = getDT();
    double t0                                = getT0();
    double dtScInit                          = getDTSCINIT();
    double deltaTau                          = getDTAU();
    std::vector<unsigned long long> maxsteps = getMaxSteps();
    int stepsperturn                         = getStepsPerTurn();
    double zstart                            = getZStart();
    std::vector<double> zstop                = getZStop();

    Steppers::TimeIntegrator timeintegrator = getTimeIntegrator();

    size_t numTracks = dt.size();
    numTracks        = std::max(numTracks, maxsteps.size());
    numTracks        = std::max(numTracks, zstop.size());
    for (size_t i = dt.size(); i < numTracks; ++i) {
        dt.push_back(dt.back());
    }
    for (size_t i = maxsteps.size(); i < numTracks; ++i) {
        maxsteps.push_back(maxsteps.back());
    }
    for (size_t i = zstop.size(); i < numTracks; ++i) {
        zstop.push_back(zstop.back());
    }

    /// \todo track block needs to be removed
    /// \todo here the tracker is constructed

    const double kineticStop = Attributes::getReal(itsAttr[EKINSTOP]);
    if (!itsAttr[EKINSTOP].defaultUsed() && (!std::isfinite(kineticStop) || kineticStop <= 0))
        throw OpalException("TrackCmd::execute", "EKINSTOP must be finite and positive [GeV].");
    std::optional<ClosedOrbitInitialState> initialOrbit;
    if (matchedMoments) {
        const auto& launch = matchedMoments->source.launch;
        if (zstart != 0 || (!itsAttr[T0].defaultUsed() && t0 != launch.time))
            throw OpalException(
                    "MOMENTS", "ZSTART must be zero and TRACK T0 must agree with MATCH.");
        initialOrbit = launch;
        t0           = launch.time;
    }
    if (!itsAttr[INITIALORBIT].defaultUsed()) {
        if (beams.size() != 1 || OpalData::getInstance()->inRestartRun() || zstart != 0)
            throw OpalException("INITIALORBIT", "Requires one beam, a fresh run and ZSTART=0.");
        const std::string initialOrbitName = Attributes::getString(itsAttr[INITIALORBIT]);
        const auto& initial                = CofCmd::findResult(initialOrbitName);
        if (matchedMoments) {
            const auto& explicitOrbit = CofCmd::findOptics(initialOrbitName);
            const auto& selected      = matchedMoments->source;
            if (explicitOrbit.command != selected.command
                || explicitOrbit.generation != selected.generation)
                throw OpalException(
                        "MOMENTS", "INITIALORBIT must reference the COF execution used by MATCH.");
        }
        if (!beam->hasExplicitEnergy())
            throw OpalException("INITIALORBIT", "BEAM must specify the same energy as COF.");
        initial.validateLattice(*theLineToTrack->fetchLine());
        initial.validate(
                theLineToTrack->getOpalName(), beam->getParticleName(), beam->getReference());
        if (!itsAttr[T0].defaultUsed() && t0 != initial.time)
            throw OpalException("INITIALORBIT", "TRACK T0 conflicts with the COF launch time.");
        t0           = initial.time;
        initialOrbit = initial;
    }
    Track::block = new Track(
            theLineToTrack, beam->getReference(), dt, maxsteps, stepsperturn, zstart, zstop,
            timeintegrator, t0, dtScInit, deltaTau, emissionSourcesList, beamNames);
    Track::block->kineticEnergyStopGeV = kineticStop;
    Track::block->initialOrbit         = std::move(initialOrbit);
    Track::block->matchedMoments       = std::move(matchedMoments);
    Track::block->matchedMomentsName   = std::move(matchedMomentsName);

    Track::block->parser.run();

    // Clean up.
    delete Track::block;
    Track::block = nullptr;
}
