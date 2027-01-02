// Class TrackRun
//   The RUN command.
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
#include "Track/TrackRun.h"
#include "Track/MatchedSource.h"

#include "AbsBeamline/RFCavity.h"
#include "Algorithms/DefaultVisitor.h"
#include "Algorithms/ParallelTracker.h"

#include "AbstractObjects/BeamSequence.h"

#include "AbstractObjects/OpalData.h"

#include "Attributes/Attributes.h"

#include "Beamlines/TBeamline.h"

#include "BasicActions/Option.h"

#include "Distribution/Distribution.h"

#include "Distribution/EmittedFromFile.h"

#include "Distribution/Gaussian.h"

#include "Distribution/MultiVariateGaussian.h"

#include "Distribution/FlatTop.h"

#include "Distribution/FromFile.h"

#include "Distribution/OpalFlatTop.h"

#include "Distribution/Kv.h"
#include "Distribution/Uniform.h"

#include "Physics/Physics.h"
#include "Physics/Units.h"

#include "Physics/ParticleProperties.h"
#include "Processes/GlobalProcesses/GlobalProcess.h"
#include "Processes/GlobalProcesses/MuonDecay.h"
#include "Processes/GlobalProcesses/PionDecay.h"

#include "Track/DecayChain.h"
#include "Track/Track.h"

#include "Utilities/OpalException.h"

#include "Lines/EmissionSourceList.h"
#include "Structure/Beam.h"
#include "Structure/BoundaryGeometry.h"
#include "Structure/CheckpointFile.h"
#include "Structure/DataSink.h"
#include "Structure/EmissionSource.h"
#include "Structure/H5PartWrapper.h"
#include "Structure/H5PartWrapperForPT.h"

#include "SpaceCharge/SpaceChargeConfig.h"
#include "SpaceCharge/SpaceChargeConfigBuilder.h"
#include "SpaceCharge/SpaceChargeFactory.h"
#include "SpaceCharge/SpaceChargeSolver.h"

#include "BuildInfo.h"
#include "Utility/Inform.h"
#include "changes.h"

#include "Utilities/BiMap.h"
#include "Utilities/Util.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <vector>

#include <unistd.h>

extern Inform* gmsg;

namespace {
    /**
     * @brief Enforces unit macro weight
     * @note For now, for the moment calculation to give unbiased estimators of the
     * true moments, the macro weight needs to be 1.
     */
    void requireUnitMacroWeight(const Beam& beam, const std::string& role) {
        const double partsPerMacro =
                beam.getChargePerParticle() / (beam.getCharge() * Physics::q_e);
        if (std::abs(partsPerMacro - 1.0) > 1e-2) {
            throw OpalException(
                    "TrackRun::execute",
                    "DECAY requires one physical particle per macroparticle, but " + role
                            + " beam \"" + beam.getOpalName()
                            + "\" has particles-per-macro = " + std::to_string(partsPerMacro)
                            + ". Set BCHARGE = NALLOC * |CHARGE| * q_e.");
        }
    }

    /**
     * @brief Builds a vector of processes for the given beam object
     */
    std::vector<std::unique_ptr<GlobalProcess>> makeGlobalProcessesForBeam(
            const Beam& beam, std::size_t containerIndex) {
        std::vector<std::unique_ptr<GlobalProcess>> processes;
        const std::vector<std::string> processNames = beam.getGlobalProcessNames();
        processes.reserve(processNames.size());

        for (const std::string& processName : processNames) {
            if (processName == "DECAY") {
                const std::string particleName = beam.getParticleName();
                const ParticleType pType       = ParticleProperties::getParticleType(particleName);
                const double tau               = ParticleProperties::getParticleLifetime(pType);
                const double mass              = ParticleProperties::getParticleMass(pType);
                const double parentQ           = beam.getCharge();
                const int parentSign           = (parentQ > 0.0) - (parentQ < 0.0);

                requireUnitMacroWeight(beam, "parent");

                switch (pType) {
                    case ParticleType::MUON:
                        if (!beam.hasPolarization()) {
                            throw OpalException(
                                    "TrackRun::execute",
                                    "Muon decay requires spin tracking: the differential decay "
                                    "rate is polarization-dependent. Set POLARIZATION = "
                                    "{Px, Py, Pz} on the muon BEAM (this enables spin tracking).");
                        }
                        processes.push_back(
                                std::make_unique<MuonDecay>(tau, containerIndex, mass, parentSign));
                        break;
                    case ParticleType::PION:
                        processes.push_back(
                                std::make_unique<PionDecay>(tau, containerIndex, mass, parentSign));
                        break;
                    default:
                        throw OpalException(
                                "TrackRun::execute",
                                "No decay implementation for PARTICLE=" + particleName
                                        + ". Supported: MUON, PION.");
                }
                continue;
            }

            throw OpalException(
                    "TrackRun::execute",
                    "Unknown global process \"" + processName + "\". Supported values: DECAY.");
        }

        return processes;
    }

}  // namespace

namespace TRACKRUN {
    // The attributes of class TrackRun.
    enum {
        METHOD,            // Tracking method to use.
        TURNS,             // The number of turns to be tracked, we keep that for the moment
        FIELDSOLVER,       // The field solver attached
        BOUNDARYGEOMETRY,  // The boundary geometry
        TRACKBACK,         // In case we run the beam backwards
        SPECTRALTUNES,     // Independent serial two-ray diagnostic.
        TUNESAMPLE,        // Fixed sampling stride.
        TUNEINTEGRATOR,    // Integrator shared with map rays, without map building.
        TUNESECTOR,        // Launch chart (centre and radial entrance plane).
        SCFIELDUPDATE,     // Time within a drift-kick-drift step at which self-fields are solved.
        SIZE
    };
}  // namespace TRACKRUN

const BiMap<TrackRun::RunMethod, std::string> TrackRun::stringMethod_s = []() {
    BiMap<TrackRun::RunMethod, std::string> bimap;
    bimap.insert(TrackRun::RunMethod::PARALLEL, "PARALLEL");
    return bimap;
}();

TrackRun::TrackRun()
    : Action(TRACKRUN::SIZE, "RUN",
             "The \"RUN\" sub-command tracks the defined particles through "
             "the given lattice."),
      bunch_m(nullptr),
      spaceChargeSolver_m(nullptr),
      itsTracker_m(nullptr),
      fs_m(nullptr),
      ds_m(nullptr),
      phaseSpaceSinks_m(),
      isFollowupTrack_m(false),
      method_m(RunMethod::NONE) {
    itsAttr[TRACKRUN::METHOD] = Attributes::makePredefinedString(
            "METHOD", "Name of tracking algorithm to use.", {"PARALLEL"});

    itsAttr[TRACKRUN::TURNS] = Attributes::makeReal(
            "TURNS",
            "Optional directed-return limit for RING tracking. When omitted, TRACK uses its "
            "ZSTOP/MAXSTEPS schedule. Explicit values must be positive integers and use "
            "ordinary device Boris/PIC transport; supported bare analytic rings use synchronized "
            "boundary steps. In "
            "SPECTRALTUNES mode, TURNS is the nominal analysis interval and defaults to 1.",
            1.0);
    itsAttr[TRACKRUN::SPECTRALTUNES] = Attributes::makeBool(
            "SPECTRALTUNES",
            "Run serial two-ray coasting Lomb tune analysis instead of bunch tracking.", false);
    itsAttr[TRACKRUN::TUNESAMPLE] =
            Attributes::makeReal("TUNESAMPLE", "Sample every N tune steps.", 50);
    itsAttr[TRACKRUN::TUNEINTEGRATOR] = Attributes::makePredefinedString(
            "TUNEINTEGRATOR", "External-field integrator for spectral rays only.",
            {"BORIS", "LF2", "RK4", "DOP853"}, "RK4");
    itsAttr[TRACKRUN::TUNESECTOR] = Attributes::makeString(
            "TUNESECTOR", "Sector defining tune launch plane and centre.", "SM0");
    itsAttr[TRACKRUN::SCFIELDUPDATE] = Attributes::makePredefinedString(
            "SCFIELDUPDATE",
            "Space-charge field evaluation point: MIDPOINT uses positions after the first half "
            "drift; PRESTEP reproduces historical OPAL by solving before that drift.",
            {"MIDPOINT", "PRESTEP"}, "MIDPOINT");

    itsAttr[TRACKRUN::FIELDSOLVER] =
            Attributes::makeString("FIELDSOLVER", "Field solver to be used.");

    itsAttr[TRACKRUN::BOUNDARYGEOMETRY] = Attributes::makeString(
            "BOUNDARYGEOMETRY", "Boundary geometry to be used NONE (default).", "NONE");

    itsAttr[TRACKRUN::TRACKBACK] =
            Attributes::makeBool("TRACKBACK", "Track in reverse direction, default: false.", false);

    registerOwnership(AttributeHandler::SUB_COMMAND);
    opal_m = OpalData::getInstance();
}

TrackRun::TrackRun(const std::string& name, TrackRun* parent)
    : Action(name, parent),
      bunch_m(nullptr),
      spaceChargeSolver_m(nullptr),
      itsTracker_m(nullptr),
      fs_m(nullptr),
      ds_m(nullptr),
      phaseSpaceSinks_m(),
      isFollowupTrack_m(false),
      method_m(RunMethod::NONE) {
    /*
      the opal dictionary
    */

    opal_m = OpalData::getInstance();

    const Vector_t<int, 3> nr(8);

    ippl::NDIndex<3> domain;
    for (unsigned i = 0; i < 3; i++) {
        domain[i] = ippl::Index(nr[i]);
    }

    std::array<bool, 3> isParallel;

    for (unsigned d = 0; d < 3; ++d) {
        isParallel[d] = true;
    }
}

TrackRun::~TrackRun() {
    // Solvers borrow particle containers and must be destroyed before their owner.
    itsTracker_m.reset();
    spaceChargeSolver_m.reset();
    bunch_m.reset();
}

TrackRun* TrackRun::clone(const std::string& name) { return new TrackRun(name, this); }

void TrackRun::execute() {
    OpalData::getInstance()->hasTrackingRun = true;
    const int currentVersion = ((buildinfo::version_major * 100) + buildinfo::version_minor) * 100;

    if (Options::version < currentVersion) {
        unsigned int fileVersion = Options::version / 100;
        bool newerChanges        = false;
        for (auto it = Versions::changes.begin(); it != Versions::changes.end(); ++it) {
            if (it->first > fileVersion) {
                newerChanges = true;
                break;
            }
        }
        if (newerChanges) {
            Inform errorMsg("Error");
            errorMsg << "\n******************** V E R S I O N   M I S M A T C H "
                        "***********************\n"
                     << endl;
            for (auto it = Versions::changes.begin(); it != Versions::changes.end(); ++it) {
                if (it->first > fileVersion) {
                    errorMsg << it->second << endl;
                }
            }
            errorMsg << "\n"
                     << "* Make sure you do understand these changes and adjust your input file \n"
                     << "* accordingly. Then add\n"
                     << "* OPTION, VERSION = " << currentVersion << ";\n"
                     << "* to your input file. " << endl;
            errorMsg << "\n************************************************************************"
                        "****\n"
                     << endl;
            throw OpalException("TrackRun::execute", "Version mismatch");
        }
    }

    // Follow-up behavior is still based on whether a bunch was allocated already.
    // Emission sources are resolved from the selected BEAM later.
    isFollowupTrack_m = opal_m->hasBunchAllocated();
    if (!itsAttr[TRACKRUN::FIELDSOLVER]) {
        throw OpalException("TrackRun::execute", "\"FIELDSOLVER\" must be set in \"RUN\" command.");
    }

    // Field solver commands are registry-owned by OpalData; TrackRun only borrows it.
    fs_m = FieldSolverCmd::find(Attributes::getString(itsAttr[TRACKRUN::FIELDSOLVER]));
    *gmsg << level1 << *fs_m << endl;
    if (fs_m->hasBinningCmd()) {
        *gmsg << level1 << *fs_m->getBinningCmd() << endl;
    }

    // Process BEAM object names
    std::vector<std::string> beamNames = Track::block->beamNames_m;
    if (beamNames.empty()) {
        throw OpalException(
                "TrackRun::execute", "No beam specified: set TRACK::BEAM or TRACK::BEAMS.");
    }

    // Create vector of BEAMs
    std::vector<Beam*> beams;
    beams.reserve(beamNames.size());
    for (const auto& name : beamNames) {
        if (name.empty()) {
            throw OpalException("TrackRun::execute", "Empty beam name in resolved beam list.");
        }
        beams.push_back(Beam::find(name));  // fail fast
    }
    for (const auto* b : beams) {
        if (b->isPhoton()) {
            throw OpalException(
                    "TrackRun::execute",
                    "TRACK does not support BEAM, PARTICLE=PHOTON yet. "
                    "Photon beams may be defined for future OPALX features, but they are currently "
                    "rejected during tracking.");
        }
    }
    // Decay chains: a beam named as another beam's DAUGHTERBEAM uses the reference particle of
    // the first beam of its chain. It has no momentum and no emission sources of its own.
    {
        std::vector<std::string> daughterNames;
        std::vector<bool> hasDecay;
        for (const auto* b : beams) {
            daughterNames.push_back(b->getDaughterBeamName());
            const std::vector<std::string> processes = b->getGlobalProcessNames();
            hasDecay.push_back(
                    std::find(processes.begin(), processes.end(), "DECAY") != processes.end());
        }
        decayRoots_m = resolveDecayRoots(beamNames, daughterNames, hasDecay);
    }
    // The tracker uses the first beam to find the start position, for autophasing, monitors
    // and the space-charge frame.
    if (decayRoots_m[0] != 0) {
        throw OpalException(
                "TrackRun::execute",
                "The first beam in BEAMS (\"" + beamNames[0]
                        + "\") receives decay daughters (DAUGHTERBEAM of another beam). List beam "
                          "\""
                        + beamNames[decayRoots_m[0]] + "\" first.");
    }
    for (size_t i = 0; i < beams.size(); ++i) {
        if (decayRoots_m[i] == i) {
            continue;
        }
        if (beams[i]->hasExplicitEnergy()) {
            throw OpalException(
                    "TrackRun::execute",
                    "\"GAMMA\", \"ENERGY\" and \"PC\" are not allowed on beam \"" + beamNames[i]
                            + "\": it receives decay daughters (DAUGHTERBEAM of another beam) and "
                              "uses the reference particle of beam \""
                            + beamNames[decayRoots_m[i]] + "\".");
        }
        if (beams[i]->hasEmissionSources()) {
            throw OpalException(
                    "TrackRun::execute",
                    "\"SOURCES\" is not allowed on beam \"" + beamNames[i]
                            + "\": it receives particles only from decays (DAUGHTERBEAM of "
                              "another beam).");
        }
    }

    *gmsg << level1 << "* RUN resolved beams: ";
    for (size_t i = 0; i < beamNames.size(); ++i) {
        *gmsg << beamNames[i] << (i + 1 < beamNames.size() ? ", " : "");
    }
    *gmsg << endl;
    // Print the BEAM banner for each resolved beam.
    for (Beam* b : beams) {
        *gmsg << level1 << *b << endl;
    }

    // Vectors for each species
    std::vector<double> macrocharges;
    std::vector<double> macromasses;
    std::vector<std::vector<EmissionSource*>> emissionSourcesLists;
    std::vector<std::vector<std::unique_ptr<GlobalProcess>>> globalProcessesLists;
    macrocharges.reserve(beams.size());
    macromasses.reserve(beams.size());
    emissionSourcesLists.reserve(beams.size());
    globalProcessesLists.resize(beams.size());

    // Fill macro quantities and emissionSourceList per container (beam)
    for (size_t i = 0; i < beams.size(); ++i) {
        Beam* b = beams[i];

        const double macrocharge = b->getChargePerParticle();
        const double macromass   = b->getMassPerParticle();
        macrocharges.push_back(macrocharge);
        macromasses.push_back(macromass);

        const double part_per_macro_ratio = macrocharge / (b->getCharge() * Physics::q_e);
        *gmsg << level2 << "* Beam[" << i << "] " << beamNames[i]
              << " macro charge per particle [C]: " << macrocharge << endl;
        *gmsg << level2 << "* Beam[" << i << "] " << beamNames[i]
              << " macro mass per particle [GeV/c^2]: " << macromass << endl;
        *gmsg << level2 << "* Beam[" << i << "] " << beamNames[i]
              << " particles per macro particle: " << part_per_macro_ratio << endl
              << endl;

        if (decayRoots_m[i] != i) {
            // A decay daughter beam gets particles only from the decay.
            emissionSourcesLists.emplace_back();
        } else {
            EmissionSourceList* esl = EmissionSourceList::find(b->getEmissionSourceListName());
            const auto& sources     = esl->fetchSources();
            if (sources.empty()) {
                throw OpalException(
                        "TrackRun::execute",
                        "Emission sources list for beam '" + beamNames[i]
                                + "' must contain at least one EMISSIONSOURCE.");
            }
            emissionSourcesLists.emplace_back(sources.begin(), sources.end());
        }

        globalProcessesLists[i] = makeGlobalProcessesForBeam(*b, i);
    }

    // MOMENTS validation precedes output/container allocation and all sampling.
    if (Track::block->initialOrbit)
        Track::block->initialOrbit->validateLattice(*Track::block->use->fetchLine());
    matchedSampling_m.reset();
    for (const auto& sources : emissionSourcesLists)
        for (const auto* source : sources) {
            auto* distribution = Distribution::find(source->getDistributionName());
            if (distribution->getMomentsName().empty()) continue;
            if (!Track::block->matchedMoments
                || Track::block->matchedMomentsName != distribution->getMomentsName())
                throw OpalException(
                        "MOMENTS", "The source MATCH must be resolved by a fresh TRACK command.");
            if (beams.size() != 1 || sources.size() != 1 || isFollowupTrack_m
                || Track::block->matchedMomentsConsumed || opal_m->inRestartRun()
                || Attributes::getBool(itsAttr[TRACKRUN::SPECTRALTUNES]))
                throw OpalException(
                        "MOMENTS",
                        "Requires one fresh beam/source and ordinary tracking; no restart, reuse "
                        "or SPECTRALTUNES.");
            distribution->execute();
            validateMatchedSource(*source);
            const auto& selected = *Track::block->matchedMoments;
            if (selected.kv && distribution->getType() != DistributionType::KV)
                throw OpalException("MOMENTS", "A coasting KV MATCH requires TYPE=KV sampling.");
            selected.source.launch.validate(
                    Track::block->use->getOpalName(), beams.front()->getParticleName(),
                    beams.front()->getReference());
            matchedSampling_m = MatchedDistributionCovariance::prepare(
                    selected.source, selected.transverse.covariance, distribution->getSigmaR()[2],
                    distribution->getSigmaP()[2]);
        }

    if (Track::block->matchedMoments && !matchedSampling_m)
        throw OpalException("MOMENTS", "The selected MOMENTS source changed after TRACK setup.");

    const bool isRestart = opal_m->inRestartRun();
    if (isRestart) {
        opal_m->setOpenMode(OpalData::OpenMode::APPEND);
        for (size_t i = 0; i < emissionSourcesLists.size(); ++i) {
            for (const EmissionSource* source : emissionSourcesLists[i]) {
                Distribution* distribution = Distribution::find(source->getDistributionName());
                distribution->setDistType();
                distribution->setDist();
                if (distribution->emitting_m || source->getT0() > 0.0
                    || distribution->getType() == DistributionType::EMITTEDFROMFILE) {
                    throw OpalException(
                            "TrackRun::execute",
                            "Checkpoint restart does not yet support time-dependent or delayed "
                            "emission sources (beam '"
                                    + beamNames[i] + "', distribution '"
                                    + source->getDistributionName() + "').");
                }
            }
            if (!globalProcessesLists[i].empty()) {
                throw OpalException(
                        "TrackRun::execute",
                        "Checkpoint restart does not yet support stochastic global processes "
                        "such as DECAY (beam '"
                                + beamNames[i] + "').");
            }
        }
    }

    // Parser-owned commands are consumed once. Runtime solver objects retain only this
    // immutable snapshot and never borrow FieldSolverCmd or EmissionSource objects.
    auto spaceChargeConfig =
            opalx::spacecharge::buildSpaceChargeConfig(*fs_m, emissionSourcesLists);
    const auto* kvConfig = std::get_if<opalx::spacecharge::CoastingKvConfig>(&spaceChargeConfig);
    if (kvConfig || (Track::block->matchedMoments && Track::block->matchedMoments->kv)) {
        if (!kvConfig || !Track::block->matchedMoments || !Track::block->matchedMoments->kv
            || beams.size() != 1 || emissionSourcesLists.size() != 1
            || emissionSourcesLists.front().size() != 1
            || Distribution::find(emissionSourcesLists.front().front()->getDistributionName())
                               ->getType()
                       != DistributionType::KV)
            throw OpalException(
                    "KV",
                    "Tracking requires a coasting KV MATCH, TYPE=KV distribution and TYPE=KV "
                    "FIELDSOLVER.");
        const double current = Track::block->matchedMoments->kv->current;
        if (beams.front()->hasPolarization())
            throw OpalException(
                    "KV",
                    "The transverse force closure does not provide physical self E/B for spin "
                    "tracking.");
        if (kvConfig->current != current)
            throw OpalException(
                    "KV", "FIELDSOLVER CURRENT must equal the matched coasting CURRENT [A].");
    }
    opalx::spacecharge::DirichletPlaneConfig dirichletPlane;
    const auto* rzConfig =
            std::get_if<opalx::spacecharge::AxisymmetricRZConfig>(&spaceChargeConfig);
    const bool axisymmetricSpaceCharge = rzConfig != nullptr;
    const bool isRing =
            Track::block->use->fetchLine()->getBeamlineTopology() == BeamlineTopology::RING;
    const bool collectiveRK4  = Track::block->timeIntegrator == Steppers::TimeIntegrator::RK4;
    const bool rk4StageSolves = rzConfig && rzConfig->rk4StageSolves;
    if (rk4StageSolves && !collectiveRK4) {
        throw OpalException("TrackRun::execute", "RK4_STAGE_SOLVES requires TIMEINTEGRATOR=RK4.");
    }
    if (collectiveRK4) {
        if (isRing || Track::block->kineticEnergyStopGeV > 0.0) {
            throw OpalException(
                    "TrackRun::execute", "Collective RK4 requires a LINE without RF gap events.");
        }
        if (std::any_of(beams.begin(), beams.end(), [](const auto* beam) {
                return beam->hasPolarization();
            })) {
            throw OpalException("TrackRun::execute", "Collective RK4 does not integrate spin.");
        }
        if (!itsAttr[TRACKRUN::SCFIELDUPDATE].defaultUsed()) {
            throw OpalException(
                    "TrackRun::execute",
                    "SCFIELDUPDATE applies to LF2. Collective RK4 always solves after emission "
                    "at the start of the step.");
        }
    }
    if (collectiveRK4 && fs_m->getType() == "P3M") {
        for (const auto& sources : emissionSourcesLists)
            for (const auto* source : sources) {
                auto* distribution = Distribution::find(source->getDistributionName());
                distribution->setDistType();
                if (source->getT0() > 0.0
                    || distribution->getType() == DistributionType::EMITTEDFROMFILE
                    || Attributes::getBool(*distribution->findAttribute("EMITTED")))
                    throw OpalException(
                            "TrackRun::execute",
                            "Collective RK4 with P3M requires a fully populated bunch. "
                            "P3M pair forces do not support fractional emission charge.");
            }
    }
    if (isRing && axisymmetricSpaceCharge) {
        throw OpalException(
                "TrackRun::execute",
                "FIELDSOLVER TYPE=AXISYMMETRIC requires a straight LINE. "
                "RING tracking is unsupported.");
    }
    if (rzConfig) dirichletPlane = rzConfig->dirichletPlane;
    if (kvConfig)
        *gmsg << level2
              << "* KV tracking: transverse coasting RMS force closure; force-equivalent E, B=0. "
                 "No longitudinal match or physical self-field/spin diagnostics."
              << endl;
    // KV is stateless: rejected trials restore the first drift and recompute
    // global moments/fields without a mesh, migration or solver history.
    bool retrySafeBoundaryTracking = kvConfig != nullptr;
    if (const auto* cartesian =
                std::get_if<opalx::spacecharge::CartesianPIC3DConfig>(&spaceChargeConfig)) {
        dirichletPlane = cartesian->dirichletPlane;
        // Boundary retries belong to the bare analytic-ring benchmark. A
        // diagnostic particle selection must never impose retries of the
        // collective PIC solve. Keep non-NONE backends on the ordinary path.
        // Even NONE may traverse the binning adapter, so exclude stateful
        // binning/diagnostics and repartitioning from retry eligibility.
        const auto& bin          = cartesian->binning;
        const bool retrySafeBins = !bin
                                   || (!bin->adaptive && bin->maximumBins == 1
                                       && (bin->dumpFile.empty() || bin->dumpFrequency == 0)
                                       && bin->tablePrintFrequency == 0);
        retrySafeBoundaryTracking =
                retrySafeBins && cartesian->repartitionFrequency == 0
                && cartesian->backend == opalx::spacecharge::PoissonSolverType::None
                && !dirichletPlane.enabled();
#ifdef OPALX_FIELD_DEBUG
        // Unbinned backend field dumps are numbered by attempted solve.
        if (!bin) retrySafeBoundaryTracking = false;
#endif
    }
    const auto cartesianDomainConfig =
            opalx::spacecharge::makeCartesianDomainConfig(spaceChargeConfig);

    /*
    Need the following units for mass and charge:
    - Charge per macro particle in [C], this should be macrocharge_m or q_m in the bunch.
      This will be used for the field calculations.
    - The pusher needs consistent units: eV for mass and elementary charges for charge.
      This will (hopefully) be handled inside the pusher routines!
    */

    initDataSink(beams.size());

    // Set total particles per container (beam)
    std::vector<size_t> totalParticlesPerBeam(beams.size());
    for (size_t i = 0; i < beams.size(); ++i) {
        Beam* b                  = beams[i];
        totalParticlesPerBeam[i] = computeTotalAllocationForBunch(b, emissionSourcesLists[i]);
    }

    // Create PartBunch with multiple particle containers.
    bunch_m = std::make_unique<bunch_type>(
            macrocharges,                     // Macro charge [C]
            macromasses,                      // Macro Mass [GeV]
            beams,                            // Beam objects per container
            totalParticlesPerBeam,            // Per-beam particle counts for allocation
            Options::loadBalancingThreshold,  // Load balancing threshold
            collectiveRK4 ? "RK4" : "LF2",    // Integrator
            cartesianDomainConfig);           // Cartesian domain and particle-layout setup

    // Validate container setup produced by constructor
    const auto& particleContainers = bunch_m->getParticleContainers();
    if (particleContainers.size() != beams.size()) {
        throw OpalException(
                "TrackRun::execute", "Mismatch between number of beams and particle containers.");
    }

    // Global processes
    setupGlobalProcesses(std::move(globalProcessesLists));
    wireDaughterContainers(beams);

    // BC handler
    *gmsg << level2 << fs_m->constructBCHandler() << endl;

    setupBoundaryGeometry();

    // Get algorithm to use.
    setRunMethod();

    switch (method_m) {
        case RunMethod::PARALLEL: {
            break;
        }
        default: {
            throw OpalException("TrackRun::execute", "Unknown \"METHOD\" for the \"RUN\" command");
        }
    }

    // double deltaP = Attributes::getReal(itsAttr[Distribution::OFFSETP]);
    // if (inputMoUnits_m == InputMomentumUnits::EVOVERC) {
    //     deltaP = Util::convertMomentumEVoverCToBetaGamma(deltaP, beam->getM());
    // }

    if (ippl::Comm->rank() == 0) {
        long number_of_processors = sysconf(_SC_NPROCESSORS_ONLN);
        *gmsg << level5 << "sysconf(_SC_NPROCESSORS_ONLN)= " << number_of_processors << endl;

        // *gmsg << "omp_get_max_threads() " << omp_get_max_threads() << endl;

        int world_size;
        MPI_Comm_size(MPI_COMM_WORLD, &world_size);
        *gmsg << level5 << "MPI_Comm_size= " << world_size << endl;
    }

    // A fresh run samples its distributions. A restart restores the exact saved particle state
    // instead, so sampling it again would duplicate particles and consume random numbers.
    OpalData::getInstance()->setGlobalPhaseShift(0.0);
    std::vector<emittingSamplers_t> emittingSamplersList(particleContainers.size());
    std::vector<std::optional<Vector_t<double, 3>>> beamReferenceMomenta(particleContainers.size());
    CheckpointFile::Metadata restartMetadata;
    if (isRestart) {
        restartMetadata = CheckpointFile::read(opal_m->getRestartFileName(), *bunch_m);
        ds_m->rewindToCheckpoint(*bunch_m);
        *gmsg << level1 << "* Restored checkpoint '" << opal_m->getRestartFileName()
              << "' at global step " << restartMetadata.globalTrackStep
              << ", t = " << Util::getTimeString(restartMetadata.time) << "." << endl;
    } else {
        for (size_t i = 0; i < particleContainers.size(); ++i) {
            beamReferenceMomenta[i] = setupDistributionsAndSamplers(
                    emissionSourcesLists[i], beams[i], emittingSamplersList[i], i);
        }
    }
    spaceChargeSolver_m =
            opalx::spacecharge::makeSpaceChargeSolver(std::move(spaceChargeConfig), *bunch_m, ds_m);

    if (!isRestart) {
        // Refresh the initial particle statistics after distribution setup.
        bunch_m->setCharge();
        bunch_m->setMass();
    }

    std::vector<opalx::moments::BeamMoments> initialMoments;
    for (const auto& pc : bunch_m->getParticleContainers()) {
        initialMoments.push_back(opalx::moments::compute(*pc, PartBunch_t::printedMoments));
    }
    bunch_m->print(*gmsg, initialMoments);

    // Set ZStart, ZStop, and dT
    if (!isRestart && bunch_m->getParticleContainer()->getTotalNum() > 0) {
        double spos = Track::block->zstart;
        auto& zstop = Track::block->zstop;
        auto it     = Track::block->dT.begin();

        unsigned int i = 0;
        while (i + 1 < zstop.size() && zstop[i + 1] < spos) {
            ++i;
            ++it;
        }

        bunch_m->setdT(*it);
    } else if (!isRestart) {
        Track::block->zstart = 0.0;
    }

    /* \todo this is also not unsed in the master.
       This needs to come back as soon as we have RF

       findPhasesForMaxEnergy();

    */
    Track::block->use->prepareForTracking();

    auto maxSteps           = Track::block->localTimeSteps;
    auto sStop              = Track::block->zstop;
    const double ringPeriod = isRing ? Track::block->use->getLength() : 0.0;
    if (isRing && (!(ringPeriod > 0.0) || !std::isfinite(ringPeriod))) {
        throw OpalException("TrackRun::execute", "A RING requires a positive circumference.");
    }
    unsigned long long directedTurns = 0;
    const double kineticStop         = Track::block->kineticEnergyStopGeV;
    if (kineticStop > 0) {
        if (!isRing || isRestart || !itsAttr[TRACKRUN::TURNS].defaultUsed()
            || Track::block->dT.size() != 1 || maxSteps.size() != 1 || sStop.size() != 1
            || !(Track::block->dT.front() > 0))
            throw OpalException(
                    "TrackRun::execute",
                    "EKINSTOP requires a non-restarted RING, one positive DT segment and no "
                    "explicit TURNS.");
        sStop.front() = std::numeric_limits<double>::max();
    }
    if (!itsAttr[TRACKRUN::TURNS].defaultUsed() && isRing
        && !Attributes::getBool(itsAttr[TRACKRUN::SPECTRALTUNES])) {
        const double requestedTurns = Attributes::getReal(itsAttr[TRACKRUN::TURNS]);
        const double roundedTurns   = std::round(requestedTurns);
        if (!std::isfinite(requestedTurns)
            || requestedTurns >= static_cast<double>(std::numeric_limits<unsigned long long>::max())
            || requestedTurns < 1.0 || std::abs(requestedTurns - roundedTurns) > 1.0e-12) {
            throw OpalException(
                    "TrackRun::execute", "TURNS must be a positive integer for a RING.");
        }
        if (Track::block->dT.size() != 1 || maxSteps.size() != 1 || sStop.size() != 1) {
            throw OpalException(
                    "TrackRun::execute",
                    "RING tracking with explicit TURNS currently requires one DT/MAXSTEPS/ZSTOP "
                    "segment.");
        }

        const auto turns = static_cast<unsigned long long>(roundedTurns);
        if (beams.size() != 1)
            throw OpalException("TrackRun::execute", "Localized TURNS requires one beam.");
        if (isRestart) {
            throw OpalException(
                    "TrackRun::execute",
                    "Explicit RING TURNS restart requires persisted return-plane counters and is "
                    "not supported yet.");
        }
        directedTurns                = turns;
        const double beta            = Track::block->reference.getBeta();
        const double distancePerStep = Physics::c * std::abs(Track::block->dT.front()) * beta;
        if (!(distancePerStep > 0.0)) {
            throw OpalException(
                    "TrackRun::execute",
                    "A RING tracked with TURNS requires positive circumference, DT, and "
                    "reference velocity.");
        }

        const double pathLength     = roundedTurns * ringPeriod;
        const double estimatedSteps = std::ceil(pathLength / distancePerStep);
        const double safetySteps    = 2.0 * estimatedSteps + 100.0;
        if (!std::isfinite(safetySteps)
            || safetySteps >= static_cast<double>(std::numeric_limits<unsigned long long>::max())) {
            throw OpalException("TrackRun::execute", "RING TURNS step budget overflows.");
        }

        sStop.front()    = std::numeric_limits<double>::max();
        maxSteps.front() = std::max(maxSteps.front(), static_cast<unsigned long long>(safetySteps));
        *gmsg << level1 << "* RING " << Track::block->use->getOpalName() << ": tracking " << turns
              << " directed turns; nominal circumference for step-budget estimate = " << ringPeriod
              << " m." << endl;
    }

    itsTracker_m = std::make_unique<ParallelTracker>(
            *Track::block->use->fetchLine(), *bunch_m, *spaceChargeSolver_m, dirichletPlane, ds_m,
            false, maxSteps, Track::block->zstart, sStop, Track::block->dT, emittingSamplersList,
            isRestart, static_cast<unsigned long long>(restartMetadata.globalTrackStep),
            restartMetadata.dt,
            StepSizeConfig::ResumePosition{
                    restartMetadata.stepSizeSegment, restartMetadata.stepsCompletedInSegment},
            ringPeriod);
    static_cast<ParallelTracker*>(itsTracker_m.get())
            ->setBeamReferenceMomenta(std::move(beamReferenceMomenta));
    if (Track::block->initialOrbit) {
        if (beams.size() != 1 || isRestart || Attributes::getBool(itsAttr[TRACKRUN::SPECTRALTUNES]))
            throw OpalException(
                    "INITIALORBIT", "Requires one fresh beam and ordinary particle tracking.");
        Track::block->initialOrbit->validate(
                Track::block->use->getOpalName(), beams.front()->getParticleName(),
                beams.front()->getReference());
        for (const auto& samplers : emittingSamplersList)
            for (const auto& sampler : samplers)
                if (!sampler->isEmissionDone(Track::block->initialOrbit->time))
                    throw OpalException("INITIALORBIT", "Ongoing emission is not supported.");
        static_cast<ParallelTracker*>(itsTracker_m.get())
                ->setInitialOrbit(*Track::block->initialOrbit);
    }
    // Other solver configurations retain the ordinary unsplit integration sequence.
    static_cast<ParallelTracker*>(itsTracker_m.get())->bareTracking_m = fs_m->getType() == "NONE";
    static_cast<ParallelTracker*>(itsTracker_m.get())->axisymmetricSpaceCharge_m =
            axisymmetricSpaceCharge;
    static_cast<ParallelTracker*>(itsTracker_m.get())->collectiveRK4_m  = collectiveRK4;
    static_cast<ParallelTracker*>(itsTracker_m.get())->rk4StageSolves_m = rk4StageSolves;
    static_cast<ParallelTracker*>(itsTracker_m.get())->allowBoundaryControl_m =
            retrySafeBoundaryTracking;
    static_cast<ParallelTracker*>(itsTracker_m.get())->setRequestedTurns(directedTurns);
    static_cast<ParallelTracker*>(itsTracker_m.get())->setKineticEnergyStop(kineticStop * 1e9);
    static_cast<ParallelTracker*>(itsTracker_m.get())
            ->setSpaceChargeFieldUpdate(
                    Attributes::getString(itsAttr[TRACKRUN::SCFIELDUPDATE]) == "PRESTEP"
                            ? ParallelTracker::SpaceChargeFieldUpdate::PRESTEP
                            : ParallelTracker::SpaceChargeFieldUpdate::MIDPOINT);
    if (Attributes::getBool(itsAttr[TRACKRUN::SPECTRALTUNES])) {
        const double turns  = Attributes::getReal(itsAttr[TRACKRUN::TURNS]);
        const double sample = Attributes::getReal(itsAttr[TRACKRUN::TUNESAMPLE]);
        const auto initial  = beams.front()->getTuneInitial();
        if (!isRing || isRestart || kineticStop > 0 || beams.size() != 1
            || fs_m->getType() != "NONE" || beams.front()->getParticleName() != "PROTON"
            || Track::block->dT.size() != 1 || initial.empty() || initial.size() % 3
            || !(turns >= 1 && turns <= 100000 && turns == std::floor(turns))
            || !(sample >= 1 && sample <= 100000 && sample == std::floor(sample))
            || Track::block->stepsPerTurn <= 0 || !(Track::block->dT.front() > 0)
            || !beams.front()->getGlobalProcessNames().empty())
            throw OpalException(
                    "TrackRun",
                    "SPECTRALTUNES requires non-restarted proton RING, one beam/DT, "
                    "FIELDSOLVER=NONE, TUNEINITIAL triples and positive integer TURNS/TUNESAMPLE.");
        SpectralTunes::Settings settings;
        settings.turns        = static_cast<unsigned>(turns);
        settings.sampleEvery  = static_cast<unsigned>(sample);
        settings.stepsPerTurn = Track::block->stepsPerTurn;
        settings.dt           = Track::block->dT.front();
        settings.sector       = Attributes::getString(itsAttr[TRACKRUN::TUNESECTOR]);
        settings.integrator   = ExternalFieldRayTracker::parseIntegrationMethod(
                Attributes::getString(itsAttr[TRACKRUN::TUNEINTEGRATOR]));
        if (size_t(settings.turns) * settings.stepsPerTurn > Track::block->localTimeSteps.front())
            throw OpalException("TrackRun", "Spectral tune steps exceed TRACK MAXSTEPS.");
        static_cast<ParallelTracker*>(itsTracker_m.get())->setSpectralTunes(initial, settings);
    }
    itsTracker_m->execute();
    if (Track::block->matchedMoments) Track::block->matchedMomentsConsumed = true;

    /*
    opal_m->setRestartRun(false);

    opal_m->bunchIsAllocated();
    */
}

void TrackRun::setRunMethod() {
    if (!itsAttr[TRACKRUN::METHOD]) {
        throw OpalException(
                "TrackRun::setRunMethod",
                "The attribute \"METHOD\" isn't set for the \"RUN\" command");
    } else {
        auto it = stringMethod_s.right.find(Attributes::getString(itsAttr[TRACKRUN::METHOD]));
        if (it != stringMethod_s.right.end()) {
            method_m = it->second;
        }
    }
}

std::string TrackRun::getRunMethodName() const { return stringMethod_s.left.at(method_m); }

void TrackRun::initDataSink(size_t numParticleContainers) {
    phaseSpaceSinks_m.clear();
    phaseSpaceSinks_m.reserve(numParticleContainers);

    const bool isRestart        = opal_m->inRestartRun();
    const std::string inputBase = opal_m->getInputBasename();

    for (size_t i = 0; Options::enableHDF5 && i < numParticleContainers; ++i) {
        const std::string stem =
                DataSink::diagnosticStemForContainer(inputBase, numParticleContainers, i);
        const std::string dest = stem + std::string(".h5");

        if (isRestart && std::filesystem::exists(dest)) {
            phaseSpaceSinks_m.push_back(
                    std::make_unique<H5PartWrapperForPT>(dest, -1, dest, H5_O_RDWR));
        } else if (!isRestart && isFollowupTrack_m) {
            phaseSpaceSinks_m.push_back(
                    std::make_unique<H5PartWrapperForPT>(
                            dest, -1, stem + std::string(".h5"), H5_O_WRONLY));
        } else {
            phaseSpaceSinks_m.push_back(std::make_unique<H5PartWrapperForPT>(dest, H5_O_WRONLY));
        }
    }

    const std::vector<H5PartWrapper*> sinks = borrowedPhaseSpaceSinks();
    if (!isRestart) {
        if (!opal_m->hasDataSinkAllocated()) {
            opal_m->setDataSink(new DataSink(sinks, false, numParticleContainers));
        } else {
            DataSink* raw = opal_m->getDataSink();
            raw->changeH5Wrappers(sinks);
        }
    } else {
        // All diagnostics continue under their original basename. Existing phase-space H5 files
        // are opened for append; absent ones are initialized as new diagnostic files.
        opal_m->setDataSink(new DataSink(sinks, false, numParticleContainers, inputBase, true));
    }

    // DataSink lifetime is managed by OpalData; TrackRun only borrows it.
    ds_m = opal_m->getDataSink();
}

std::vector<H5PartWrapper*> TrackRun::borrowedPhaseSpaceSinks() const {
    std::vector<H5PartWrapper*> sinks;
    sinks.reserve(phaseSpaceSinks_m.size());
    for (const auto& sink : phaseSpaceSinks_m) {
        sinks.push_back(sink.get());
    }
    return sinks;
}

void TrackRun::setupBoundaryGeometry() {
    if (Attributes::getString(itsAttr[TRACKRUN::BOUNDARYGEOMETRY]) != "NONE") {
        // Ask the dictionary if BoundaryGeometry is allocated.
        // If it is allocated use the allocated BoundaryGeometry
        if (!OpalData::getInstance()->hasGlobalGeometry()) {
            const std::string geomDescriptor =
                    Attributes::getString(itsAttr[TRACKRUN::BOUNDARYGEOMETRY]);
            BoundaryGeometry* bg = BoundaryGeometry::find(geomDescriptor)->clone(geomDescriptor);
            OpalData::getInstance()->setGlobalGeometry(bg);
        }
    }
}

void TrackRun::setupGlobalProcesses(
        std::vector<std::vector<std::unique_ptr<GlobalProcess>>> globalProcessesLists) {
    const auto& particleContainers = bunch_m->getParticleContainers();
    if (particleContainers.size() != globalProcessesLists.size()) {
        throw OpalException(
                "TrackRun::setupGlobalProcesses",
                "Mismatch between number of particle containers and global process lists.");
    }

    for (size_t i = 0; i < particleContainers.size(); ++i) {
        if (!particleContainers[i]) {
            continue;
        }
        particleContainers[i]->setGlobalProcesses(std::move(globalProcessesLists[i]));
    }
}

void TrackRun::wireDaughterContainers(const std::vector<Beam*>& beams) {
    const auto& containers                   = bunch_m->getParticleContainers();
    const std::vector<std::string> beamNames = Track::block->beamNames_m;

    for (std::size_t i = 0; i < beams.size(); ++i) {
        const std::string daughterName = beams[i]->getDaughterBeamName();
        if (daughterName.empty()) {
            continue;
        }

        // Find the container index whose beam name matches DAUGHTERBEAM (resolveDecayRoots has
        // already checked that it exists).
        auto it = std::find(beamNames.begin(), beamNames.end(), daughterName);
        const std::size_t daughterIdx =
                static_cast<std::size_t>(std::distance(beamNames.begin(), it));

        // Use the physical rest mass from the Beam definition (in GeV), not the
        // macro-particle mass from the container.
        const double daughterMass = beams[daughterIdx]->getMass();
        for (const auto& proc : containers[i]->getGlobalProcesses()) {
            auto* decayProc = dynamic_cast<Decay*>(proc.get());
            if (decayProc) {
                requireUnitMacroWeight(*beams[daughterIdx], "daughter");
                const double parentCharge   = beams[i]->getCharge();
                const double daughterCharge = beams[daughterIdx]->getCharge();
                if (daughterCharge != parentCharge) {
                    std::ostringstream msg;
                    msg << "Daughter beam \"" << daughterName
                        << "\" has CHARGE = " << daughterCharge << ", but its parent beam \""
                        << beamNames[i] << "\" has CHARGE = " << parentCharge
                        << ". A decay keeps the charge: set the same CHARGE on both beams (for "
                           "mu+ -> e+, CHARGE = +1 on the ELECTRON beam).";
                    throw OpalException("TrackRun::wireDaughterContainers", msg.str());
                }
                // A muon daughter (e.g. from pion decay) receives a per-particle
                // polarization from the decay, so its container must have spin storage -
                // which is enabled by setting POLARIZATION on the daughter muon BEAM.
                const ParticleType daughterType =
                        ParticleProperties::getParticleType(beams[daughterIdx]->getParticleName());
                if (daughterType == ParticleType::MUON && !beams[daughterIdx]->hasPolarization()) {
                    throw OpalException(
                            "TrackRun::wireDaughterContainers",
                            "Decay produces muons in daughter beam \"" + daughterName
                                    + "\", whose polarization must be tracked. Set POLARIZATION "
                                      "= {Px, Py, Pz} on that BEAM to enable spin tracking.");
                }
                decayProc->setDaughterContainer(containers[daughterIdx], daughterMass);
                *gmsg << level2 << "* Wired decay on beam \"" << beamNames[i]
                      << "\" to daughter beam \"" << daughterName << "\" (container " << daughterIdx
                      << ")." << endl;
            }
        }
    }

    // Decay daughter containers use the reference particle, frame, path length and orbit of
    // the first container of their decay chain.
    for (std::size_t i = 0; i < beams.size(); ++i) {
        bunch_m->setPcRoot(i, decayRoots_m[i]);
        if (decayRoots_m[i] != i) {
            *gmsg << level2 << "* Beam \"" << beamNames[i]
                  << "\" uses the reference particle of beam \"" << beamNames[decayRoots_m[i]]
                  << "\"." << endl;
        }
    }
}

size_t TrackRun::computeTotalAllocationForBunch(
        Beam* beam, const std::vector<EmissionSource*>& sources) const {
    size_t beamAllocSize = beam->getNumAlloc();

    size_t totalFromDists = 0;
    for (EmissionSource* src : sources) {
        auto* dist = Distribution::find(src->getDistributionName());
        totalFromDists += dist->getNumParticles();
    }

    if (totalFromDists > 0) {
        *gmsg << level3 << "* Sum of per-distribution NPARTDIST over all emission sources = "
              << totalFromDists << ", BEAM::NALLOC = " << beamAllocSize << endl;
        if (totalFromDists > beamAllocSize) {
            *gmsg << level1 << "* WARNING: Sum of NPARTDIST over all distributions ("
                  << totalFromDists << ") exceeds BEAM::NALLOC (" << beamAllocSize
                  << "). Allocation baseline may be insufficient; "
                  << "macro-charge per particle is still derived from BEAM::NALLOC." << endl;
        }
        return totalFromDists;
    }

    return beamAllocSize;
}

std::optional<Vector_t<double, 3>> TrackRun::setupDistributionsAndSamplers(
        const std::vector<EmissionSource*>& sources, Beam* beam,
        emittingSamplers_t& emittingSamplers, size_t index) {
    static IpplTimings::TimerRef samplingTime = IpplTimings::getTimer("samplingTime");

    IpplTimings::startTimer(samplingTime);

    // Common containers / parameters used by all samplers.
    auto pc               = bunch_m->getParticleContainer(index);
    Vector_t<int, Dim> nr = bunch_m->nr_m;
    const double avrgpz   = beam->getMomentum() / beam->getMass();

    emittingSamplers.clear();
    distrs_m.clear();
    bool hasFileSource = false;

    for (EmissionSource* src : sources) {
        // Distribution objects are registry-owned; samplers only borrow them.
        Distribution* opalDist = Distribution::find(src->getDistributionName());

        // Ensure distribution parameters and reference momentum are up to date.
        opalDist->setDistType();
        opalDist->setDist();
        opalDist->setAvrgPz(avrgpz);

        // File-based distributions carry absolute momenta. PC/ENERGY/GAMMA on the BEAM is
        // optional for them and only sets the reference momentum (see the return value).
        const bool usesFileMomentum = opalDist->getType() == DistributionType::FROMFILE
                                      || opalDist->getType() == DistributionType::EMITTEDFROMFILE;
        if (usesFileMomentum && Track::block->initialOrbit)
            throw OpalException(
                    "INITIALORBIT",
                    "FROMFILE/EMITTEDFROMFILE use absolute coordinates; use an orbit-local "
                    "generated distribution.");
        if (usesFileMomentum) {
            hasFileSource = true;
        } else {
            if (!beam->hasExplicitEnergy()) {
                throw OpalException(
                        "TrackRun::setupDistributionsAndSamplers()",
                        "The energy hasn't been set. "
                        "Set either \"GAMMA\", \"ENERGY\" or \"PC\" on the BEAM command.");
            }
        }

        distrs_m.push_back(opalDist);

        // Build a sampler instance for this emission source.
        std::shared_ptr<SamplingBase> sampler;
        switch (opalDist->getType()) {
            case DistributionType::KV: {
                if (!matchedSampling_m || index != 0 || sources.size() != 1
                    || !Track::block->matchedMoments)
                    throw OpalException("KV", "Missing validated per-source MATCH.");
                sampler = std::make_shared<Kv>(pc, *matchedSampling_m);
                break;
            }
            case DistributionType::UNIFORM:
                sampler = std::make_shared<Uniform>(pc, opalDist);
                break;
            case DistributionType::GAUSS:
                sampler = std::make_shared<Gaussian>(pc, opalDist);
                break;
            case DistributionType::MULTIVARIATEGAUSS:
                sampler = std::make_shared<MultiVariateGaussian>(pc, opalDist);
                if (!opalDist->getMomentsName().empty()) {
                    if (!matchedSampling_m || index != 0 || sources.size() != 1)
                        throw OpalException("MOMENTS", "Missing validated per-source covariance.");
                    Distribution::Matrix_t covariance;
                    for (unsigned i = 0; i < 6; ++i)
                        for (unsigned j = 0; j < 6; ++j)
                            covariance[i][j] = matchedSampling_m->covariance()[i][j];
                    static_cast<MultiVariateGaussian&>(*sampler).setPopulationCovariance(
                            covariance);
                    *gmsg << level2 << "* MOMENTS=" << opalDist->getMomentsName()
                          << ": target population covariance; transverse inputs/all correlations "
                             "overwritten, longitudinal widths retained."
                          << endl;
                }
                break;
            case DistributionType::FLATTOP:
                sampler = std::make_shared<FlatTop>(pc, opalDist);
                break;
            case DistributionType::OPALFLATTOP:
                sampler = std::make_shared<OpalFlatTop>(pc, opalDist);
                break;
            case DistributionType::FROMFILE:
                sampler = std::make_shared<FromFile>(pc, opalDist);
                break;
            case DistributionType::EMITTEDFROMFILE:
                sampler = std::make_shared<EmittedFromFile>(pc, opalDist);
                break;
            default:
                throw OpalException("Distribution::create", "Unknown \"TYPE\" of \"DISTRIBUTION\"");
        }

        // Per-source emission state. The distribution remains a shape sampler; source physics is
        // folded into the sampler setup here before particles are generated.
        const auto R0                = src->getR0();
        auto P0                      = src->getP0();
        const double t0              = src->getT0();
        const std::string emitModel  = src->getEmissionModel();
        const bool generatedEmission = opalDist->emitting_m
                                       && opalDist->getType() != DistributionType::FROMFILE
                                       && opalDist->getType() != DistributionType::EMITTEDFROMFILE;
        const double eKin                = src->getKineticEnergy();
        double emissionMomentumMagnitude = 0.0;
        if (generatedEmission && eKin > 0.0) {
            // EKIN is source-side kinetic energy in eV. Convert it to normalized momentum. For
            // EMISSIONMODEL=NONE it is added to P0Z, reproducing old OPAL's cathode-energy
            // increment. For ASTRA, the normalized half-sphere samples are stretched to this
            // magnitude in the sampler, then the P0 offset is added to every sampled momentum.
            const double thermalP = Util::getBetaGamma(eKin, beam->getMass() * Units::GeV2eV);
            if (emitModel == "NONE") {
                P0[2] += thermalP;
            } else if (emitModel == "ASTRA") {
                emissionMomentumMagnitude = thermalP;
            }
        }
        sampler->setEmissionOffsets(R0, P0, t0, emitModel, emissionMomentumMagnitude);

        // Initial polarization from BEAM (ignored if container has no spin attribute).
        const std::vector<double> pol = beam->getPolarization();
        sampler->setInitialPolarization({pol[0], pol[1], pol[2]});

        const size_t Ndist = opalDist->getNumParticles();
        size_t Nmutable    = Ndist;

        // Always call generateParticles once per source; time-independent samplers
        // will internally early-return when t0 > 0, while FlatTop will set up its
        // emission structures irrespective of t0.
        sampler->generateParticles(Nmutable, nr);

        const double globalShift = std::max(
                OpalData::getInstance()->getGlobalPhaseShift(), sampler->getGlobalTimeShift());
        OpalData::getInstance()->setGlobalPhaseShift(globalShift);

        // Time-dependent (emitted) distributions (e.g. FlatTop) and delayed
        // one-shot injectors (t0 > 0) participate in emitParticles(t, dt)
        // during tracking.
        if (opalDist->emitting_m || src->getT0() > 0.0
            || opalDist->getType() == DistributionType::EMITTEDFROMFILE) {
            emittingSamplers.push_back(sampler);
            *gmsg << level2 << "* Configured emitting source of type "
                  << opalDist->getTypeofDistribution() << " with NPARTDIST = " << Ndist
                  << ", t0 = " << t0 << endl;
        }
    }

    *gmsg << level2 << "* Particle sampling / sampler setup for all emission sources done." << endl;
    IpplTimings::stopTimer(samplingTime);

    if (beam->hasReferenceDirection() && !hasFileSource) {
        throw OpalException(
                "TrackRun::setupDistributionsAndSamplers()",
                "\"REFDIRECTION\" on beam \"" + beam->getOpalName()
                        + "\" needs a FROMFILE or EMITTEDFROMFILE distribution.");
    }
    if (!hasFileSource || !beam->hasExplicitEnergy()) {
        return std::nullopt;
    }
    const std::vector<double> dir = beam->getReferenceDirection();
    return Vector_t<double, 3>(avrgpz * dir[0], avrgpz * dir[1], avrgpz * dir[2]);
}

Inform& TrackRun::print(Inform& os) const {
    os << endl;
    os << "* ************* T R A C K  R U N *************************************************** "
       << endl;
    if (!isFollowupTrack_m) {
        os << "* Selected Tracking Method == " << getRunMethodName() << ", NEW TRACK" << '\n'
           << "* "
              "********************************************************************************** "
           << '\n';
    } else {
        os << "* Selected Tracking Method == " << getRunMethodName() << ", FOLLOWUP TRACK" << '\n'
           << "* "
              "********************************************************************************** "
           << '\n';
    }
    os << "* Phase space dump frequency    = " << Options::psDumpFreq << '\n'
       << "* c0 phase space dump frequency = " << Options::c0PsDumpFreq
       << " (-1 follows PSDUMPFREQ, 0 disables c0 HDF5)" << '\n'
       << "* Statistics dump frequency     = " << Options::statDumpFreq << " w.r.t. the time step."
       << '\n'
       << "* Rank distribution print freq. = " << Options::printRankDistrFreq
       << " w.r.t. the time step." << '\n'
       << "* Rank H5 dump                  = " << std::boolalpha << Options::rankDump
       << std::noboolalpha << '\n'
       << "* DT                            = " << Track::block->dT.front() << " [s]\n"
       << "* MAXSTEPS                      = " << Track::block->localTimeSteps.front() << '\n';

    std::string primaryBeamName;
    if (Track::block && !Track::block->beamNames_m.empty()) {
        primaryBeamName = Track::block->beamNames_m.front();
    }

    if (!primaryBeamName.empty()) {
        Beam* beam = Beam::find(primaryBeamName);
        os << "* Mass of simulation particle   = " << beam->getMassPerParticle() << " [GeV/c^2]"
           << '\n'
           << "* Charge of simulation particle = " << beam->getChargePerParticle() << " [C]"
           << '\n';
    } else {
        os << "* Mass of simulation particle   = <unresolved>" << '\n'
           << "* Charge of simulation particle = <unresolved>" << '\n';
    }
    os << "* ********************************************************************************** ";
    return os;
}
