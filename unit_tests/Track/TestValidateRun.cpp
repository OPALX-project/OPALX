//
// Tests for validate(): run descriptions built by hand, no input file.
//
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "Physics/Physics.h"
#include "Track/BuildElements.h"
#include "Track/ValidateRun.h"
#include "changes.h"

using namespace opalx::run;

namespace {

    AttributeEntry entry(const std::string& name, AttributeValue value, bool set = true) {
        AttributeEntry e;
        e.name        = name;
        e.hasValue    = true;
        e.defaultUsed = !set;
        e.value       = std::move(value);
        return e;
    }

    ElementDescription element(
            const std::string& name, const std::string& type, const std::string& keyword) {
        ElementDescription e;
        e.object.name    = name;
        e.object.keyword = keyword;
        e.elementType    = type;
        return e;
    }

    /// A valid run: one proton beam with one source, a field solver and a LINE of a drift.
    RunDescription validRun() {
        RunDescription run;
        run.track.beamNames = {"B1"};
        run.track.dT        = {1e-11};
        run.track.maxSteps  = {100};
        run.track.zStop     = {1.0};
        run.track.run.attributes.push_back(entry("FIELDSOLVER", std::string("FS1")));
        run.track.run.attributes.push_back(entry("METHOD", std::string("PARALLEL")));
        run.track.fieldSolverType = "NONE";
        run.fieldSolver           = ObjectDescription{"FIELDSOLVER", "FS1", {}};

        BeamDescription beam;
        beam.object.name  = "B1";
        beam.particleName = "PROTON";
        beam.reference.setM(Physics::m_p * 1e9);
        beam.reference.setQ(1);
        beam.reference.setBeta(0.4);
        beam.emissionSourceList      = "SRC";
        beam.emissionSourceListFound = true;
        beam.hasEmissionSources      = true;
        beam.hasExplicitEnergy       = true;
        SourceDescription source;
        source.name              = "ES1";
        source.distribution      = "DI";
        source.distributionFound = true;
        source.distributionType  = "GAUSS";
        beam.sources.push_back(source);
        run.beams.push_back(beam);

        run.line.name = "L1";
        run.line.elements.push_back(element("D1", "Drift", "DRIFT"));
        return run;
    }

    bool contains(const std::vector<std::string>& errors, const std::string& text) {
        return std::any_of(errors.begin(), errors.end(), [&](const std::string& e) {
            return e.find(text) != std::string::npos;
        });
    }

}  // namespace

TEST(ValidateRun, ValidRunHasNoErrors) { EXPECT_TRUE(validate(validRun()).empty()); }

TEST(ValidateRun, MissingFieldSolverAndBeam) {
    RunDescription run                   = validRun();
    // FIELDSOLVER unset, as buildRunDescription() records it.
    run.track.run.attributes[0].hasValue = false;
    run.track.beamNames.push_back("B2");
    const auto errors = validate(run);
    EXPECT_TRUE(contains(errors, "\"FIELDSOLVER\" must be set in \"RUN\" command."));
    EXPECT_TRUE(contains(errors, "Beam \"B2\" not found."));
}

TEST(ValidateRun, ReportsAllErrorsTogether) {
    RunDescription run    = validRun();
    run.beams[0].isPhoton = true;
    run.beams[0].sources.clear();
    run.beams[0].untilMaxSteps = true;
    run.track.zStopGiven       = true;
    const auto errors          = validate(run);
    ASSERT_EQ(errors.size(), 3u) << joinErrors(errors);
    EXPECT_TRUE(contains(errors, "PARTICLE=PHOTON"));
    EXPECT_TRUE(contains(errors, "must contain at least one EMISSIONSOURCE"));
    EXPECT_TRUE(contains(errors, "has both a ZSTOP (from TRACK) and UNTILMAXSTEPS"));
}

TEST(ValidateRun, MissingDistribution) {
    RunDescription run                        = validRun();
    run.beams[0].sources[0].distributionFound = false;
    EXPECT_TRUE(contains(validate(run), "Distribution \"DI\" not found"));
}

TEST(ValidateRun, GeneratedDistributionNeedsBeamEnergy) {
    RunDescription run             = validRun();
    run.beams[0].hasExplicitEnergy = false;
    EXPECT_TRUE(contains(validate(run), "The energy of beam \"B1\" hasn't been set."));
    run.beams[0].sources[0].distributionType = "FROMFILE";
    EXPECT_TRUE(validate(run).empty());
}

TEST(ValidateRun, ReferenceDirectionNeedsFileDistribution) {
    RunDescription run                 = validRun();
    run.beams[0].hasReferenceDirection = true;
    EXPECT_TRUE(contains(validate(run), "\"REFDIRECTION\" on beam \"B1\" needs a FROMFILE"));
    run.beams[0].sources[0].distributionType = "EMITTEDFROMFILE";
    EXPECT_TRUE(validate(run).empty());
}

TEST(ValidateRun, MonitorsNeedLossOutputAndTheirOwnFileNames) {
    RunDescription run     = validRun();
    run.options.enableHDF5 = true;
    run.line.elements.push_back(element("M1", "Monitor", "MONITOR"));
    run.line.elements.push_back(element("M2", "Monitor", "MONITOR"));
    EXPECT_TRUE(validate(run).empty());
    run.line.elements.back().object.attributes.push_back(entry("OUTFN", std::string("M1.h5")));
    EXPECT_TRUE(contains(validate(run), "Duplicate file name for output, 'M1', detected"));
    run.options.enableHDF5 = false;
    EXPECT_TRUE(contains(validate(run), "You must select an OPTION to save Loss data files"));
}

// Proves that the two MONITOR rules hold for a PROBE, which gets the element type of a MONITOR
// from its keyword: a loss output must be on, and its file name must differ from a monitor's.
TEST(ValidateRun, ProbesFollowTheMonitorRules) {
    RunDescription run = validRun();
    run.line.elements.push_back(element("M1", "Monitor", "MONITOR"));
    run.line.elements.push_back(element("P1", elementTypeOf("PROBE"), "PROBE"));
    EXPECT_TRUE(contains(validate(run), "You must select an OPTION to save Loss data files"));
    run.options.enableHDF5 = true;
    EXPECT_TRUE(validate(run).empty());
    run.line.elements.back().object.attributes.push_back(entry("OUTFN", std::string("M1")));
    EXPECT_TRUE(contains(validate(run), "Duplicate file name for output, 'M1', detected"));
}

TEST(ValidateRun, OlderVersionListsLaterChanges) {
    RunDescription run  = validRun();
    run.options.version = 10000;
    Versions::changes.emplace(100, "1.0: unchanged.");
    Versions::changes.emplace(9999, "99.99: SIGMAX means something else.");
    const auto errors = validate(run);
    Versions::changes.clear();
    ASSERT_EQ(errors.size(), 1u) << joinErrors(errors);
    EXPECT_TRUE(contains(errors, "99.99: SIGMAX means something else."));
    EXPECT_FALSE(contains(errors, "1.0: unchanged."));
    EXPECT_TRUE(contains(errors, "\nOPTION, VERSION = "));
}

TEST(ValidateRun, Rk4RefusesPolarizedBeams) {
    RunDescription run       = validRun();
    run.track.timeIntegrator = "RK4";
    EXPECT_TRUE(validate(run).empty());

    run.beams[0].hasPolarization = true;
    const auto errors            = validate(run);
    ASSERT_EQ(errors.size(), 1u) << joinErrors(errors);
    EXPECT_EQ(
            errors[0],
            "Beam \"B1\" has a POLARIZATION, but TRACK TIMEINTEGRATOR = \"RK4\" does not "
            "transport spin. Use TIMEINTEGRATOR = \"BORIS\".");
    run.track.timeIntegrator = "BORIS";
    EXPECT_TRUE(validate(run).empty());
}

// A line with a SINGLEGAP is refused with RK4, which has no drifts for the gap, and accepted with
// BORIS.
TEST(ValidateRun, Rk4RefusesSingleGap) {
    RunDescription run = validRun();
    run.line.elements.push_back(element("G1", "SingleGap", "SINGLEGAP"));
    EXPECT_TRUE(validate(run).empty());

    run.track.timeIntegrator = "RK4";
    const auto errors        = validate(run);
    ASSERT_EQ(errors.size(), 1u) << joinErrors(errors);
    EXPECT_EQ(
            errors[0],
            "SINGLEGAP \"G1\" cannot be tracked with TRACK TIMEINTEGRATOR = \"RK4\": RK4 has no "
            "drifts in which the gap could act. Use TIMEINTEGRATOR = \"BORIS\".");
    run.track.timeIntegrator = "BORIS";
    EXPECT_TRUE(validate(run).empty());
}

TEST(ValidateRun, DecayDaughterBeams) {
    RunDescription run           = validRun();
    BeamDescription mu           = run.beams[0];
    mu.object.name               = "MU";
    mu.hasExplicitEnergy         = true;
    run.beams[0].globalProcesses = {"DECAY"};
    run.beams[0].daughterBeam    = "MU";
    run.beams.push_back(mu);
    run.track.beamNames.push_back("MU");
    const auto errors = validate(run);
    EXPECT_TRUE(
            contains(errors, "\"GAMMA\", \"ENERGY\" and \"PC\" are not allowed on beam \"MU\""));
    EXPECT_TRUE(contains(errors, "\"SOURCES\" is not allowed on beam \"MU\""));
}

TEST(ValidateRun, TurnsIsAWholeNumberOnARing) {
    RunDescription run = validRun();
    run.line.closed    = true;
    for (const double turns : {0.0, -1.0, 1.5, std::nan("")}) {
        run.track.turns   = turns;
        const auto errors = validate(run);
        ASSERT_EQ(errors.size(), 1u) << turns << ": " << joinErrors(errors);
        EXPECT_TRUE(contains(errors, " is not a whole number of at least 1.")) << errors[0];
    }
    run.track.turns = 1.0e20;
    EXPECT_TRUE(contains(validate(run), "TURNS = 1e+20 is too large."));
    run.track.turns = 3;
    EXPECT_TRUE(validate(run).empty());

    run.line.closed   = false;
    const auto errors = validate(run);
    ASSERT_EQ(errors.size(), 1u) << joinErrors(errors);
    EXPECT_EQ(errors[0], "TURNS needs a RING; LINE \"L1\" is open.");
}

TEST(ValidateRun, TurnsAndUntilMaxStepsOnTheFirstBeam) {
    RunDescription run         = validRun();
    run.line.closed            = true;
    run.track.turns            = 2;
    run.beams[0].untilMaxSteps = true;
    const auto errors          = validate(run);
    ASSERT_EQ(errors.size(), 1u) << joinErrors(errors);
    EXPECT_EQ(
            errors[0],
            "Beam \"B1\" has both TURNS (from RUN) and UNTILMAXSTEPS; give only one of them.");
}

// EKINSTOP must be an energy above 0 and is refused with UNTILMAXSTEPS on the first beam; it is
// allowed on an open line, on a RING and together with ZSTOP and TURNS.
TEST(ValidateRun, EkinStopIsAnEnergyAboveZero) {
    RunDescription run   = validRun();
    run.track.zStopGiven = true;
    run.track.ekinStop   = 1e8;
    EXPECT_TRUE(validate(run).empty());
    run.line.closed = true;
    run.track.turns = 2;
    EXPECT_TRUE(validate(run).empty());

    for (const double energy : {0.0, -1e6, std::nan(""), HUGE_VAL}) {
        run.track.ekinStop = energy;
        const auto errors  = validate(run);
        ASSERT_EQ(errors.size(), 1u) << energy << ": " << joinErrors(errors);
        EXPECT_TRUE(contains(errors, " GeV is not a number above 0.")) << errors[0];
    }
    run.track.ekinStop = -1e6;
    EXPECT_EQ(validate(run)[0], "EKINSTOP = -0.001 GeV is not a number above 0.");

    run.track.ekinStop   = 1e8;
    run.track.zStopGiven = false;
    run.track.turns.reset();
    run.beams[0].untilMaxSteps = true;
    const auto errors          = validate(run);
    ASSERT_EQ(errors.size(), 1u) << joinErrors(errors);
    EXPECT_EQ(
            errors[0],
            "Beam \"B1\" has both EKINSTOP (from TRACK) and UNTILMAXSTEPS; give only one of them.");
}

// TRACK CLOSEDORBIT needs a RING and refuses a beam that emits during tracking.
TEST(ValidateRun, ClosedOrbitOnARingWithoutEmission) {
    RunDescription run    = validRun();
    run.track.closedOrbit = true;
    run.line.closed       = true;
    EXPECT_TRUE(validate(run).empty());

    run.line.closed = false;
    auto errors     = validate(run);
    ASSERT_EQ(errors.size(), 1u) << joinErrors(errors);
    EXPECT_EQ(errors[0], "CLOSEDORBIT needs a RING; LINE \"L1\" is open.");

    run.line.closed                 = true;
    run.beams[0].sources[0].emitted = true;
    errors                          = validate(run);
    ASSERT_EQ(errors.size(), 1u) << joinErrors(errors);
    EXPECT_EQ(
            errors[0],
            "Beam \"B1\" emits particles during tracking (distribution \"DI\" has EMITTED = "
            "TRUE); CLOSEDORBIT cannot move them onto the closed orbit.");
    run.track.closedOrbit = false;
    EXPECT_TRUE(validate(run).empty());
}

// BEAM MATCH needs its definition, the closed orbit search and particles from sources.
TEST(ValidateRun, MatchNeedsTheClosedOrbitSearch) {
    RunDescription run     = validRun();
    run.track.closedOrbit  = true;
    run.line.closed        = true;
    run.beams[0].matchName = "M1";
    run.beams[0].match     = ObjectDescription{"MATCH", "M1", {}};
    EXPECT_TRUE(validate(run).empty()) << joinErrors(validate(run));

    run.beams[0].match.reset();
    auto errors = validate(run);
    ASSERT_EQ(errors.size(), 1u) << joinErrors(errors);
    EXPECT_EQ(errors[0], "MATCH \"M1\" of beam \"B1\" not found.");

    run.beams[0].match    = ObjectDescription{"MATCH", "M1", {}};
    run.track.closedOrbit = false;
    errors                = validate(run);
    ASSERT_EQ(errors.size(), 1u) << joinErrors(errors);
    EXPECT_EQ(errors[0], "\"MATCH\" on beam \"B1\" needs TRACK, CLOSEDORBIT = TRUE on a RING.");

    // FIELDSOLVER TYPE = KV must have the same current; other solvers do not have one.
    run.track.closedOrbit          = true;
    run.fieldSolver->attributes    = {entry("CURRENT", 100.0)};
    run.beams[0].match->attributes = {entry("CURRENT", 50.0)};
    EXPECT_TRUE(validate(run).empty());
    run.track.fieldSolverType = "KV";
    errors                    = validate(run);
    ASSERT_EQ(errors.size(), 1u) << joinErrors(errors);
    EXPECT_EQ(errors[0], "MATCH \"M1\" has CURRENT = 50 A, but FIELDSOLVER TYPE = KV has 100 A.");
    run.beams[0].match->attributes = {entry("CURRENT", 100.0)};
    EXPECT_TRUE(validate(run).empty());

    // A beam that receives particles only from decays.
    run.track.closedOrbit = true;
    BeamDescription mu    = run.beams[0];
    mu.object.name        = "MU";
    mu.hasExplicitEnergy  = false;
    mu.sources.clear();
    mu.emissionSourceList.clear();
    mu.hasEmissionSources = false;
    run.beams[0].matchName.clear();
    run.beams[0].globalProcesses = {"DECAY"};
    run.beams[0].daughterBeam    = "MU";
    run.beams.push_back(mu);
    run.track.beamNames.push_back("MU");
    EXPECT_TRUE(contains(validate(run), "\"MATCH\" is not allowed on beam \"MU\""))
            << joinErrors(validate(run));
}
