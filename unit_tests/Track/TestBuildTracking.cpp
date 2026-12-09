//
// Test of buildTracking(): a RUN needs only its run description. The input objects are parsed
// and described with buildRunDescription(), then the parsed objects are deleted before the elements
// and the tracking setup are built.
//
#include <gtest/gtest.h>

#include <filesystem>
#include <sstream>
#include <string>
#include <vector>

#include <unistd.h>

#include "AbstractObjects/OpalData.h"
#include "Attributes/Attributes.h"
#include "Ippl.h"
#include "OpalConfigure/Configure.h"
#include "OpalParser/OpalParser.h"
#include "OpalParser/StringStream.h"
#include "PartBunch/PartBunch.h"
#include "Track/BuildElements.h"
#include "Track/BuildRunDescription.h"
#include "Track/BuildTracking.h"
#include "Track/TrackRun.h"
#include "Track/ValidateRun.h"
#include "Utility/Inform.h"

extern Inform* gmsg;

namespace {
    namespace fs = std::filesystem;

    // A drift and a quadrupole, a GAUSS beam of 10 particles and no field solver.
    const std::string definitions = R"(
        OPTION, VERSION = 10900;
        D1: DRIFT, L = 0.5, ELEMEDGE = 0;
        Q1: QUADRUPOLE, L = 0.1, K1 = 1.5, ELEMEDGE = 0.6;
        L1: LINE = (D1, Q1);
        DI: DISTRIBUTION, TYPE = GAUSS, SIGMAX = 1e-3, SIGMAY = 1e-3, SIGMAZ = 1e-3,
            NPARTDIST = 10;
        ES1: EMISSIONSOURCE, DISTRIBUTION = DI;
        SRC: EMISSIONSOURCELIST = (ES1);
        FS1: FIELDSOLVER, TYPE = NONE, NX = 8, NY = 8, NZ = 8;
        B1: BEAM, PARTICLE = PROTON, PC = 0.1, NALLOC = 10, BCHARGE = 1e-15, SOURCES = SRC;
    )";

    class BuildTrackingTest : public ::testing::Test {
    protected:
        void SetUp() override {
            gmsg = new Inform("", output_m, INFORM_ALL_NODES);
            Configure::configure();
            directory_m = fs::temp_directory_path()
                          / ("opalx-build-tracking-" + std::to_string(::getpid()));
            fs::create_directories(directory_m);
            OpalData::getInstance()->storeInputFn((directory_m / "test.in").string());
        }

        void TearDown() override {
            OpalData::deleteInstance();
            delete gmsg;
            gmsg = nullptr;
            fs::remove_all(directory_m);
        }

        /// Parse @p text as an input file.
        static void parse(const std::string& text) {
            std::string line = text;
            for (char& c : line) {
                if (c == '\n') c = ' ';
            }
            OpalParser parser;
            parser.run(new StringStream(line));
        }

        /// TRACK, LINE = L1, BEAM = B1, MAXSTEPS = 5, DT = 1e-12, ZSTOP = 1;
        static opalx::run::TrackDescription defaultTrack() {
            opalx::run::TrackDescription track;
            track.line       = "L1";
            track.beamNames  = {"B1"};
            track.dT         = {1e-12};
            track.maxSteps   = {5};
            track.zStop      = {1.0};
            track.zStopGiven = true;
            return track;
        }

        /**
         * Describe a RUN of @p track with field solver FS1, as RUN would:
         * RUN, METHOD = "PARALLEL", FIELDSOLVER = FS1;
         */
        static opalx::run::RunDescription describeRun(
                const opalx::run::TrackDescription& track = defaultTrack()) {
            TrackRun runCommand;
            Attributes::setPredefinedString(*runCommand.findAttribute("METHOD"), "PARALLEL");
            Attributes::setString(*runCommand.findAttribute("FIELDSOLVER"), "FS1");
            return opalx::run::buildRunDescription(runCommand, track, 1);
        }

        fs::path directory_m;
        std::ostringstream output_m;
    };
}  // namespace

TEST_F(BuildTrackingTest, RunNeedsOnlyTheDescription) {
    parse(definitions);
    const opalx::run::RunDescription description = describeRun();
    ASSERT_TRUE(opalx::run::validate(description).empty());

    // Delete every parsed object; only the run description is left.
    OpalData::deleteInstance();
    OpalData::getInstance()->storeInputFn((directory_m / "test.in").string());
    ASSERT_EQ(OpalData::getInstance()->find("B1"), nullptr);
    ASSERT_EQ(OpalData::getInstance()->find("L1"), nullptr);

    std::vector<std::string> errors;
    std::vector<std::shared_ptr<ElementBase>> elements =
            opalx::run::buildElements(description.line, description.context.p0, errors);
    ASSERT_TRUE(errors.empty());
    opalx::run::RunObjects objects;
    TrackingSetup setup = opalx::run::buildTracking(description, std::move(elements), objects);

    // #S D1 Q1 #E were built; the beamline holds D1 and Q1, markers are not tracked.
    EXPECT_EQ(setup.beamline.getElements().size(), 2u);
    EXPECT_EQ(setup.dt, std::vector<double>{1e-12});
    EXPECT_EQ(setup.maxSteps, std::vector<unsigned long long>{5});
    EXPECT_EQ(setup.sStop, std::vector<double>{1.0});
    ASSERT_NE(setup.bunch, nullptr);
    EXPECT_EQ(setup.bunch->getParticleContainer()->getTotalNum(), 10u);
}

// With NPARTDIST = 0 the GAUSS beam samples no particles, so the first container is empty at the
// start. The bunch must still get the DT of the TRACK (1e-12 s), not a placeholder such as
// 0.5 / NZ = 0.0625.
TEST_F(BuildTrackingTest, EmptyFirstBeam_GetsFirstDT) {
    std::string emptyBeam = definitions;
    emptyBeam.replace(emptyBeam.find("NPARTDIST = 10"), 14, "NPARTDIST = 0");
    parse(emptyBeam);
    const opalx::run::RunDescription description = describeRun();
    ASSERT_TRUE(opalx::run::validate(description).empty());

    std::vector<std::string> errors;
    std::vector<std::shared_ptr<ElementBase>> elements =
            opalx::run::buildElements(description.line, description.context.p0, errors);
    ASSERT_TRUE(errors.empty());
    opalx::run::RunObjects objects;
    TrackingSetup setup = opalx::run::buildTracking(description, std::move(elements), objects);

    ASSERT_NE(setup.bunch, nullptr);
    ASSERT_EQ(setup.bunch->getParticleContainer()->getTotalNum(), 0u);
    EXPECT_EQ(setup.bunch->getdT(), 1e-12);
}

// ZSTART = 1.5 m lies in the second DT segment (ZSTOP = {1, 2} m), so the bunch starts with its
// DT, 2e-12 s. The search for the segment used to stop one segment early and give 1e-12 s.
TEST_F(BuildTrackingTest, StartBetweenTwoZStops_GetsDTOfItsSegment) {
    parse(definitions);
    opalx::run::TrackDescription track = defaultTrack();
    track.dT                           = {1e-12, 2e-12};
    track.maxSteps                     = {5, 5};
    track.zStop                        = {1.0, 2.0};
    track.zStart                       = 1.5;

    const opalx::run::RunDescription description = describeRun(track);
    ASSERT_TRUE(opalx::run::validate(description).empty());

    std::vector<std::string> errors;
    std::vector<std::shared_ptr<ElementBase>> elements =
            opalx::run::buildElements(description.line, description.context.p0, errors);
    ASSERT_TRUE(errors.empty());
    opalx::run::RunObjects objects;
    TrackingSetup setup = opalx::run::buildTracking(description, std::move(elements), objects);

    ASSERT_NE(setup.bunch, nullptr);
    ASSERT_GT(setup.bunch->getParticleContainer()->getTotalNum(), 0u);
    EXPECT_EQ(setup.sStart, 1.5);
    EXPECT_EQ(setup.bunch->getdT(), 2e-12);
}

TEST_F(BuildTrackingTest, TimeIntegratorComesFromTheTrack) {
    parse(definitions);
    opalx::run::TrackDescription track = defaultTrack();
    EXPECT_EQ(track.timeIntegrator, "BORIS");
    track.timeIntegrator                         = "BORIS-PRESTEP";
    const opalx::run::RunDescription description = describeRun(track);
    ASSERT_TRUE(opalx::run::validate(description).empty());

    std::vector<std::string> errors;
    std::vector<std::shared_ptr<ElementBase>> elements =
            opalx::run::buildElements(description.line, description.context.p0, errors);
    ASSERT_TRUE(errors.empty());
    opalx::run::RunObjects objects;
    TrackingSetup setup = opalx::run::buildTracking(description, std::move(elements), objects);
    EXPECT_EQ(setup.timeIntegrator, "BORIS-PRESTEP");
}

// TRACK EKINSTOP reaches the stop of the first beam, in eV, next to its ZSTOP.
TEST_F(BuildTrackingTest, EkinStopReachesTheFirstBeam) {
    parse(definitions);
    opalx::run::TrackDescription track           = defaultTrack();
    track.ekinStop                               = 2.5e8;
    const opalx::run::RunDescription description = describeRun(track);
    ASSERT_TRUE(opalx::run::validate(description).empty());

    std::vector<std::string> errors;
    std::vector<std::shared_ptr<ElementBase>> elements =
            opalx::run::buildElements(description.line, description.context.p0, errors);
    ASSERT_TRUE(errors.empty());
    opalx::run::RunObjects objects;
    TrackingSetup setup = opalx::run::buildTracking(description, std::move(elements), objects);
    ASSERT_EQ(setup.beamStops.size(), 1u);
    EXPECT_EQ(setup.beamStops[0].ekinStop, 2.5e8);
    EXPECT_EQ(setup.beamStops[0].zStop, 1.0);
}

int main(int argc, char** argv) {
    ::testing::InitGoogleTest(&argc, argv);
    ippl::initialize(argc, argv);
    const int result = RUN_ALL_TESTS();
    ippl::finalize();
    return result;
}
