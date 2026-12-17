//
// Tests for buildRunDescription() and the run description text: a full input is parsed with
// --check, so each RUN writes what it would track with and does not track.
//
#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

#include <unistd.h>

#include "AbstractObjects/BeamSequence.h"
#include "AbstractObjects/OpalData.h"
#include "BasicActions/DumpEMFields.h"
#include "Ippl.h"
#include "Lines/Ring.h"
#include "OpalConfigure/Configure.h"
#include "OpalParser/OpalParser.h"
#include "OpalParser/SimpleStatement.h"
#include "OpalParser/StringStream.h"
#include "Track/BuildRunDescription.h"
#include "Track/TrackCmd.h"
#include "Track/TrackRun.h"
#include "Utilities/OpalException.h"
#include "Utilities/ParseError.h"
#include "Utility/Inform.h"

extern Inform* gmsg;

namespace {
    namespace fs = std::filesystem;

    // A beam, a few elements and a line that uses -NAME, N*NAME and a nested LINE.
    const std::string common      = R"(
        OPTION, PSDUMPFREQ = 7, VERSION = 10900;
        REAL KV := 3;
        Q1: QUADRUPOLE, L = 0.1, K1 = 1.5, ELEMEDGE = 0;
        Q2: Q1, K1 = 2.5;
        Q3: QUADRUPOLE, L = 0.1, K1 := KV, ELEMEDGE = 0.8;
        D1: DRIFT, L = 0.5, ELEMEDGE = 0.2;
        SUB: LINE = (D1, Q3);
        L1: LINE = (Q1, SUB, -SUB, 2*Q2);
        DI: DISTRIBUTION, TYPE = GAUSS, SIGMAX = 1e-3, SIGMAY = 1e-3, SIGMAZ = 1e-3;
        ES1: EMISSIONSOURCE, DISTRIBUTION = DI;
        SRC: EMISSIONSOURCELIST = (ES1);
        FS1: FIELDSOLVER, TYPE = NONE, NX = 8, NY = 8, NZ = 8;
        B1: BEAM, PARTICLE = PROTON, PC = 0.1, NALLOC = 10, BCHARGE = 1e-15, SOURCES = SRC;
    )";
    const std::string trackAndRun = R"(
        TRACK, LINE = L1, BEAM = B1, MAXSTEPS = 5, DT = 1e-12, ZSTOP = 1;
        RUN, METHOD = "PARALLEL", FIELDSOLVER = FS1;
        ENDTRACK;
    )";

    class RunDescriptionTest : public ::testing::Test {
    protected:
        void SetUp() override {
            gmsg = new Inform("", output_m, INFORM_ALL_NODES);
            Configure::configure();
            directory_m = fs::temp_directory_path()
                          / ("opalx-run-description-" + std::to_string(::getpid()));
            fs::create_directories(directory_m);
            auto* opal = OpalData::getInstance();
            opal->storeInputFn((directory_m / "test.in").string());
            opal->checkOnly = true;
        }

        void TearDown() override {
            DumpEMFields::clearDumps();
            OpalData::deleteInstance();
            delete gmsg;
            gmsg = nullptr;
            fs::remove_all(directory_m);
        }

        void run(const std::string& text) {
            std::string line = text;
            for (char& c : line) {
                if (c == '\n') c = ' ';
            }
            OpalParser parser;
            parser.run(new StringStream(line));
        }

        /**
         * Parse and execute one statement without its ';'; a ParseError is thrown, not reported
         * (run() aborts). Not for macro definitions, which read the parser's input stream.
         */
        static void parseOne(const std::string& text) {
            SimpleStatement statement("test.in", 1);
            StringStream stream(text);
            for (Token token = stream.readToken(); !token.isEOF(); token = stream.readToken()) {
                statement.append(token);
            }
            statement.start();
            OpalParser parser;
            statement.execute(parser);
        }

        /// Text of the dump the n-th RUN wrote.
        std::string dump(int runIndex) const {
            std::ifstream in(directory_m / ("test_run" + std::to_string(runIndex) + ".txt"));
            std::stringstream buffer;
            buffer << in.rdbuf();
            return buffer.str();
        }

        /// Text of section "[header]" up to the next section.
        static std::string section(const std::string& text, const std::string& header) {
            const auto begin = text.find("[" + header + "]");
            if (begin == std::string::npos) return "";
            const auto end = text.find("\n[", begin + 1);
            return text.substr(begin, end == std::string::npos ? std::string::npos : end - begin);
        }

        fs::path directory_m;
        std::ostringstream output_m;
    };
}  // namespace

TEST_F(RunDescriptionTest, LineOrderFollowsTheTracker) {
    run(common + trackAndRun);
    const std::string text = dump(1);
    ASSERT_FALSE(text.empty());
    // #S Q1 (#S D1 Q3 #E) (#S D1 Q3 #E) Q2 Q2 #E: each LINE brings its own markers, and the
    // reflected -SUB keeps its order but is flagged.
    EXPECT_NE(text.find("elements = 13"), std::string::npos) << section(text, "line L1");
    EXPECT_NE(text.find("[element 1 Q1]"), std::string::npos);
    EXPECT_NE(
            text.find("[element 3 D1]\nelementType = Drift\nreflected = false"), std::string::npos);
    EXPECT_NE(
            text.find("[element 7 D1]\nelementType = Drift\nreflected = true"), std::string::npos);
    EXPECT_NE(text.find("[element 10 Q2]"), std::string::npos);
    EXPECT_NE(text.find("[element 11 Q2]"), std::string::npos);
}

TEST_F(RunDescriptionTest, DerivedElementKeepsKeywordAndOwnValues) {
    run(common + trackAndRun);
    const std::string q2 = section(dump(1), "element 10 Q2");
    EXPECT_NE(q2.find("keyword = QUADRUPOLE"), std::string::npos) << q2;
    EXPECT_NE(q2.find("attr K1 (real, set) = 2.5"), std::string::npos) << q2;
    EXPECT_NE(q2.find("attr L (real, set) = 0.10000000000000001"), std::string::npos) << q2;
}

TEST_F(RunDescriptionTest, RunAndEndTrackNeedAnOpenTrack) {
    run(common);
    EXPECT_THROW(run(R"(RUN, METHOD = "PARALLEL", FIELDSOLVER = FS1;)"), OpalException);
    EXPECT_THROW(run("ENDTRACK;"), OpalException);
    run("TRACK, LINE = L1, BEAM = B1;");
    EXPECT_THROW(run("TRACK, LINE = L1, BEAM = B1;"), OpalException);
    run("ENDTRACK;");
}

TEST_F(RunDescriptionTest, CommandsBetweenTrackAndRun) {
    run(common + "TRACK, LINE = L1, BEAM = B1, MAXSTEPS = 5, DT = 1e-12, ZSTOP = 1; KV = 7;"
        + R"(Q4: QUADRUPOLE, L = 0.1, K1 = 1; RUN, METHOD = "PARALLEL", FIELDSOLVER = FS1;)"
        + "ENDTRACK;");
    EXPECT_NE(section(dump(1), "element 4 Q3").find("attr K1 (real, set) = 7"), std::string::npos);
}

TEST_F(RunDescriptionTest, DeferredValueIsReadAtEachRun) {
    run(common + trackAndRun + "KV = 5;" + trackAndRun);
    EXPECT_NE(section(dump(1), "element 4 Q3").find("attr K1 (real, set) = 3"), std::string::npos);
    EXPECT_NE(section(dump(2), "element 4 Q3").find("attr K1 (real, set) = 5"), std::string::npos);
    EXPECT_NE(section(dump(2), "element 8 Q3").find("attr K1 (real, set) = 5"), std::string::npos);
}

TEST_F(RunDescriptionTest, OptionsTrackAndBeam) {
    run(common + trackAndRun);
    const std::string text = dump(1);
    EXPECT_NE(section(text, "options").find("psDumpFreq = 7"), std::string::npos);
    const std::string track = section(text, "track");
    EXPECT_NE(track.find("beams = B1"), std::string::npos) << track;
    EXPECT_NE(track.find("maxSteps = 5"), std::string::npos) << track;
    EXPECT_NE(track.find("dT = 1.0000000000000002e-12"), std::string::npos) << track;
    const std::string beam = section(text, "beam B1");
    EXPECT_NE(beam.find("keyword = BEAM"), std::string::npos) << beam;
    EXPECT_NE(beam.find("reference.momentum = 99999999.99999998"), std::string::npos) << beam;
}

// OPTION C0PSDUMPFREQ reaches the frozen options; -1, the default, keeps container 0 in every dump.
TEST_F(RunDescriptionTest, FirstContainerDumpFrequency) {
    run(common + trackAndRun + "OPTION, C0PSDUMPFREQ = 3;" + trackAndRun
        + "OPTION, C0PSDUMPFREQ = -1;");
    EXPECT_NE(section(dump(1), "options").find("c0PsDumpFreq = -1\n"), std::string::npos);
    EXPECT_NE(section(dump(2), "options").find("c0PsDumpFreq = 3\n"), std::string::npos);
}

// OPTION SCFIELDDUMPSTEPS reaches the frozen options; -1, the default, writes no such dump.
TEST_F(RunDescriptionTest, SelfFieldDumpSteps) {
    run(common + trackAndRun + "OPTION, SCFIELDDUMPSTEPS = 4;" + trackAndRun
        + "OPTION, SCFIELDDUMPSTEPS = -1;");
    EXPECT_NE(section(dump(1), "options").find("scFieldDumpSteps = -1\n"), std::string::npos);
    EXPECT_NE(section(dump(2), "options").find("scFieldDumpSteps = 4\n"), std::string::npos);
}

TEST_F(RunDescriptionTest, TimeIntegratorOfTheTrack) {
    run(common + trackAndRun + R"(
        TRACK, LINE = L1, BEAM = B1, TIMEINTEGRATOR = "BORIS-PRESTEP";
        RUN, METHOD = "PARALLEL", FIELDSOLVER = FS1;
        ENDTRACK;
    )");
    const std::string first = section(dump(1), "track"), second = section(dump(2), "track");
    EXPECT_NE(first.find("timeIntegrator = BORIS\n"), std::string::npos) << first;
    EXPECT_NE(second.find("timeIntegrator = BORIS-PRESTEP\n"), std::string::npos) << second;

    // Names other than BORIS, BORIS-PRESTEP and RK4 are refused when the value is parsed.
    TrackCmd track;
    Statement::TokenList value{Token("test.in", 1, Token::IS_STRING, "MTS")};
    SimpleStatement statement("TRACK", value);
    EXPECT_THROW(track.findAttribute("TIMEINTEGRATOR")->parse(statement, true), ParseError);
}

// FIELDSOLVER DISABLEOUTSIDEBB is written with the other attributes of the field solver.
TEST_F(RunDescriptionTest, FieldSolverDisableOutside) {
    // DISABLEOUTSIDEBB needs a BEAMBEAM in the line, which needs TYPE = OPEN with a BINNING.
    run(common + trackAndRun + R"(
        IP: BEAMBEAM, L = 0.01, ELEMEDGE = 0.1;
        L2: LINE = (IP);
        BN: BINNING, MAXBINS = 1;
        FS2: FIELDSOLVER, TYPE = OPEN, BINS = "BN", NX = 8, NY = 8, NZ = 8,
             DISABLEOUTSIDEBB = TRUE;
        TRACK, LINE = L2, BEAM = B1, MAXSTEPS = 5, DT = 1e-12, ZSTOP = 1;
        RUN, METHOD = "PARALLEL", FIELDSOLVER = FS2;
        ENDTRACK;
    )");
    const std::string first  = section(dump(1), "fieldsolver FS1");
    const std::string second = section(dump(2), "fieldsolver FS2");
    EXPECT_NE(first.find("attr CLOSEDRING (logical, default) = false\n"), std::string::npos)
            << first;
    EXPECT_NE(first.find("attr DISABLEOUTSIDEBB (logical, default) = false\n"), std::string::npos)
            << first;
    EXPECT_NE(second.find("attr DISABLEOUTSIDEBB (logical, set) = true\n"), std::string::npos)
            << second;
}

// TRACK EKINSTOP is stored in eV and written only when it is given.
TEST_F(RunDescriptionTest, EkinStopOfTheTrack) {
    run(common + trackAndRun + R"(
        TRACK, LINE = L1, BEAM = B1, MAXSTEPS = 5, DT = 1e-12, ZSTOP = 1, EKINSTOP = 0.25;
        RUN, METHOD = "PARALLEL", FIELDSOLVER = FS1;
        ENDTRACK;
    )");
    const std::string first = section(dump(1), "track"), second = section(dump(2), "track");
    EXPECT_EQ(first.find("ekinStop"), std::string::npos) << first;
    EXPECT_NE(second.find("ekinStop = 250000000\n"), std::string::npos) << second;
}

TEST_F(RunDescriptionTest, FieldDumpsExecutedBeforeTheRun) {
    const std::string fieldDump       = R"(
        DUMPEMFIELDS, FILE_NAME = "fields.dat", X_START = 0, DX = 0.1, X_STEPS = 2, Y_START = 0,
                      DY = 0.1, Y_STEPS = 1, Z_START = -0.5, DZ = 0.25, Z_STEPS = 5, T_START = 0,
                      DT = 1, T_STEPS = 1;
    )";
    const std::string cylindricalDump = R"(
        DUMPEMFIELDS, FILE_NAME = "cyl.dat", COORDINATE_SYSTEM = "CYLINDRICAL", R_START = 1.9,
                      DR = 0.2, R_STEPS = 15, PHI_START = 0, DPHI = 0.5, PHI_STEPS = 4,
                      Y_START = 0, DY = 0.1, Y_STEPS = 1, T_START = 0, DT = 1, T_STEPS = 1,
                      CYL_ORIGIN_X = -2.1314, CYL_ORIGIN_Z = 0.5;
    )";
    run(common + trackAndRun + fieldDump + cylindricalDump + trackAndRun);
    EXPECT_EQ(dump(1).find("[emfielddump"), std::string::npos);
    const std::string text = section(dump(2), "emfielddump 0");
    EXPECT_NE(text.find("fileName = data/fields.dat"), std::string::npos) << text;
    EXPECT_NE(text.find("start = 0, 0, -0.5, 0"), std::string::npos) << text;
    EXPECT_NE(text.find("steps = 2, 1, 5, 1"), std::string::npos) << text;
    EXPECT_EQ(text.find("coordinateSystem"), std::string::npos) << text;
    EXPECT_EQ(text.find("origin"), std::string::npos) << text;

    const std::string cylindrical = section(dump(2), "emfielddump 1");
    EXPECT_NE(
            cylindrical.find(
                    "fileName = data/cyl.dat\ncoordinateSystem = CYLINDRICAL\n"
                    "origin = -2.1314000000000002, 0, 0.5\nstart = 1.8999999999999999, "
                    "0, 0, 0\n"),
            std::string::npos)
            << cylindrical;
    EXPECT_NE(cylindrical.find("steps = 15, 4, 1, 1"), std::string::npos) << cylindrical;
}

TEST_F(RunDescriptionTest, RingIsAClosedLine) {
    run(common + "R1: RING = (D1, Q1);");
    EXPECT_TRUE(opalx::run::describeLine(*BeamSequence::find("R1")).closed);
    EXPECT_FALSE(opalx::run::describeLine(*BeamSequence::find("L1")).closed);

    run("TRACK, LINE = R1, BEAM = B1, MAXSTEPS = 5, DT = 1e-12, ZSTOP = 1;"
        R"(RUN, METHOD = "PARALLEL", FIELDSOLVER = FS1; ENDTRACK;)");
    run(trackAndRun);
    const std::string ring = section(dump(1), "line R1");
    EXPECT_NE(ring.find("elements = 4\nclosed = true\n"), std::string::npos) << ring;
    const std::string line = section(dump(2), "line L1");
    EXPECT_NE(line.find("closed = false\n"), std::string::npos) << line;
}

TEST_F(RunDescriptionTest, RingHoldsNamedElementsOnly) {
    run(common + "LM(X): LINE = (X, D1); R1: RING = (D1, Q1);");
    EXPECT_THROW(parseOne("R: RING = (-D1)"), ParseError);
    EXPECT_THROW(parseOne("R: RING = (2*D1)"), ParseError);
    EXPECT_THROW(parseOne("R: RING = ((D1, Q1))"), ParseError);
    EXPECT_THROW(parseOne("R: RING = (D1, SUB)"), ParseError);
    EXPECT_THROW(parseOne("R: RING = (LM(Q1))"), ParseError);
    EXPECT_THROW(parseOne("L: LINE = (D1, R1)"), ParseError);
    EXPECT_THROW(parseOne("L: LINE = ((D1, R1))"), ParseError);
    // The same members are accepted in a LINE, and named elements in a RING.
    EXPECT_NO_THROW(parseOne("L: LINE = (-D1, 2*D1, (D1, Q1), SUB, LM(Q1))"));
    EXPECT_NO_THROW(parseOne("R: RING = (D1, Q1, D1)"));

    // "RM(X): RING = (X, D1);": a RING has no arguments. parseOne() cannot read a macro
    // definition, so the template is asked directly.
    Ring ring;
    StringStream unused("");
    SimpleStatement statement("test.in", 1);
    EXPECT_THROW(ring.makeTemplate("RM", unused, statement), ParseError);
}

TEST_F(RunDescriptionTest, RunTurnsOnARing) {
    run(common + "R1: RING = (D1, Q1); TRACK, LINE = R1, BEAM = B1, MAXSTEPS = 5, DT = 1e-12;");
    // Parse the attributes of a RUN command and build its run description, without executing it.
    const auto describeRun = [](const std::string& attributes) {
        TrackRun command;
        SimpleStatement statement("test.in", 1);
        StringStream stream(attributes);
        for (Token token = stream.readToken(); !token.isEOF(); token = stream.readToken()) {
            statement.append(token);
        }
        statement.start();
        command.parse(statement);
        return opalx::run::buildRunDescription(command, *TrackCmd::openTrack(), 1);
    };
    const auto withTurns = describeRun(R"(, METHOD = "PARALLEL", FIELDSOLVER = FS1, TURNS = 2)");
    EXPECT_TRUE(withTurns.line.closed);
    EXPECT_EQ(withTurns.track.turns, 2.0);
    EXPECT_FALSE(describeRun(R"(, METHOD = "PARALLEL", FIELDSOLVER = FS1)").track.turns);
    run("ENDTRACK;");
}

TEST_F(RunDescriptionTest, TrimCoilIsAModel) {
    run(common + R"(
        TC1: TRIMCOIL, RMIN = 4.35, RMAX = 4.47, BMAX = 1.4E-3, SLPTC = 600;
        SM0: CYCLOTRONSECTOR, FMAPFN = "bfield.dat", TRIMCOIL = {"TC1"}, X = -2.1314, Z = 0;
        LC: LINE = (SM0);
        TRACK, LINE = LC, BEAM = B1, MAXSTEPS = 5, DT = 1e-12, ZSTOP = 1;
        RUN, METHOD = "PARALLEL", FIELDSOLVER = FS1;
        ENDTRACK;
    )");
    const auto models = opalx::run::describeLine(*BeamSequence::find("LC")).models;
    ASSERT_EQ(models.size(), 1u);
    EXPECT_EQ(models[0].keyword, "TRIMCOIL");
    EXPECT_EQ(models[0].name, "TC1");

    const std::string text  = dump(1);
    const std::string model = section(text, "model TC1");
    EXPECT_NE(model.find("keyword = TRIMCOIL"), std::string::npos) << model;
    EXPECT_NE(
            model.find("attr TYPE (string, default) = \"PSI-BFIELD-MIRRORED\""), std::string::npos)
            << model;
    EXPECT_NE(model.find("attr SLPTC (real, set) = 600"), std::string::npos) << model;
    const std::string sector = section(text, "element 1 SM0");
    EXPECT_NE(sector.find("attr TRIMCOIL (string array, set) = [\"TC1\"]"), std::string::npos)
            << sector;
}

int main(int argc, char** argv) {
    ::testing::InitGoogleTest(&argc, argv);
    ippl::initialize(argc, argv);
    const int result = RUN_ALL_TESTS();
    ippl::finalize();
    return result;
}
