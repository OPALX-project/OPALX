#include <sys/stat.h>
#include <filesystem>
#include <fstream>
#include <limits>
#include <vector>
#include "../TemporaryDirectory.h"
#include "AbsBeamline/EndFieldModel/AsymmetricEnge.h"
#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbsBeamline/EndFieldModel/Tanh.h"
#include "AbsBeamline/ScalingFFAMagnet.h"
#include "AbstractObjects/OpalData.h"
#include "Attributes/Attributes.h"
#include "BeamlineCore/MultipoleRep.h"
#include "BeamlineCore/RBendRep.h"
#include "BeamlineCore/SBendRep.h"
#include "Distribution/Distribution.h"
#include "Ippl.h"
#include "Lines/EmissionSourceList.h"
#include "Lines/Ring.h"
#include "OpalConfigure/Configure.h"
#include "OpalParser/FileStream.h"
#include "OpalParser/OpalParser.h"
#include "OpalParser/SimpleStatement.h"
#include "OpalParser/StringStream.h"
#include "Physics/Physics.h"
#include "Structure/Beam.h"
#include "Track/CofCmd.h"
#include "Track/MatchCmd.h"
#include "Track/MatchedSource.h"
#include "Track/TrackCmd.h"
#include "Utilities/ResultJson.h"
#include "Utility/Inform.h"
#include "gtest/gtest.h"

extern Inform* gmsg;

namespace {
    std::string read(const std::filesystem::path& path) {
        std::ifstream input(path);
        return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    }
    // Share filesystem setup errors before entering collective command execution.
    template <class Action>
    void onRoot(Action action) {
        int rank = 0;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        std::string error;
        if (rank == 0) {
            try {
                action();
            } catch (const std::exception& exception) {
                error = exception.what();
            }
        }
        int size = static_cast<int>(error.size());
        MPI_Bcast(&size, 1, MPI_INT, 0, MPI_COMM_WORLD);
        error.resize(size);
        MPI_Bcast(error.data(), size, MPI_CHAR, 0, MPI_COMM_WORLD);
        if (!error.empty()) throw std::runtime_error(error);
    }
    void write(const std::filesystem::path& path, const std::string& text) {
        std::ofstream output;
        output.exceptions(std::ios::failbit | std::ios::badbit);
        output.open(path);
        output << text;
        output.close();
    }
    // OpalException is not a std::exception; preserve its diagnostic in GTest's
    // successful-execution assertions instead of reporting only "it throws".
    void executeCommand(Action& command) {
        try {
            command.execute();
        } catch (const OpalException& error) {
            throw std::runtime_error(error.where() + ": " + error.what());
        }
    }
    class MatchCommandTest : public ::testing::Test {
    protected:
        static void SetUpTestSuite() {
            int argc    = 0;
            char** argv = nullptr;
            ippl::initialize(argc, argv);
            gmsg = new Inform(nullptr, -1);
        }
        static void TearDownTestSuite() {
            // Match Main.cpp: Configure registers Kokkos-backed field models.
            endfieldmodel::EndFieldModelManager::clearEFMManager();
            delete gmsg;
            gmsg = nullptr;
            ippl::finalize();
        }
        void SetUp() override { Configure::configure(); }
        void TearDown() override { OpalData::deleteInstance(); }
    };
    class NativeRing : public Ring {
    public:
        FlaggedBeamline* line() { return fetchLine(); }
    };
    FlaggedBeamline* ringLine(Ring& ring) {
        return dynamic_cast<FlaggedBeamline*>(static_cast<BeamSequence&>(ring).fetchLine());
    }
    // OpalData owns the commands/elements. Each test gets an independent setup;
    // the fixture never shares mutable parser state across test cases.
    struct NativeKvCommands {
        Beam* beam;
        Ring* ring;
        CofCmd* cof;
        MatchCmd* match;
        explicit NativeKvCommands(bool solveCof = true) {
            // Three combined-function sector bends form a closed, uniformly focused
            // ring. The full DBA/NS/current convergence study lives in
            // TestDbaKvSpaceCharge; this smaller lattice tests real COF/MATCH command
            // ownership, failures, numeric broadcasts and atomic output lifecycles.
            constexpr double scale = .25;
            auto* data             = OpalData::getInstance();
            beam                   = dynamic_cast<Beam*>(data->find("BEAM"))->clone("KV_BEAM");
            data->define(beam);
            Attributes::setPredefinedString(*beam->findAttribute("PARTICLE"), "ELECTRON");
            Attributes::setReal(*beam->findAttribute("CHARGE"), -1);
            Attributes::setReal(*beam->findAttribute("PC"), .2505104781131461);
            Attributes::setReal(*beam->findAttribute("NALLOC"), 1);
            beam->execute();
            ring = dynamic_cast<Ring*>(data->find("RING"))->clone("KV_RING");
            data->define(ring);
            using V = Vector_t<double, 3>;
            V position(0);
            double angle            = 0;
            constexpr double radius = 2 * scale, fieldIndex = .2;
            const double turn     = 2 * Physics::pi / 3;
            const double rigidity = beam->getReference().getP() / Physics::c;
            for (unsigned cell = 0; cell < 3; ++cell) {
                const CoordinateSystemTrafo pose(
                        position, Quaternion(std::cos(angle / 2), 0, std::sin(angle / 2), 0));
                auto bend           = std::make_shared<SBendRep>("C" + std::to_string(cell));
                bend->getGeometry() = Geometry::makeSBend(radius * turn, 1 / radius);
                bend->setFullGap(0);
                bend->setFringeIntegral(0);
                bend->setFieldComponents(
                        {rigidity / radius, -rigidity * fieldIndex / (radius * radius)}, {});
                bend->setAperture(ApertureType::RECTANGULAR, {scale * .05, scale * .05, 1});
                bend->setCSTrafoGlobal2Local(pose);
                bend->fixPosition();
                ringLine(*ring)->push_back(FlaggedElmPtr(ElmPtr(bend)));
                position += pose.rotateFrom(
                        V(radius * (std::cos(turn) - 1), 0, radius * std::sin(turn)));
                angle += turn;
            }
            cof = dynamic_cast<CofCmd*>(data->find("COF"))->clone("KV_ORBIT");
            data->define(cof);
            Attributes::setString(*cof->findAttribute("LINE"), "KV_RING");
            Attributes::setString(*cof->findAttribute("BEAM"), "KV_BEAM");
            Attributes::setReal(*cof->findAttribute("DT"), 1.25e-11);
            Attributes::setReal(*cof->findAttribute("MAXPATH"), scale * 35);
            Attributes::setPredefinedString(*cof->findAttribute("TIMEINTEGRATOR"), "DOP853");
            Attributes::setRealArray(
                    *cof->findAttribute("SECTION"),
                    {radius * (std::cos(Physics::pi / 3) - 1), 0,
                     radius * std::sin(Physics::pi / 3), -Physics::pi / 3, 0, 0});
            Attributes::setRealArray(
                    *cof->findAttribute("FDSTEP"),
                    {scale * 3e-5, .014707103299124946, scale * 3e-5, .014707103299124946});
            Attributes::setRealArray(
                    *cof->findAttribute("SCALES"),
                    {scale, 490.23677597553325, scale, 490.23677597553325});
            if (solveCof) cof->execute();
            match = dynamic_cast<MatchCmd*>(data->find("MATCH"))->clone("KV_MATCH");
            data->define(match);
            Attributes::setString(*match->findAttribute("ORBIT"), "KV_ORBIT");
            Attributes::setPredefinedString(*match->findAttribute("SPACECHARGE"), "KV");
            Attributes::setReal(*match->findAttribute("CURRENT"), 1000);
            Attributes::setRealArray(
                    *match->findAttribute("EMITTANCES_N"), {scale * 2e-6, scale * 7e-6});
            Attributes::setRealArray(
                    *match->findAttribute("FDSTEP"),
                    {scale * 1e-3, 1e-3, scale * 1e-3, 1e-3, scale * 1e-3, 1e-3});
            Attributes::setReal(*match->findAttribute("NS"), 8);
        }
    };
}  // namespace

TEST_F(MatchCommandTest, RegistrationAttributesAndUnexecutedClones) {
    auto* data  = OpalData::getInstance();
    auto* model = dynamic_cast<MatchCmd*>(data->find("MATCH"));
    ASSERT_NE(model, nullptr);
    for (const char* name : {"ORBIT", "MODEEMITTANCES_N", "OUTPUT"})
        EXPECT_NE(model->findAttribute(name), nullptr) << name;
    EXPECT_TRUE(model->findAttribute("OUTPUT")->defaultUsed());
    EXPECT_TRUE(Attributes::getString(*model->findAttribute("OUTPUT")).empty());
    EXPECT_TRUE(Attributes::getRealArray(*model->findAttribute("MODEEMITTANCES_N")).empty());
    auto* first = model->clone("M1");
    data->define(first);
    Attributes::setString(*first->findAttribute("ORBIT"), "UNSOLVED");
    Attributes::setRealArray(*first->findAttribute("MODEEMITTANCES_N"), {2e-6, 7e-6});
    auto* copy = first->clone("M2");
    data->define(copy);
    Attributes::setRealArray(*copy->findAttribute("MODEEMITTANCES_N"), {3e-6, 8e-6});
    EXPECT_EQ(
            Attributes::getRealArray(*first->findAttribute("MODEEMITTANCES_N")),
            (std::vector<double>{2e-6, 7e-6}));
    EXPECT_THROW(MatchCmd::findResult("MATCH"), OpalException);
    EXPECT_THROW(MatchCmd::findResult("M1"), OpalException);
    EXPECT_THROW(MatchCmd::findResult("M2"), OpalException);
    auto* cof = dynamic_cast<CofCmd*>(data->find("COF"));
    ASSERT_NE(cof, nullptr);
    data->define(cof->clone("UNSOLVED"));
    EXPECT_THROW(CofCmd::findOptics("UNSOLVED"), OpalException);
    EXPECT_THROW(first->execute(), OpalException);
    EXPECT_THROW(MatchCmd::findResult("M1"), OpalException);
    EXPECT_THROW(MatchCmd::findResult("M2"), OpalException);
}

TEST_F(MatchCommandTest, RejectsMissingWrongTypeAndUnexecutedNamedResults) {
    auto* data  = OpalData::getInstance();
    auto* model = dynamic_cast<MatchCmd*>(data->find("MATCH"));
    ASSERT_NE(model, nullptr);
    auto* command = model->clone("CANDIDATE");
    data->define(command);
    Attributes::setRealArray(*command->findAttribute("MODEEMITTANCES_N"), {2e-6, 7e-6});
    for (const char* name : {"MISSING", "COF", "MATCH", "CANDIDATE"}) {
        Attributes::setString(*command->findAttribute("ORBIT"), name);
        EXPECT_THROW(command->execute(), OpalException) << name;
        EXPECT_THROW(CofCmd::findOptics(name), OpalException) << name;
        EXPECT_THROW(MatchCmd::findResult(name), OpalException) << name;
        EXPECT_THROW(MatchCmd::findResult("CANDIDATE"), OpalException);
    }
}

TEST_F(MatchCommandTest, JsonEscapingAndFiniteNumbers) {
    opalx::report::ResultJsonWriter json;
    json.object(nullptr, [&] {
        json.text("quote", "a\"b\\c\n");
        json.number("value", .12345678901234567);
    });
    EXPECT_NE(json.str().find("a\\\"b\\\\c\\u000a"), std::string::npos);
    EXPECT_NE(json.str().find("0.12345678901234566"), std::string::npos);
    EXPECT_THROW(json.number("bad", std::numeric_limits<double>::infinity()), OpalException);
}

TEST_F(MatchCommandTest, AtomicReplacementAndFailureKeepPreviousFile) {
    // Independent C++ filesystem fixture on each rank; no OPAL input or ray solve.
    std::string pattern = (std::filesystem::temp_directory_path() / "opalx-match-XXXXXX").string();
    const auto created  = ::mkdtemp(pattern.data());
    ASSERT_NE(created, nullptr);
    const std::filesystem::path directory(created), target = directory / "old.json";
    struct Cleanup {
        std::filesystem::path path;
        ~Cleanup() {
            std::error_code ignored;
            std::filesystem::remove_all(path, ignored);
        }
    } cleanup{directory};
    const auto probe = directory / "creation-mode";
    write(probe, "probe");
    struct stat normal{}, published{};
    ASSERT_EQ(::stat(probe.c_str(), &normal), 0);
    opalx::report::writeResult("TEST", target.string(), "old");
    ASSERT_EQ(::stat(target.c_str(), &published), 0);
    EXPECT_EQ(published.st_mode & 0777, normal.st_mode & 0777);
    EXPECT_EQ(published.st_gid, normal.st_gid);
    std::filesystem::permissions(
            target, std::filesystem::perms::owner_read | std::filesystem::perms::group_read);
    opalx::report::writeResult("TEST", target.string(), "new");
    EXPECT_EQ(read(target), "new");
    ASSERT_EQ(::stat(target.c_str(), &published), 0);
    EXPECT_EQ(published.st_mode & 0777, 0440);
    EXPECT_EQ(published.st_gid, normal.st_gid);
    EXPECT_THROW(
            opalx::report::writeResult("TEST", (target / "impossible").string(), "lost"),
            OpalException);
    EXPECT_EQ(read(target), "new");
    EXPECT_THROW(opalx::report::writeResult("TEST", directory.string(), "lost"), OpalException);
    const auto longName = directory / std::string(250, 'x');
    EXPECT_NO_THROW(opalx::report::writeResult("MATCH", longName.string(), "long name"));
    EXPECT_EQ(read(longName), "long name");
    for (const auto& entry : std::filesystem::directory_iterator(directory))
        EXPECT_TRUE(entry.path() == target || entry.path() == probe || entry.path() == longName);
}

TEST_F(MatchCommandTest, CofOutputProtectsInputAliasesBeforeTracking) {
    namespace fs = std::filesystem;
    opalx::test::TemporaryDirectory directory;
    const auto path = directory.create("cof-input-protection", MPI_COMM_WORLD);
    const auto main = path / "main.in", called = path / "called.in";
    const auto symbolic = path / "symbolic.in", hard = path / "hard.in";
    onRoot([&] {
        write(main, "main input\n");
        write(called, "completed CALL input\n");
        fs::create_symlink(called, symbolic);
        fs::create_hard_link(called, hard);
    });
    auto* data = OpalData::getInstance();
    data->storeInputFn(main.string());
    {
        // Opening and closing a CALL file must leave it in the input history.
        FileStream stream(called.string());
    }
    EXPECT_EQ(data->getInputFiles(), (std::vector<std::string>{fs::canonical(called).string()}));
    const NativeKvCommands commands(false);
    for (const auto& output : {main, path / "." / "main.in", called, symbolic, hard}) {
        Attributes::setString(*commands.cof->findAttribute("OUTPUT"), output.string());
        try {
            commands.cof->execute();
            ADD_FAILURE() << "COF accepted an input alias: " << output;
        } catch (const OpalException& error) {
            EXPECT_NE(
                    std::string(error.what()).find("COF OUTPUT resolves to an input file"),
                    std::string::npos);
        }
        EXPECT_THROW(CofCmd::findOptics("KV_ORBIT"), OpalException);
        EXPECT_EQ(read(main), "main input\n");
        EXPECT_EQ(read(called), "completed CALL input\n");
    }
    MPI_Barrier(MPI_COMM_WORLD);
}

TEST_F(MatchCommandTest, MatchOutputProtectsMainAndCompletedCallInputAliases) {
    namespace fs = std::filesystem;
    const NativeKvCommands commands;
    opalx::test::TemporaryDirectory directory;
    const auto path = directory.create("match-input-protection", MPI_COMM_WORLD);
    const auto main = path / "main.in", called = path / "called.in";
    const auto symbolic = path / "symbolic.in", hard = path / "hard.in";
    onRoot([&] {
        write(main, "main input\n");
        write(called, "completed CALL input\n");
        fs::create_symlink(called, symbolic);
        fs::create_hard_link(called, hard);
    });
    OpalData::getInstance()->storeInputFn(main.string());
    {
        FileStream stream(called.string());
    }
    for (const auto& output : {main, path / "." / "main.in", called, symbolic, hard}) {
        Attributes::setString(*commands.match->findAttribute("OUTPUT"), output.string());
        try {
            commands.match->execute();
            ADD_FAILURE() << "MATCH accepted an input alias: " << output;
        } catch (const OpalException& error) {
            EXPECT_NE(
                    std::string(error.what()).find("MATCH OUTPUT resolves to an input file"),
                    std::string::npos);
        }
        EXPECT_THROW(MatchCmd::findResult("KV_MATCH"), OpalException);
        EXPECT_EQ(read(main), "main input\n");
        EXPECT_EQ(read(called), "completed CALL input\n");
    }
    // The writer also enforces the guard independently of the command's early check.
    EXPECT_THROW(opalx::report::writeResult("MATCH", hard.string(), "lost"), OpalException);
    EXPECT_EQ(read(called), "completed CALL input\n");
    MPI_Barrier(MPI_COMM_WORLD);
}

TEST_F(MatchCommandTest, MomentsAllowsForwardNamesAndOverwritesAllCorrelationInputs) {
    auto* model = dynamic_cast<Distribution*>(OpalData::getInstance()->find("DISTRIBUTION"));
    ASSERT_NE(model, nullptr);
    std::unique_ptr<Distribution> distribution(model->clone("SHAPE"));
    auto* attribute = distribution->findAttribute("MOMENTS");
    ASSERT_NE(attribute, nullptr);
    StringStream stream("future_match");
    SimpleStatement statement("TestMatchCmd", 1);
    for (Token token = stream.readToken(); !token.isEOF(); token = stream.readToken())
        statement.append(token);
    statement.start();
    EXPECT_NO_THROW(attribute->parse(statement, true));
    EXPECT_EQ(distribution->getMomentsName(), "FUTURE_MATCH");
    EXPECT_EQ(OpalData::getInstance()->find("FUTURE_MATCH"), nullptr);
    Attributes::setPredefinedString(*distribution->findAttribute("TYPE"), "MULTIVARIATEGAUSS");
    Attributes::setReal(*distribution->findAttribute("NPARTDIST"), 256);
    Attributes::setReal(*distribution->findAttribute("SIGMAZ"), .001);
    Attributes::setReal(*distribution->findAttribute("SIGMAPZ"), .002);
    Attributes::setRealArray(
            *distribution->findAttribute("CORR"),
            {99.});  // Ignored, not a malformed active covariance.
    Attributes::setReal(*distribution->findAttribute("CORRX"), 99.);
    EXPECT_NO_THROW(distribution->execute());
    EXPECT_EQ(distribution->getNumParticles(), 256u);
    EXPECT_DOUBLE_EQ(distribution->getSigmaR()[2], .001);
    EXPECT_DOUBLE_EQ(distribution->getSigmaP()[2], .002);
    Attributes::setReal(*distribution->findAttribute("NPARTDIST"), 256.5);
    EXPECT_THROW(distribution->execute(), OpalException);
    Attributes::setReal(*distribution->findAttribute("NPARTDIST"), 256);
    Attributes::setReal(*distribution->findAttribute("SIGMAZ"), 0);
    EXPECT_THROW(distribution->execute(), OpalException);
    Attributes::setReal(*distribution->findAttribute("SIGMAZ"), .001);
    Attributes::setReal(*distribution->findAttribute("SIGMAPZ"), 0);
    EXPECT_THROW(distribution->execute(), OpalException);
    Attributes::setReal(*distribution->findAttribute("SIGMAPZ"), .002);
    Attributes::setBool(*distribution->findAttribute("EMITTED"), true);
    EXPECT_THROW(distribution->execute(), OpalException);
    Attributes::setBool(*distribution->findAttribute("EMITTED"), false);
    Attributes::setReal(*distribution->findAttribute("NPARTDIST"), 0);
    EXPECT_THROW(distribution->execute(), OpalException);
    Attributes::setReal(*distribution->findAttribute("NPARTDIST"), 256);
    Attributes::setPredefinedString(*distribution->findAttribute("TYPE"), "GAUSS");
    EXPECT_THROW(distribution->execute(), OpalException);
}

TEST_F(MatchCommandTest, MomentsSourceRejectsDelayedEmissionOffsetsAndImagePlanes) {
    auto* model = dynamic_cast<EmissionSource*>(OpalData::getInstance()->find("EMISSIONSOURCE"));
    ASSERT_NE(model, nullptr);
    std::unique_ptr<EmissionSource> source(model->clone("S"));
    EXPECT_NO_THROW(validateMatchedSource(*source));
    for (const char* name : {"T0", "EKIN", "R0X", "R0Y", "R0Z", "P0X", "P0Y", "P0Z"}) {
        Attributes::setReal(*source->findAttribute(name), 1.);
        EXPECT_THROW(validateMatchedSource(*source), OpalException) << name;
        Attributes::setReal(*source->findAttribute(name), 0.);
    }
    Attributes::setPredefinedString(*source->findAttribute("EMISSIONMODEL"), "ASTRA");
    EXPECT_THROW(validateMatchedSource(*source), OpalException);
    Attributes::setPredefinedString(*source->findAttribute("EMISSIONMODEL"), "NONE");
    for (const char* name : {"ZEROFACE_R0Z", "SHIFTED_GREENS_FUNCTION"}) {
        Attributes::setBool(*source->findAttribute(name), true);
        EXPECT_THROW(validateMatchedSource(*source), OpalException);
        Attributes::setBool(*source->findAttribute(name), false);
    }
}

TEST_F(MatchCommandTest, CoastingKvPreservesRetainedCofSnapshot) {
    try {
        opalx::test::TemporaryDirectory directory;
        const auto path   = directory.create("cof-replace-output", MPI_COMM_WORLD);
        const auto output = path / "orbit.json";
        onRoot([&] {
            write(output, "previous result\n");
            std::filesystem::permissions(
                    output, std::filesystem::perms::owner_read | std::filesystem::perms::owner_write
                                    | std::filesystem::perms::group_read);
        });
        struct stat previous{};
        ASSERT_EQ(::stat(output.c_str(), &previous), 0);
        const NativeKvCommands commands(false);
        Attributes::setString(*commands.cof->findAttribute("OUTPUT"), output.string());
        ASSERT_NO_THROW(executeCommand(*commands.cof));
        struct stat replaced{};
        ASSERT_EQ(::stat(output.c_str(), &replaced), 0);
        EXPECT_EQ(replaced.st_mode & 0777, previous.st_mode & 0777);
        EXPECT_EQ(replaced.st_gid, previous.st_gid);
        EXPECT_EQ(read(output), CofCmd::findOptics("KV_ORBIT").launch.json);
        auto* beam  = commands.beam;
        auto* ring  = commands.ring;
        auto* match = commands.match;
        Attributes::setString(*match->findAttribute("OUTPUT"), output.string());
        ASSERT_NO_THROW(executeCommand(*match));
        const auto first = MatchCmd::findResult("KV_MATCH");
        struct stat matched{};
        ASSERT_EQ(::stat(output.c_str(), &matched), 0);
        EXPECT_EQ(matched.st_mode & 0777, previous.st_mode & 0777);
        EXPECT_EQ(matched.st_gid, previous.st_gid);
        EXPECT_EQ(read(output), first.json);
        ASSERT_TRUE(first.kv);
        EXPECT_GT(first.kv->iterations, 1u);
        EXPECT_LE(first.transverse.periodicResidual, 1e-8);
        // Independent uniform-channel KV equilibrium:
        // k_i*X_i - eps_i^2/X_i^3 - K/[2*(X+Y)] = 0,
        // Q_i = radius*sqrt(k_i - K/[2*X_i*(X+Y)]),
        // with k_x=(1-n)/radius^2, k_y=n/radius^2 and n=.2.
        // Positive-imaginary phases fold Q_x=.8618027654, Q_y=.4225575043.
        EXPECT_NEAR(first.transverse.tunes[0], .13819723459564726, 2e-4);
        EXPECT_NEAR(first.transverse.tunes[1], .4225575043340164, 2e-4);
        EXPECT_NE(first.json.find("coasting_kv"), std::string::npos);
        double low = 0, high = 0;
        MPI_Allreduce(
                &first.transverse.covariance[0][0], &low, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        MPI_Allreduce(
                &first.transverse.covariance[0][0], &high, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        EXPECT_DOUBLE_EQ(low, high);
        // Mutate both the parser lattice and BEAM after COF. The retained prepared
        // occurrences/species must remain independent, not merely their result matrix.
        ASSERT_NO_THROW(first.source.launch.validateLattice(*ringLine(*ring)));
        ring->prepareForTracking();  // Cloning occurrences is not a lattice edit.
        ASSERT_NO_THROW(first.source.launch.validateLattice(*ringLine(*ring)));
        auto& geometry = ringLine(*ring)->front().getElement()->getGeometry();
        geometry.setElementLength(.9 * geometry.getElementLength());
        EXPECT_THROW(first.source.launch.validateLattice(*ringLine(*ring)), OpalException);
        Attributes::setReal(*beam->findAttribute("PC"), .3);
        ASSERT_NO_THROW(executeCommand(*match));
        const auto second = MatchCmd::findResult("KV_MATCH");
        EXPECT_EQ(first.transverse.covariance, second.transverse.covariance);
        EXPECT_EQ(first.kv->matrix, second.kv->matrix);
        MPI_Barrier(MPI_COMM_WORLD);
    } catch (const OpalException& error) {
        FAIL() << error.where() << ": " << error.what();
    }
}

TEST_F(MatchCommandTest, CoastingKvFailedRerunsInvalidateResults) {
    try {
        opalx::test::TemporaryDirectory directory;
        const auto path   = directory.create("cof-new-output", MPI_COMM_WORLD);
        const auto output = path / "orbit.json", probe = path / "normal-create";
        // Observe normal creation permissions without changing the process umask.
        onRoot([&] {
            write(probe, "probe");
        });
        const NativeKvCommands commands(false);
        Attributes::setString(*commands.cof->findAttribute("OUTPUT"), output.string());
        ASSERT_NO_THROW(executeCommand(*commands.cof));
        struct stat created{}, normal{};
        ASSERT_EQ(::stat(output.c_str(), &created), 0);
        ASSERT_EQ(::stat(probe.c_str(), &normal), 0);
        EXPECT_EQ(created.st_mode & 0777, normal.st_mode & 0777);
        EXPECT_EQ(created.st_gid, normal.st_gid);
        const auto json = CofCmd::findOptics("KV_ORBIT").launch.json;
        EXPECT_EQ(read(output), json);
        auto* match = commands.match;
        auto* cof   = commands.cof;
        ASSERT_NO_THROW(executeCommand(*match));
        ASSERT_TRUE(MatchCmd::findResult("KV_MATCH").kv);
        Attributes::setReal(*match->findAttribute("CURRENT"), -1);
        EXPECT_THROW(match->execute(), OpalException);
        EXPECT_THROW(MatchCmd::findResult("KV_MATCH"), OpalException);
        Attributes::setReal(*match->findAttribute("CURRENT"), 1000);
        Attributes::setReal(*match->findAttribute("MAXIT"), 1);
        EXPECT_THROW(match->execute(), OpalException);
        EXPECT_THROW(MatchCmd::findResult("KV_MATCH"), OpalException);
        // A valid but short search bound fails inside rank-zero tracking, retaining
        // the error-broadcast/invalidation check without another full orbit solve.
        Attributes::setReal(*cof->findAttribute("MAXPATH"), .01);
        EXPECT_THROW(cof->execute(), OpalException);
        EXPECT_THROW(CofCmd::findOptics("KV_ORBIT"), OpalException);
        EXPECT_THROW(match->execute(), OpalException);
        EXPECT_EQ(read(output), json);
        MPI_Barrier(MPI_COMM_WORLD);
    } catch (const OpalException& error) {
        FAIL() << error.where() << ": " << error.what();
    }
}

TEST_F(MatchCommandTest, TrackRejectsSameNameLatticeEditsBeforeAllocating) {
    try {
        const NativeKvCommands commands(false);
        auto* data = OpalData::getInstance();
        // A repeated declaration takes the unchanged, unprepared prototypes;
        // COF will prepare isolated occurrences in the original ring.
        std::unique_ptr<Ring> redeclared(dynamic_cast<Ring*>(data->find("RING"))->clone("KV_RING"));
        for (const auto& member : *ringLine(*commands.ring))
            ringLine(*redeclared)->push_back(member);
        executeCommand(*commands.cof);
        auto* match = dynamic_cast<MatchCmd*>(data->find("MATCH"))->clone("ZERO_MATCH");
        data->define(match);
        Attributes::setString(*match->findAttribute("ORBIT"), "KV_ORBIT");
        Attributes::setRealArray(*match->findAttribute("MODEEMITTANCES_N"), {1e-6, 2e-6});
        executeCommand(*match);
        const auto accepted = MatchCmd::findResult("ZERO_MATCH");
        auto* distribution =
                dynamic_cast<Distribution*>(data->find("DISTRIBUTION"))->clone("SHAPE");
        data->define(distribution);
        Attributes::setPredefinedString(*distribution->findAttribute("TYPE"), "MULTIVARIATEGAUSS");
        Attributes::setString(*distribution->findAttribute("MOMENTS"), "ZERO_MATCH");
        Attributes::setReal(*distribution->findAttribute("NPARTDIST"), 4);
        Attributes::setReal(*distribution->findAttribute("SIGMAZ"), .001);
        Attributes::setReal(*distribution->findAttribute("SIGMAPZ"), .002);
        auto* source = dynamic_cast<EmissionSource*>(data->find("EMISSIONSOURCE"))->clone("SOURCE");
        data->define(source);
        Attributes::setString(*source->findAttribute("DISTRIBUTION"), "SHAPE");
        auto* sources = dynamic_cast<EmissionSourceList*>(data->find("EMISSIONSOURCELIST"))
                                ->clone("SOURCES");
        data->define(sources);
        StringStream input("=(SOURCE)");
        SimpleStatement statement("TestMatchCmd", 1);
        for (Token token = input.readToken(); !token.isEOF(); token = input.readToken())
            statement.append(token);
        statement.start();
        sources->parse(statement);
        Attributes::setString(*commands.beam->findAttribute("SOURCES"), "SOURCES");
        std::unique_ptr<TrackCmd> track(
                dynamic_cast<TrackCmd*>(data->find("TRACK"))->clone("TRY_TRACK"));
        Attributes::setString(*track->findAttribute("LINE"), "KV_RING");
        Attributes::setString(*track->findAttribute("BEAM"), "KV_BEAM");
        auto* liveRing = redeclared.get();
        auto* liveLine = ringLine(*liveRing);
        data->define(redeclared.release());
        ASSERT_NE(liveLine->front().getElement()->getBeamlineTopology(), BeamlineTopology::RING);
        ASSERT_NO_THROW(accepted.source.launch.validateLattice(*liveLine));
        // Exercise the real TRACK handoff using only in-memory command tokens.
        // ENDTRACK completes setup without RUN, particle allocation or input files.
        OpalParser parser;
        ASSERT_NO_THROW(
                parser.run(new StringStream("TRACK, LINE=KV_RING, BEAM=KV_BEAM; ENDTRACK;")));
        EXPECT_FALSE(data->hasBunchAllocated());
        // Ignoring derived member tags must not weaken the outer RING guard.
        liveLine->clearBeamlineMembership();
        EXPECT_THROW(track->execute(), OpalException);
        EXPECT_FALSE(data->hasBunchAllocated());
        liveRing->prepareForTracking();
        ASSERT_NO_THROW(accepted.source.launch.validateLattice(*liveLine));
        auto* bend = dynamic_cast<SBend*>(liveLine->front().getElement());
        ASSERT_NE(bend, nullptr);
        const double field = bend->getB();
        bend->setB(field * 1.01);
        try {
            track->execute();
            FAIL() << "TRACK accepted stale MOMENTS";
        } catch (const OpalException& error) {
            EXPECT_NE(error.what().find("fresh COF and MATCH"), std::string::npos);
        }
        EXPECT_FALSE(data->hasBunchAllocated());
        // Restoring exactly the captured lattice restores compatibility; the
        // immutable result itself remains available for diagnostics throughout.
        bend->setB(field);
        EXPECT_NO_THROW(accepted.source.launch.validateLattice(*liveLine));
        bend->setFieldComponents({field, -.1, .03}, {.01, .02, .04});
        EXPECT_THROW(accepted.source.launch.validateLattice(*liveLine), OpalException);
        // A fresh capture belongs to the new configuration, never the old one.
        auto fresh = accepted.source.launch;
        fresh.captureLattice(*liveLine);
        EXPECT_NO_THROW(fresh.validateLattice(*liveLine));
        EXPECT_THROW(accepted.source.launch.validateLattice(*liveLine), OpalException);
        // The same-name replacement must still reject a pure quadrupole edit.
        bend->setFieldComponents({field, -.44 * field}, {});
        EXPECT_THROW(track->execute(), OpalException);
        EXPECT_FALSE(data->hasBunchAllocated());
        // Refreshing COF/MATCH on the edited ring yields a compatible handoff.
        bend->setFieldComponents({field, -.4 * field}, {});
        bend->setAperture(ApertureType::RECTANGULAR, {.014, .014, 1});
        executeCommand(*commands.cof);
        executeCommand(*match);
        EXPECT_NO_THROW(
                MatchCmd::findResult("ZERO_MATCH").source.launch.validateLattice(*liveLine));
    } catch (const OpalException& error) {
        FAIL() << error.where() << ": " << error.what();
    }
}

TEST_F(MatchCommandTest, IdenticalNestedRingDeclarationsIgnorePreparationMembership) {
    const auto declaration = [] {
        auto ring = std::make_unique<NativeRing>();
        ring->setOpalName("R");
        auto cell = std::make_shared<FlaggedBeamline>("CELL");
        auto quad = std::make_shared<MultipoleRep>("Q");
        quad->getGeometry().setElementLength(.3);
        quad->setNormalComponent(1, .1);
        cell->push_back(FlaggedElmPtr(ElmPtr(quad)));
        ring->line()->push_back(FlaggedElmPtr(ElmPtr(cell)));
        return ring;
    };
    auto prepared = declaration(), repeated = declaration();
    prepared->prepareForTracking();
    ClosedOrbitInitialState snapshot;
    snapshot.captureLattice(*prepared->line());
    // Independently constructed equal definitions pass even before preparation.
    EXPECT_NO_THROW(snapshot.validateLattice(*repeated->line()));
    repeated->prepareForTracking();
    EXPECT_NO_THROW(snapshot.validateLattice(*repeated->line()));
    // Root topology is a declaration property, not inherited occurrence metadata.
    // In particular INITIALORBIT must still reject a RING changed into a LINE.
    repeated->line()->clearBeamlineMembership();
    EXPECT_THROW(snapshot.validateLattice(*repeated->line()), OpalException);
    repeated->prepareForTracking();
    EXPECT_NO_THROW(snapshot.validateLattice(*repeated->line()));
    auto* cell = dynamic_cast<FlaggedBeamline*>(repeated->line()->front().getElement());
    ASSERT_NE(cell, nullptr);
    auto* quad = dynamic_cast<Multipole*>(cell->front().getElement());
    ASSERT_NE(quad, nullptr);
    quad->setNormalComponent(1, .11);
    EXPECT_THROW(snapshot.validateLattice(*repeated->line()), OpalException);
    quad->setNormalComponent(1, .1);
    EXPECT_NO_THROW(snapshot.validateLattice(*repeated->line()));
    // Capture is also independent of whether preparation has already happened.
    auto unprepared = declaration();
    snapshot.captureLattice(*unprepared->line());
    unprepared->prepareForTracking();
    EXPECT_NO_THROW(snapshot.validateLattice(*unprepared->line()));
}

TEST_F(MatchCommandTest, LatticeHandoffIncludesNestedPlacementApertureAndMemberOrder) {
    FlaggedBeamline line("R");
    line.setBeamlineMembership(BeamlineTopology::RING, "R");
    auto nested         = std::make_shared<FlaggedBeamline>("CELL");
    auto bend           = std::make_shared<SBendRep>("B");
    bend->getGeometry() = Geometry::makeSBend(1., .2);
    bend->setFieldComponents({.2, .03, .004}, {.01, .002});
    auto multipole = std::make_shared<MultipoleRep>("Q");
    multipole->getGeometry().setElementLength(.3);
    multipole->setNormalComponent(1, .1);
    nested->push_back(FlaggedElmPtr(ElmPtr(bend)));
    nested->push_back(FlaggedElmPtr(ElmPtr(multipole)));
    line.push_back(FlaggedElmPtr(ElmPtr(nested)));
    ClosedOrbitInitialState snapshot;
    const auto rejectsEdit = [&](auto edit, auto restore) {
        snapshot.captureLattice(line);
        edit();
        EXPECT_THROW(snapshot.validateLattice(line), OpalException);
        restore();
        EXPECT_NO_THROW(snapshot.validateLattice(line));
    };
    rejectsEdit(
            [&] {
                line.setOrigin3D({.01, 0, 0});
            },
            [&] {
                line.setOrigin3D({0, 0, 0});
            });
    rejectsEdit(
            [&] {
                nested->setRelativeFlag(true);
            },
            [&] {
                nested->setRelativeFlag(false);
            });
    rejectsEdit(
            [&] {
                bend->setMisalignment(CoordinateSystemTrafo({.001, 0, 0}, Quaternion()));
            },
            [&] {
                bend->setMisalignment(CoordinateSystemTrafo());
            });
    const auto aperture = bend->getAperture();
    rejectsEdit(
            [&] {
                bend->setAperture(ApertureType::RECTANGULAR, {.02, .03});
            },
            [&] {
                bend->setAperture(aperture.first, aperture.second);
            });
    rejectsEdit(
            [&] {
                bend->getGeometry().setEntranceAngle(.1);
            },
            [&] {
                bend->getGeometry().setEntranceAngle(0);
            });
    const double originalGap = 0;
    bend->setFullGap(originalGap);
    rejectsEdit(
            [&] {
                bend->setFullGap(.02);
            },
            [&] {
                bend->setFullGap(originalGap);
            });
    rejectsEdit(
            [&] {
                multipole->setSkewComponent(0, .01);
            },
            [&] {
                multipole->setSkewComponent(0, 0);
            });
    rejectsEdit(
            [&] {
                nested->front().setReflectionFlag(true);
            },
            [&] {
                nested->front().setReflectionFlag(false);
            });
    rejectsEdit(
            [&] {
                nested->reverse();
            },
            [&] {
                nested->reverse();
            });
    snapshot.captureLattice(line);
    nested->front().setElement(bend->clone());
    EXPECT_NO_THROW(snapshot.validateLattice(line));  // Equal values, different ownership.
    auto* replaced = dynamic_cast<SBend*>(nested->front().getElement());
    replaced->setFieldComponents({.2, .03, .005}, {.01, .002});
    EXPECT_THROW(snapshot.validateLattice(line), OpalException);  // Same name, changed sextupole.
}

TEST_F(MatchCommandTest, LatticeHandoffIncludesRectangularBendsAndBothEndFieldEdges) {
    FlaggedBeamline line("R");
    auto bend           = std::make_shared<RBendRep>("B");
    bend->getGeometry() = Geometry::makeRBend(.4, .1);
    bend->setFieldComponents({.2, .03}, {.01});
    line.push_back(FlaggedElmPtr(ElmPtr(bend)));
    ClosedOrbitInitialState snapshot;
    snapshot.captureLattice(line);
    bend->setFringeIntegral(.6);
    EXPECT_THROW(snapshot.validateLattice(line), OpalException);
    snapshot.captureLattice(line);
    EXPECT_NO_THROW(snapshot.validateLattice(line));
    auto ffa = std::make_shared<ScalingFFAMagnet>("FFA");
    ffa->setR0(2.);
    auto endField = std::make_shared<endfieldmodel::AsymmetricEnge>(
            std::vector<double>{0, 1}, .1, .01, std::vector<double>{0, 1}, .2, .02);
    ffa->setEndField(endField);
    line.push_back(FlaggedElmPtr(ElmPtr(ffa)));
    snapshot.captureLattice(line);
    // Exit parameters must be included independently of the entrance parameters.
    endField->setX0End(.21);
    EXPECT_THROW(snapshot.validateLattice(line), OpalException);
    endField->setX0End(.2);
    EXPECT_NO_THROW(snapshot.validateLattice(line));
    ffa->setDipoleConstant(.9);
    EXPECT_THROW(snapshot.validateLattice(line), OpalException);
    ffa->setEndField(std::make_shared<endfieldmodel::Tanh>(.1, .01, 2));
    snapshot.captureLattice(line);
    EXPECT_NO_THROW(snapshot.validateLattice(line));
    ffa->getEndField()->rescale(1.1);
    EXPECT_THROW(snapshot.validateLattice(line), OpalException);
    const auto manager = endfieldmodel::EndFieldModelManager::getEFMManager();
    manager->setEndFieldModel("review-profile", std::make_shared<endfieldmodel::Tanh>(.1, .01, 2));
    ffa->setEndFieldName("review-profile");
    snapshot.captureLattice(line);
    manager->setEndFieldModel("review-profile", std::make_shared<endfieldmodel::Tanh>(.1, .02, 2));
    EXPECT_THROW(snapshot.validateLattice(line), OpalException);
}
