#include <sys/stat.h>
#include <filesystem>
#include <fstream>
#include <limits>
#include <vector>
#include "../TemporaryDirectory.h"
#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbstractObjects/OpalData.h"
#include "Attributes/Attributes.h"
#include "BeamlineCore/DriftRep.h"
#include "BeamlineCore/MultipoleRep.h"
#include "BeamlineCore/SBendRep.h"
#include "Distribution/Distribution.h"
#include "Ippl.h"
#include "Lines/Ring.h"
#include "OpalConfigure/Configure.h"
#include "OpalParser/FileStream.h"
#include "OpalParser/SimpleStatement.h"
#include "OpalParser/StringStream.h"
#include "Physics/Physics.h"
#include "Structure/Beam.h"
#include "Track/CofCmd.h"
#include "Track/MatchCmd.h"
#include "Track/MatchedSource.h"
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
    // OpalData owns the commands/elements. Each test gets an independent setup;
    // the fixture never shares mutable parser state across test cases.
    struct NativeKvCommands {
        Beam* beam;
        NativeRing* ring;
        CofCmd* cof;
        MatchCmd* match;
        explicit NativeKvCommands(bool solveCof = true) {
            // Native six-cell DBA fixture; no input files, parser runs or field-map files.
            // Similarity: L,R -> a*(L,R), B -> B/a, gradient -> gradient/a^2,
            // eps_n -> a*eps_n at fixed momentum/current. Then x -> a*x, px is
            // unchanged and coasting KV tunes are invariant. This power-of-two
            // scale is exact; DT and all acceptance tolerances stay unchanged.
            constexpr double scale = .25;
            auto* data             = OpalData::getInstance();
            beam                   = dynamic_cast<Beam*>(data->find("BEAM"))->clone("KV_BEAM");
            data->define(beam);
            Attributes::setPredefinedString(*beam->findAttribute("PARTICLE"), "ELECTRON");
            Attributes::setReal(*beam->findAttribute("CHARGE"), -1);
            Attributes::setReal(*beam->findAttribute("PC"), .2505104781131461);
            Attributes::setReal(*beam->findAttribute("NALLOC"), 1);
            beam->execute();
            ring = new NativeRing;
            ring->setOpalName("KV_RING");
            data->define(ring);
            using V = Vector_t<double, 3>;
            V position(0);
            double angle = 0;
            const std::array<double, 5> lengths{
                    scale * Physics::pi / 3, scale, scale * .2, scale, scale * Physics::pi / 3};
            const double rigidity = beam->getReference().getP() / Physics::c;
            for (unsigned cell = 0; cell < 6; ++cell)
                for (unsigned body = 0; body < 5; ++body) {
                    std::shared_ptr<ElementBase> element;
                    const auto name = "C" + std::to_string(cell) + "B" + std::to_string(body);
                    const CoordinateSystemTrafo pose(
                            position, Quaternion(std::cos(angle / 2), 0, std::sin(angle / 2), 0));
                    if (body == 0 || body == 4) {
                        auto bend           = std::make_shared<SBendRep>(name);
                        bend->getGeometry() = Geometry::makeSBend(lengths[body], .5 / scale);
                        bend->setFullGap(0);
                        bend->setFringeIntegral(0);
                        bend->setFieldComponents({rigidity / (2 * scale)}, {});
                        element           = bend;
                        const double turn = lengths[body] / (2 * scale);
                        position += pose.rotateFrom(
                                V(2 * scale * (std::cos(turn) - 1), 0, 2 * scale * std::sin(turn)));
                        angle += turn;
                    } else {
                        if (body == 2) {
                            auto quad           = std::make_shared<MultipoleRep>(name);
                            quad->getGeometry() = Geometry::makeStraight(lengths[body]);
                            quad->setNormalComponent(1, rigidity * 2.84 / (scale * scale));
                            element = quad;
                        } else {
                            auto drift           = std::make_shared<DriftRep>(name);
                            drift->getGeometry() = Geometry::makeStraight(lengths[body]);
                            element              = drift;
                        }
                        position += pose.rotateFrom(V(0, 0, lengths[body]));
                    }
                    element->setAperture(ApertureType::RECTANGULAR, {scale * .05, scale * .05, 1});
                    element->setCSTrafoGlobal2Local(pose);
                    element->fixPosition();
                    ring->line()->push_back(FlaggedElmPtr(ElmPtr(element)));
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
                    {-scale * .5179491924311226, 0, scale * 1.4330127018922192, -Physics::pi / 6, 0,
                     0});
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
            Attributes::setReal(*match->findAttribute("NS"), 2);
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
    opalx::report::writeResult("TEST", target.string(), "old");
    opalx::report::writeResult("TEST", target.string(), "new");
    EXPECT_EQ(read(target), "new");
    EXPECT_THROW(
            opalx::report::writeResult("TEST", (target / "impossible").string(), "lost"),
            OpalException);
    EXPECT_EQ(read(target), "new");
    EXPECT_THROW(opalx::report::writeResult("TEST", directory.string(), "lost"), OpalException);
    for (const auto& entry : std::filesystem::directory_iterator(directory))
        EXPECT_EQ(entry.path().filename(), "old.json");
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
        ASSERT_NO_THROW(commands.cof->execute());
        struct stat replaced{};
        ASSERT_EQ(::stat(output.c_str(), &replaced), 0);
        EXPECT_EQ(replaced.st_mode & 0777, previous.st_mode & 0777);
        EXPECT_EQ(replaced.st_gid, previous.st_gid);
        EXPECT_EQ(read(output), CofCmd::findOptics("KV_ORBIT").launch.json);
        auto* beam  = commands.beam;
        auto* ring  = commands.ring;
        auto* match = commands.match;
        ASSERT_NO_THROW(match->execute());
        const auto first = MatchCmd::findResult("KV_MATCH");
        ASSERT_TRUE(first.kv);
        EXPECT_GT(first.kv->iterations, 1u);
        EXPECT_LE(first.transverse.periodicResidual, 1e-8);
        // Full-ring positive-imaginary eigenphases are folded, not full winding tunes.
        EXPECT_NEAR(first.transverse.tunes[0], 1 - .6637920064424928, 2e-4);
        EXPECT_NEAR(first.transverse.tunes[1], 2 - 1.651228326093787, 2e-4);
        EXPECT_NE(first.json.find("coasting_kv"), std::string::npos);
        double low = 0, high = 0;
        MPI_Allreduce(
                &first.transverse.covariance[0][0], &low, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
        MPI_Allreduce(
                &first.transverse.covariance[0][0], &high, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        EXPECT_DOUBLE_EQ(low, high);
        // Mutate both the parser lattice and BEAM after COF. The retained prepared
        // occurrences/species must remain independent, not merely their result matrix.
        auto& geometry = ring->line()->front().getElement()->getGeometry();
        geometry.setElementLength(.9 * geometry.getElementLength());
        Attributes::setReal(*beam->findAttribute("PC"), .3);
        ASSERT_NO_THROW(match->execute());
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
        ASSERT_NO_THROW(commands.cof->execute());
        struct stat created{}, normal{};
        ASSERT_EQ(::stat(output.c_str(), &created), 0);
        ASSERT_EQ(::stat(probe.c_str(), &normal), 0);
        EXPECT_EQ(created.st_mode & 0777, normal.st_mode & 0777);
        EXPECT_EQ(created.st_gid, normal.st_gid);
        const auto json = CofCmd::findOptics("KV_ORBIT").launch.json;
        EXPECT_EQ(read(output), json);
        auto* match = commands.match;
        auto* cof   = commands.cof;
        ASSERT_NO_THROW(match->execute());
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
