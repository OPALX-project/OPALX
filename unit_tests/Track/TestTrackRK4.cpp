// Copyright (c) 2026, Paul Scherrer Institute, Villigen PSI, Switzerland

#include <H5hut.h>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <optional>
#include <string_view>

#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbstractObjects/OpalData.h"
#include "OpalConfigure/Configure.h"
#include "OpalParser/FileStream.h"
#include "OpalParser/OpalParser.h"
#include "Physics/Physics.h"
#include "Utilities/OpalException.h"
#include "Utilities/Options.h"
#include "gtest/gtest.h"

extern Inform* gmsg;

namespace {
    constexpr char inputName[] = "rk4-cavity.in";
    constexpr double dt = 1e-10, u0 = 2.5;
    constexpr std::array<double, 4> symmetricX{-0.001, -0.001, 0.001, 0.001};
    const double impulse = dt * Physics::c * 10e6 / (Physics::m_e * 1e9);

    constexpr char prefix[] = R"opal(
        OPTION, ECHO=FALSE, PSDUMPFREQ=1, STATDUMPFREQ=1, ENABLEHDF5=TRUE, AUTOPHASE=0;
        D: DRIFT, L=0.1, Z=0;
    )opal";
    constexpr char setup[]  = R"opal(
        DIST: DISTRIBUTION, TYPE=FROMFILE, FNAME="launch.dat", NPARTDIST=4;
        ES: EMISSIONSOURCE, DISTRIBUTION=DIST;
        SRC: EMISSIONSOURCELIST=(ES);
        B: BEAM, PARTICLE=ELECTRON, NALLOC=4, BCHARGE=4e-12, SOURCES=SRC;
        FS: FIELDSOLVER, TYPE=NONE, NX=8, NY=8, NZ=8;
    )opal";
    constexpr char run[]    = R"opal(
        RUN, METHOD=PARALLEL, FIELDSOLVER=FS;
        ENDTRACK;
    )opal";
}  // namespace

class TrackRK4Test : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        int argc    = 0;
        char** argv = nullptr;
        ippl::initialize(argc, argv);
        gmsg = new Inform(nullptr, -1);
    }

    static void TearDownTestSuite() {
        endfieldmodel::EndFieldModelManager::clearEFMManager();
        delete gmsg;
        gmsg = nullptr;
        ippl::finalize();
    }

    void SetUp() override {
        originalPath_m = std::filesystem::current_path();
        int ready      = 0;
        if (ippl::Comm->rank() == 0 && mkdtemp(directory_m)) {
            ownsDirectory_m = true;
            std::error_code error;
            std::filesystem::create_directory(std::filesystem::path(directory_m) / "data", error);
            ready = !error;
        }
        const auto comm = ippl::Comm->getCommunicator();
        MPI_Bcast(directory_m, sizeof(directory_m), MPI_CHAR, 0, comm);
        MPI_Bcast(&ready, 1, MPI_INT, 0, comm);
        ASSERT_TRUE(ready);
        std::filesystem::current_path(directory_m);
        Configure::configure();
        OpalData::getInstance()->storeInputFn(inputName);
    }

    void TearDown() override {
        OpalData::deleteInstance();
        Options::minBinEmitted = originalMinBinEmitted_m;
        std::filesystem::current_path(originalPath_m);
        ippl::Comm->barrier();
        if (ownsDirectory_m) std::filesystem::remove_all(directory_m);
    }

    void track(
            std::string_view lattice, const std::array<double, 4>& xPositions = {},
            std::string_view beamSetup = setup, double initialZ = 0.0) {
        int ready = 0;
        if (ippl::Comm->rank() == 0) {
            std::ofstream launch("launch.dat");
            launch << "4\nx px y py z pz\n";
            for (const double x : xPositions)
                launch << x << " 0 0 0 " << initialZ << ' ' << u0 << '\n';
            launch.close();
            std::ofstream input(inputName);
            input << prefix << lattice << beamSetup
                  << "TRACK, LINE=LAT, BEAM=B, TIMEINTEGRATOR=\"RK4\", DT=1e-10, MAXSTEPS=1, "
                     "ZSTOP=0.05;\n"
                  << run;
            input.close();
            ready = input.good() && launch.good();
        }
        MPI_Bcast(&ready, 1, MPI_INT, 0, ippl::Comm->getCommunicator());
        ASSERT_TRUE(ready);
        try {
            OpalParser().run(new FileStream(inputName));
        } catch (const OpalException& error) {
            FAIL() << error.where() << ": " << error.what();
        }
    }

    void writeUniformElectricMap(const char* filename, double lengthMm) {
        int ready = 0;
        if (ippl::Comm->rank() == 0) {
            std::ofstream map(filename);
            map << "param current=1. gradient=1.\n"
                << "grid X0=-20 Y0=-20 Z0=0 nX=2 nY=2 nZ=2 dX=40 dY=40 dZ=" << lengthMm
                << "\ndata\n";
            for (int x : {-20, 20})
                for (int y : {-20, 20})
                    for (double z : {0.0, lengthMm})
                        map << x << ' ' << y << ' ' << z << " 0 0 0 0 0 -10\n";
            map.close();
            ready = map.good();
        }
        MPI_Bcast(&ready, 1, MPI_INT, 0, ippl::Comm->getCommunicator());
        ASSERT_TRUE(ready);
    }

    void checkMomentum(
            double referenceUz, std::optional<double> particleUz = std::nullopt,
            unsigned kickAxis = 3, std::optional<double> kickMagnitude = std::nullopt) {
        const auto properties = H5CreateFileProp();
        auto comm             = ippl::Comm->getCommunicator();
        H5SetPropFileMPIOCollective(properties, &comm);
        const auto file = H5OpenFile("rk4-cavity.h5", H5_O_RDONLY, properties);
        H5CloseProp(properties);
        ASSERT_NE(file, static_cast<h5_file_t>(H5_ERR));
        [&] {
            ASSERT_EQ(H5GetNumSteps(file), 1);
            ASSERT_EQ(H5SetStep(file, 0), H5_SUCCESS);
            double time = 0;
            ASSERT_EQ(H5ReadStepAttribFloat64(file, "TIME", &time), H5_SUCCESS);
            EXPECT_NEAR(time, dt, 1e-24);
            std::array<double, 3> reference{};
            ASSERT_EQ(H5ReadStepAttribFloat64(file, "RefPartP", reference.data()), H5_SUCCESS);
            EXPECT_NEAR(reference[0], 0.0, 1e-12);
            EXPECT_NEAR(reference[1], 0.0, 1e-12);
            EXPECT_NEAR(reference[2], referenceUz, 1e-12);
            std::array<double, 4> momenta{};
            ASSERT_EQ(H5PartGetNumParticles(file), momenta.size());
            ASSERT_EQ(H5PartSetView(file, 0, momenta.size() - 1), H5_SUCCESS);
            const char* datasets[] = {"px", "py", "pz"};
            for (unsigned axis = 0; axis < 3; ++axis) {
                ASSERT_EQ(H5PartReadDataFloat64(file, datasets[axis], momenta.data()), H5_SUCCESS);
                if (axis == kickAxis) {
                    unsigned positive = 0;
                    double sum        = 0.0;
                    for (const double momentum : momenta) {
                        if (kickMagnitude)
                            EXPECT_NEAR(std::abs(momentum), *kickMagnitude, 1e-12);
                        else
                            EXPECT_GT(std::abs(momentum), 1e-6);
                        positive += momentum > 0.0;
                        sum += momentum;
                    }
                    EXPECT_EQ(positive, 2u);
                    EXPECT_NEAR(sum, 0.0, 1e-12);
                } else if (axis != 2 || particleUz || kickAxis == 3) {
                    for (const double momentum : momenta)
                        EXPECT_NEAR(
                                momentum, axis == 2 ? particleUz.value_or(referenceUz) : 0.0,
                                1e-12);
                }
            }
        }();
        EXPECT_EQ(H5CloseFile(file), H5_SUCCESS);
    }

    const int originalMinBinEmitted_m = Options::minBinEmitted;
    std::filesystem::path originalPath_m;
    char directory_m[sizeof("rk4-cavity-XXXXXX")] = "rk4-cavity-XXXXXX";
    bool ownsDirectory_m                          = false;
};

TEST_F(TrackRK4Test, RecedingPointSamplesTheFixedImageAtEveryStage) {
    constexpr double d = 0.01, charge = 8e-15;
    ASSERT_NO_FATAL_FAILURE(
            track("OPTION, MINBINEMITTED=0; LAT: LINE=(D);", {}, R"opal(
        DIST: DISTRIBUTION, TYPE=FROMFILE, FNAME="launch.dat", NPARTDIST=4;
        ES: EMISSIONSOURCE, DISTRIBUTION=DIST, R0Z=0, ZEROFACE_R0Z=TRUE, ZEROFACE_MAXSTEPS=1;
        SRC: EMISSIONSOURCELIST=(ES);
        B: BEAM, PARTICLE=ELECTRON, NALLOC=4, BCHARGE=8e-15, SOURCES=SRC;
        FS: FIELDSOLVER, TYPE=AXISYMMETRIC, NR=16, NZ=32, MIN_GRID=2e-4,
            REUSE_FIELDS=FALSE, RK4_STAGE_SOLVES=TRUE;
    )opal",
                  d));
    // Coincident on-axis markers have zero direct force by grid symmetry.
    // MIN_GRID regularizes the deposit. Its width is small compared with
    // the image separation 2 gamma z. The axial kick is below 5e-10 in
    // normalized momentum, so the unperturbed orbit suffices here.
    const double gamma = std::hypot(1.0, u0);
    const auto field   = [=](double fraction) {
        const double separation = 2 * (gamma * d + u0 * Physics::c * dt * fraction);
        return charge / (4 * Physics::pi * Physics::epsilon_0 * separation * separation);
    };
    const double ez = (field(0) + 4 * field(0.5) + field(1)) / 6;
    checkMomentum(u0, u0 - dt * Physics::c * ez / (Physics::m_e * 1e9));
}

TEST_F(TrackRK4Test, CavityEntranceBetweenTheTwoMidpointStages) {
    ASSERT_NO_FATAL_FAILURE(track(R"opal(
        RF1: RFCAVITY, TYPE="IDEAL", L=0.314, Z=-0.3, VOLT=-10, FREQ=100,
            LAG=0, APVETO=TRUE, APERTURE="RECTANGLE(0.1,0.1)";
        RF2: RFCAVITY, TYPE="IDEAL", L=0.32, Z=0.014, VOLT=-10, FREQ=100,
            LAG=0, APVETO=TRUE, APERTURE="RECTANGLE(0.1,0.1)";
        LAT: LINE=(D, RF1, RF2);
    )opal"));
    // The piecewise field is the same on both sides of the junction. Integrating
    // du_z/dt = (q E_z c)/(mc^2) by the RK4 weights gives this closed-form update.
    constexpr double edge = 0.014;
    const double phase    = Physics::two_pi * 100e6 * dt;
    const auto beta       = [](double u) {
        return u / std::sqrt(1.0 + u * u);
    };
    ASSERT_LT(0.5 * dt * Physics::c * beta(u0), edge);
    ASSERT_GT(0.5 * dt * Physics::c * beta(u0 + 0.5 * impulse), edge);
    const double expected = u0 + impulse * (1 + 4 * std::cos(0.5 * phase) + std::cos(phase)) / 6;

    checkMomentum(expected);
}

TEST_F(TrackRK4Test, ConstantElectricFieldIncludesEntrance) {
    ASSERT_NO_FATAL_FAILURE(track(R"opal(
        DC1: CONSTANTEFIELDCAVITY, L=0.4, Z=0, EZ=-10;
        LAT: LINE=(D, DC1);
    )opal"));
    checkMomentum(u0 + impulse);
}

TEST_F(TrackRK4Test, AdjacentElectricMapsGiveTheFullUniformFieldKick) {
    ASSERT_NO_FATAL_FAILURE(writeUniformElectricMap("first.map", 314.0));
    ASSERT_NO_FATAL_FAILURE(writeUniformElectricMap("second.map", 320.0));
    ASSERT_NO_FATAL_FAILURE(track(R"opal(
        M1: FIELDMAP, Z=-0.3, FMAPFN="first.map";
        M2: FIELDMAP, Z=0.014, FMAPFN="second.map";
        LAT: LINE=(D, M1, M2);
    )opal"));
    // Both maps carry -10 MV/m, so the stage weights sum to the full uniform kick.
    checkMomentum(u0 + impulse);
}

TEST_F(TrackRK4Test, SolenoidEntranceBetweenTheTwoMidpointStages) {
    int ready = 0;
    if (ippl::Comm->rank() == 0) {
        std::ofstream map("solenoid.map");
        map << "param normB=1. current=1.\n"
            << "cylinder Z0=0 nZ=9 dZ=40 nR=3 dR=10\nBz\n";
        for (int iz = 0; iz < 9; ++iz)
            map << "0 0 0\n";
        map << "Br\n";
        for (int iz = 0; iz < 9; ++iz)
            map << "0 0.3 0.6\n";
        map.close();
        ready = map.good();
    }
    MPI_Bcast(&ready, 1, MPI_INT, 0, ippl::Comm->getCommunicator());
    ASSERT_TRUE(ready);
    ASSERT_NO_FATAL_FAILURE(
            track(R"opal(
        RF1: RFCAVITY, TYPE="IDEAL", L=0.314, Z=-0.3, VOLT=-10, FREQ=100,
            LAG=0, APVETO=TRUE, APERTURE="RECTANGLE(0.1,0.1)";
        S: SOLENOID, L=0.32, Z=0.014, KS=1, FMAPFN="solenoid.map";
        LAT: LINE=(D, RF1, S);
    )opal",
                  symmetricX));
    // The first two stages sample the RF field. Stages three and four sample only
    // the synthetic radial field. The two transverse particle pairs get opposite kicks.
    const double halfPhase = Physics::pi * 100e6 * dt;
    const double uz3       = u0 + 0.5 * impulse * std::cos(halfPhase);
    const double magnetic  = dt * Physics::c * Physics::c * 0.03 / (Physics::m_e * 1e9);
    const double uy4       = -magnetic * uz3 / std::hypot(1.0, uz3);
    const double gamma4    = std::hypot(1.0, uy4, u0);
    const double uyEnd     = (2.0 * uy4 - magnetic * u0 / gamma4) / 6.0;
    const double uzEnd =
            u0 + (impulse * (1.0 + 2.0 * std::cos(halfPhase)) + magnetic * uy4 / gamma4) / 6.0;
    const double referenceUz = u0 + impulse * (1.0 + 2.0 * std::cos(halfPhase)) / 6.0;
    checkMomentum(referenceUz, uzEnd, 1, std::abs(uyEnd));
}

TEST_F(TrackRK4Test, QuadrupoleEntranceBetweenTheTwoMidpointStages) {
    // The first cavity accelerates the particles so that the two midpoint positions
    // straddle z=14 mm. Symmetric particles probe the field about the centered axis.
    ASSERT_NO_FATAL_FAILURE(
            track(R"opal(
        RF1: RFCAVITY, TYPE="IDEAL", L=0.314, Z=-0.3, VOLT=-10, FREQ=100,
            LAG=0, APVETO=TRUE, APERTURE="RECTANGLE(0.1,0.1)";
        Q: QUADRUPOLE, L=0.32, Z=0.014, K1=30,
            APERTURE="RECTANGLE(0.1,0.1)";
        LAT: LINE=(D, RF1, Q);
    )opal",
                  symmetricX));
    const double halfPhase   = Physics::pi * 100e6 * dt;
    const double referenceUz = u0 + impulse * (1.0 + 2.0 * std::cos(halfPhase)) / 6.0;
    checkMomentum(referenceUz, std::nullopt, 0);
}
