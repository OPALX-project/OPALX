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
#include "gtest/gtest.h"

extern Inform* gmsg;

namespace {
    constexpr char inputName[] = "rk4-cavity.in";
    constexpr double dt = 1e-10, u0 = 2.5;
    const double impulse = dt * Physics::c * 10e6 / (Physics::m_e * 1e9);

    constexpr char prefix[] = R"opal(
        OPTION, ECHO=FALSE, PSDUMPFREQ=1, STATDUMPFREQ=1, ENABLEHDF5=TRUE, AUTOPHASE=0;
        D: DRIFT, L=0.1, Z=0;
    )opal";
    constexpr char suffix[] = R"opal(
        DIST: DISTRIBUTION, TYPE=FROMFILE, FNAME="launch.dat", NPARTDIST=4;
        ES: EMISSIONSOURCE, DISTRIBUTION=DIST;
        SRC: EMISSIONSOURCELIST=(ES);
        B: BEAM, PARTICLE=ELECTRON, NALLOC=4, BCHARGE=4e-12, SOURCES=SRC;
        FS: FIELDSOLVER, TYPE=NONE, NX=8, NY=8, NZ=8;
        TRACK, LINE=LAT, BEAM=B, TIMEINTEGRATOR="RK4", DT=1e-10, MAXSTEPS=1, ZSTOP=0.05;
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
            std::ofstream launch(std::filesystem::path(directory_m) / "launch.dat");
            launch << "4\nx px y py z pz\n";
            for (int particle = 0; particle < 4; ++particle)
                launch << "0 0 0 0 0 2.5\n";
            launch.close();
            ready = !error && launch.good();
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
        std::filesystem::current_path(originalPath_m);
        ippl::Comm->barrier();
        if (ownsDirectory_m) std::filesystem::remove_all(directory_m);
    }

    void track(std::string_view lattice) {
        int ready = 0;
        if (ippl::Comm->rank() == 0) {
            std::ofstream input(inputName);
            input << prefix << lattice << suffix;
            input.close();
            ready = input.good();
        }
        MPI_Bcast(&ready, 1, MPI_INT, 0, ippl::Comm->getCommunicator());
        ASSERT_TRUE(ready);
        try {
            OpalParser().run(new FileStream(inputName));
        } catch (const OpalException& error) {
            FAIL() << error.where() << ": " << error.what();
        }
    }

    void checkMomentum(std::optional<double> expectedLongitudinal) {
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
            if (expectedLongitudinal)
                EXPECT_NEAR(reference[2], *expectedLongitudinal, 1e-12);
            else
                EXPECT_GT(std::abs(reference[0]), 1e-6);
            std::array<double, 4> momenta{};
            ASSERT_EQ(H5PartGetNumParticles(file), momenta.size());
            ASSERT_EQ(H5PartSetView(file, 0, momenta.size() - 1), H5_SUCCESS);
            // Particle datasets are in the final reference frame. RefPartP is in the lab.
            const double magnitude = std::hypot(reference[0], reference[1], reference[2]);
            const char* datasets[] = {"px", "py", "pz"};
            for (unsigned axis = 0; axis < 3; ++axis) {
                ASSERT_EQ(H5PartReadDataFloat64(file, datasets[axis], momenta.data()), H5_SUCCESS);
                for (const double momentum : momenta)
                    EXPECT_NEAR(momentum, axis == 2 ? magnitude : 0.0, 1e-12);
            }
        }();
        EXPECT_EQ(H5CloseFile(file), H5_SUCCESS);
    }

    std::filesystem::path originalPath_m;
    char directory_m[sizeof("rk4-cavity-XXXXXX")] = "rk4-cavity-XXXXXX";
    bool ownsDirectory_m                          = false;
};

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

TEST_F(TrackRK4Test, OffAxisVariableRFCavityDoesNotSampleItsSpline) {
    ASSERT_NO_FATAL_FAILURE(track(R"opal(
        A: SPLINE_TIME_DEPENDENCE, ORDER=1, TIMES={1e-9, 2e-9}, VALUES={-10, -10};
        F: POLYNOMIAL_TIME_DEPENDENCE, P0=0;
        P: POLYNOMIAL_TIME_DEPENDENCE, P0=1.5707963267948966;
        V: VARIABLE_RF_CAVITY, X=1, Z=0, L=0.2, WIDTH=0.1, HEIGHT=0.1,
            AMPLITUDE_MODEL=A, FREQUENCY_MODEL=F, PHASE_MODEL=P;
        LAT: LINE=(D, V);
    )opal"));
    checkMomentum(u0);
}

TEST_F(TrackRK4Test, ConstantElectricFieldIncludesEntrance) {
    ASSERT_NO_FATAL_FAILURE(track(R"opal(
        DC1: CONSTANTEFIELDCAVITY, L=0.4, Z=0, EZ=-10;
        LAT: LINE=(D, DC1);
    )opal"));
    checkMomentum(u0 + impulse);
}

TEST_F(TrackRK4Test, QuadrupoleEntranceBetweenTheTwoMidpointStages) {
    // The first cavity accelerates the particles so that the two midpoint positions
    // straddle z=14 mm. Offset the quadrupole axis so x=0 receives a transverse kick.
    ASSERT_NO_FATAL_FAILURE(track(R"opal(
        RF1: RFCAVITY, TYPE="IDEAL", L=0.314, Z=-0.3, VOLT=-10, FREQ=100,
            LAG=0, APVETO=TRUE, APERTURE="RECTANGLE(0.1,0.1)";
        Q: QUADRUPOLE, L=0.32, X=0.001, Z=0.014, K1=30,
            APERTURE="RECTANGLE(0.1,0.1)";
        LAT: LINE=(D, RF1, Q);
    )opal"));
    checkMomentum(std::nullopt);
}
