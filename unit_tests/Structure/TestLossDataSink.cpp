/**
 * \file TestLossDataSink.cpp
 * \brief Unit tests for LossDataSink statistics and bookkeeping.
 *
 * This test suite validates the core behavior of LossDataSink using:
 *  - small deterministic OpalParticle samples
 *  - direct access to internal bookkeeping where needed
 *  - an initialized IPPL/MPI environment
 *
 * ---------------------------------------------------------------------------
 * Coverage
 * ---------------------------------------------------------------------------
 *
 * 1. Particle bookkeeping
 *    - plain particles and turn/bunch particles cannot be mixed
 *    - inconsistent turn/bunch information is rejected
 *
 * 2. Basic statistics
 *    - total particle count
 *    - centroids in position and momentum
 *    - RMS position and momentum
 *    - total charge and total mass
 *
 * 3. Time statistics
 *    - mean particle time
 *    - RMS particle time
 *
 * 4. Spatial extent statistics
 *    - rmin / rmax are computed correctly
 *    - maxR uses the maximum absolute position extent
 *
 * 5. Energy statistics
 *    - mean kinetic energy is computed from particle momentum and mass
 *    - kinetic-energy RMS is stable for identical particle energies
 *
 * 6. Set splitting
 *    - splitSets() clears stale state
 *    - split boundaries are monotonic
 *    - split boundaries cover all local particles
 *
 * 7. Monitor HDF5 checkpoint rewind
 *    - records at and after the checkpoint global step are removed
 *    - earlier records are preserved
 *    - repeated rewind and append does not accumulate duplicate records
 *    - malformed records without GlobalTrackStep are rejected
 *
 * 8. HDF5 file-space management
 *    - rewind physically compacts discarded steps
 *    - repeated rewind and append cycles do not grow the file
 *
 * 9. Rank-local idle-sink cleanup (also run by TestLossDataSinkMPI)
 *    - normal destruction and exception unwinding require no peer participation
 *    - ASCII and HDF5-configured sinks that have not opened files are covered
 *
 * 10. Collective output creation (also run by TestLossDataSinkMPI)
 *    - asymmetric metadata views cannot change collective header ordering
 *    - append preserves the existing header across repeated flushes
 *    - rank 0 filesystem inspection errors reach all ranks before output opens
 *
 * ---------------------------------------------------------------------------
 * Notes
 * ---------------------------------------------------------------------------
 *
 * - Options::computePercentiles is disabled in the fixture so these tests focus
 *   on the core LossDataSink statistics and do not depend on percentile
 *   histogram behavior.
 *
 * - The tests initialize IPPL in SetUpTestSuite(), because LossDataSink uses
 *   ippl::Comm reductions and barriers even in single-rank unit tests.
 *
 * - The private/public macro is used only to test internal set-splitting state
 *   and other bookkeeping that is not exposed through the public interface.
 */

#include <gtest/gtest.h>
#include <hdf5.h>
#include <mpi.h>
#include <unistd.h>
#include "Stream/IO/IOReader.h"

#include "Ippl.h"

#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#define private public
#include "Structure/LossDataSink.h"
#undef private

#include "Utilities/GeneralOpalException.h"
#include "Utilities/Options.h"

extern Inform* gmsg;

namespace {

    Vector_t<double, 3> makeVector(double x, double y, double z) {
        Vector_t<double, 3> v(0.0);
        v(0) = x;
        v(1) = y;
        v(2) = z;
        return v;
    }

    OpalParticle makeParticle(
            std::size_t id, const Vector_t<double, 3>& r, const Vector_t<double, 3>& p,
            double time = 0.0, double charge = -1.0e-17, double mass = 0.51099895) {
        return OpalParticle(id, r, p, time, charge, mass);
    }

    // Build independent H5Part fixtures, including metadata-only and incomplete steps.
    void writeGlobalTrackSteps(
            const std::string& fileName, const std::vector<std::int64_t>& steps,
            size_t payloadSize = 0, bool append = false, bool missingStep = false) {
        ippl::Comm->barrier();
        if (ippl::Comm->rank() == 0) {
            auto file =
                    append ? H5Fopen(fileName.c_str(), H5F_ACC_RDWR, H5P_DEFAULT)
                           : H5Fcreate(fileName.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
            hsize_t one    = 1;
            auto scalar    = H5Screate_simple(1, &one, nullptr);
            auto attribute = [&](hid_t obj, const char* name, hid_t type, auto value) {
                auto attr = H5Acreate2(obj, name, type, scalar, H5P_DEFAULT, H5P_DEFAULT);
                EXPECT_GE(H5Awrite(attr, type, &value), 0);
                H5Aclose(attr);
            };
            if (!append) attribute(file, "TestRootMetadata", H5T_NATIVE_INT64, std::int64_t{17});
            H5G_info_t info{};
            EXPECT_GE(H5Gget_info(file, &info), 0);
            for (auto step : steps) {
                auto name  = "Step#" + std::to_string(info.nlinks++);
                auto group = H5Gcreate2(file, name.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
                if (missingStep)
                    attribute(group, "TIME", H5T_NATIVE_DOUBLE, 1.e-12);
                else
                    attribute(group, "GlobalTrackStep", H5T_NATIVE_INT64, step);
                if (payloadSize) {
                    hsize_t n = payloadSize * ippl::Comm->size();
                    std::vector<double> data(n, static_cast<double>(step));
                    auto space = H5Screate_simple(1, &n, nullptr);
                    auto d     = H5Dcreate2(
                            group, "x", H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT,
                            H5P_DEFAULT);
                    EXPECT_GE(
                            H5Dwrite(
                                    d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                                    data.data()),
                            0);
                    H5Dclose(d);
                    H5Sclose(space);
                }
                H5Gclose(group);
            }
            H5Sclose(scalar);
            EXPECT_GE(H5Fclose(file), 0);
        }
        ippl::Comm->barrier();
    }

    void appendGlobalTrackStep(
            const std::string& fileName, std::int64_t step, size_t payloadSize = 0) {
        writeGlobalTrackSteps(fileName, {step}, payloadSize, true);
    }

    std::vector<std::int64_t> readGlobalTrackSteps(const std::string& fileName) {
        ippl::IOReader reader(fileName, ippl::Comm->getCommunicator());
        reader.open();
        std::vector<std::int64_t> steps;
        for (auto step : reader.info().iterations)
            steps.push_back(
                    std::get<std::int64_t>(reader.stepAttributes(step).at("GlobalTrackStep")));
        reader.close();
        return steps;
    }

    std::int64_t readRootMetadata(const std::string& fileName) {
        ippl::IOReader reader(fileName, ippl::Comm->getCommunicator());
        reader.open();
        auto value = std::get<std::int64_t>(reader.fileAttributes().at("TestRootMetadata"));
        reader.close();
        return value;
    }

    class LossDataSinkTest : public ::testing::Test {
    protected:
        static void SetUpTestSuite() {
            int argc    = 0;
            char** argv = nullptr;
            ippl::initialize(argc, argv);
            savedMessage_m = gmsg;
            message_m      = std::make_unique<Inform>("LossDataSinkTest");
            gmsg           = message_m.get();
        }

        static void TearDownTestSuite() {
            gmsg = savedMessage_m;
            message_m.reset();
            ippl::finalize();
        }

        std::string temporaryDirectory(const std::string& suffix) {
            std::string path;
            if (ippl::Comm->rank() == 0) {
                path = (std::filesystem::temp_directory_path()
                        / ("opalx-loss-sink-" + std::to_string(getpid()) + '-' + suffix))
                               .string();
                std::filesystem::create_directories(path);
            }
            const MPI_Comm comm = ippl::Comm->getCommunicator();
            int length          = static_cast<int>(path.size());
            MPI_Bcast(&length, 1, MPI_INT, 0, comm);
            path.resize(length);
            MPI_Bcast(path.data(), length, MPI_CHAR, 0, comm);
            temporaryDirectories_m.push_back(path);
            return path;
        }

        void SetUp() override {
            oldComputePercentiles_m     = Options::computePercentiles;
            Options::computePercentiles = false;
        }

        void TearDown() override {
            Options::computePercentiles = oldComputePercentiles_m;

            ippl::Comm->barrier();
            if (ippl::Comm->rank() == 0) {
                // CTest runs this fixture's single- and two-rank executables concurrently.
                // Remove only directories created by this instance; fixed filenames in the
                // shared working directory could belong to the other executable.
                for (const auto& directory : temporaryDirectories_m) {
                    std::filesystem::remove_all(directory);
                }
            }
            ippl::Comm->barrier();
        }

    private:
        inline static std::unique_ptr<Inform> message_m;
        inline static Inform* savedMessage_m = nullptr;
        std::vector<std::string> temporaryDirectories_m;
        bool oldComputePercentiles_m = false;
    };

    TEST_F(LossDataSinkTest, EmptySinkDestructionIsRankLocal) {
        const MPI_Comm comm = ippl::Comm->getCommunicator();
        const int rank      = ippl::Comm->rank();
        // Rank 1 waits for a message, not a collective. A destructor barrier
        // would deadlock before rank 0 can send the completion token.
        for (const bool hdf5 : {false, true}) {
            int completed = 0;
            if (rank == 0) {
                {
                    LossDataSink sink(hdf5 ? "test_idle_h5_sink" : "test_idle_ascii_sink", hdf5);
                }
                completed = 1;
                if (ippl::Comm->size() > 1) {
                    MPI_Send(&completed, 1, MPI_INT, 1, 817, comm);
                }
            } else if (rank == 1) {
                MPI_Recv(&completed, 1, MPI_INT, 0, 817, comm, MPI_STATUS_IGNORE);
            }
            if (rank < 2) {
                EXPECT_EQ(completed, 1);
            }
        }
    }

    TEST_F(LossDataSinkTest, EmptySinkUnwindingIsRankLocal) {
        const MPI_Comm comm = ippl::Comm->getCommunicator();
        const int rank      = ippl::Comm->rank();
        for (const bool hdf5 : {false, true}) {
            int caught = 0;
            if (rank == 0) {
                try {
                    LossDataSink sink(
                            hdf5 ? "test_unwind_h5_sink" : "test_unwind_ascii_sink", hdf5);
                    throw std::runtime_error("rank-local probe failure");
                } catch (const std::runtime_error& error) {
                    caught = std::string(error.what()) == "rank-local probe failure";
                }
                if (ippl::Comm->size() > 1) {
                    MPI_Send(&caught, 1, MPI_INT, 1, 818, comm);
                }
            } else if (rank == 1) {
                // The peer must receive the original exception's completion
                // token without entering a destructor or cleanup collective.
                MPI_Recv(&caught, 1, MPI_INT, 0, 818, comm, MPI_STATUS_IGNORE);
            }
            if (rank < 2) {
                EXPECT_EQ(caught, 1);
            }
        }
    }

    TEST_F(LossDataSinkTest, AsciiCreationDecisionIsCollectiveAcrossFileViews) {
        const int rank       = ippl::Comm->rank();
        const int owner      = ippl::Comm->size() > 1 ? 1 : 0;
        const auto directory = temporaryDirectory("creation-decision");
        for (const bool rootHasFile : {false, true}) {
            const auto base = directory + (rootHasFile ? "/append" : "/create");
            const auto peer = base + "-peer-view";
            if (rank == 0) {
                std::ofstream existing((rootHasFile ? base : peer) + ".loss");
                existing << "# existing header\n";
            }
            ippl::Comm->barrier();

            LossDataSink sink(base, false);
            // Only rank 0 writes ASCII. Give peers the opposite file-existence
            // view to model metadata becoming visible between rank-local stat()
            // calls. This deterministically exercises the creation race without
            // sleeps, external fixtures, or changing the public sink interface.
            if (rank != 0) sink.outputName_m = peer;
            for (int batch = 0; batch < 2; ++batch) {
                if (rank == owner) {
                    sink.addParticle(
                            makeParticle(batch + 1, makeVector(batch, 0, 0), makeVector(0, 0, 1)),
                            std::make_pair(batch, static_cast<short>(0)));
                }
                sink.save(1, OpalData::OpenMode::APPEND);
            }

            if (rank == 0) {
                std::ifstream output(base + ".loss");
                EXPECT_TRUE(output.is_open());
                std::string line;
                std::size_t headers = 0, records = 0;
                while (std::getline(output, line)) {
                    if (line.empty()) continue;
                    if (line.front() == '#') {
                        ++headers;
                        EXPECT_EQ(line == "# existing header", rootHasFile);
                    } else {
                        ++records;
                    }
                }
                EXPECT_EQ(headers, 1u);
                EXPECT_EQ(records, 2u);
                if (!rootHasFile) {
                    std::ifstream sentinel(peer + ".loss");
                    EXPECT_TRUE(std::getline(sentinel, line));
                    EXPECT_EQ(line, "# existing header");
                    EXPECT_FALSE(std::getline(sentinel, line));
                } else {
                    EXPECT_FALSE(std::filesystem::exists(peer + ".loss"));
                }
            }
        }
    }

    TEST_F(LossDataSinkTest, OutputInspectionFailureIsCollective) {
        const int rank       = ippl::Comm->rank();
        const int owner      = ippl::Comm->size() > 1 ? 1 : 0;
        const auto directory = temporaryDirectory("inspection-failure");
        if (rank == 0) {
            // ELOOP is a deterministic stat() error on both Linux and macOS.
            // A missing parent or a regular-file parent can instead be reported
            // as an ordinary absent file by std::filesystem::exists().
            std::filesystem::create_symlink("loop", directory + "/loop");
        }
        ippl::Comm->barrier();
        for (const bool hdf5 : {false, true}) {
            const auto suffix = hdf5 ? "-h5" : "-ascii";
            LossDataSink sink(directory + "/loop/output" + suffix, hdf5);
            if (rank != 0) sink.outputName_m = directory + "/peer-view" + suffix;
            if (rank == owner) {
                sink.addParticle(makeParticle(1, makeVector(0, 0, 0), makeVector(0, 0, 1)));
            }
            // Even ranks whose local metadata inspection would succeed must
            // receive rank 0's failure before opening a file or entering I/O.
            EXPECT_THROW(sink.save(1, OpalData::OpenMode::APPEND), GeneralOpalException);
        }
        if (rank == 0) {
            EXPECT_FALSE(std::filesystem::exists(directory + "/peer-view-ascii.loss"));
            EXPECT_FALSE(std::filesystem::exists(directory + "/peer-view-h5.h5"));
        }
    }

    TEST_F(LossDataSinkTest, AddParticleRejectsTurnInformationAfterPlainParticle) {
        LossDataSink sink;

        sink.addParticle(makeParticle(1, makeVector(0.0, 0.0, 0.0), makeVector(0.0, 0.0, 1.0)));

        EXPECT_THROW(
                sink.addParticle(
                        makeParticle(2, makeVector(0.0, 0.0, 0.0), makeVector(0.0, 0.0, 1.0)),
                        std::make_pair(3, static_cast<short>(4))),
                GeneralOpalException);
    }

    TEST_F(LossDataSinkTest, AddParticleRejectsPlainParticleAfterTurnInformation) {
        LossDataSink sink;

        sink.addParticle(
                makeParticle(1, makeVector(0.0, 0.0, 0.0), makeVector(0.0, 0.0, 1.0)),
                std::make_pair(3, static_cast<short>(4)));

        EXPECT_THROW(
                sink.addParticle(
                        makeParticle(2, makeVector(0.0, 0.0, 0.0), makeVector(0.0, 0.0, 1.0))),
                GeneralOpalException);
    }

    TEST_F(LossDataSinkTest, ComputeStatisticsSingleParticle) {
        LossDataSink sink;

        const Vector_t<double, 3> r = makeVector(1.0, -2.0, 3.0);
        const Vector_t<double, 3> p = makeVector(0.1, -0.2, 4.0);

        sink.addParticle(makeParticle(1, r, p, 5.0, -2.0e-17, 0.51099895));

        const auto stats = sink.computeStatistics(1);

        ASSERT_EQ(stats.size(), 1u);

        const SetStatistics& stat = *stats.begin();

        EXPECT_EQ(stat.nTotal_m, 1u);

        EXPECT_DOUBLE_EQ(stat.rmean_m(0), 1.0);
        EXPECT_DOUBLE_EQ(stat.rmean_m(1), -2.0);
        EXPECT_DOUBLE_EQ(stat.rmean_m(2), 3.0);

        EXPECT_DOUBLE_EQ(stat.pmean_m(0), 0.1);
        EXPECT_DOUBLE_EQ(stat.pmean_m(1), -0.2);
        EXPECT_DOUBLE_EQ(stat.pmean_m(2), 4.0);

        EXPECT_DOUBLE_EQ(stat.rrms_m(0), 0.0);
        EXPECT_DOUBLE_EQ(stat.rrms_m(1), 0.0);
        EXPECT_DOUBLE_EQ(stat.rrms_m(2), 0.0);

        EXPECT_DOUBLE_EQ(stat.prms_m(0), 0.0);
        EXPECT_DOUBLE_EQ(stat.prms_m(1), 0.0);
        EXPECT_DOUBLE_EQ(stat.prms_m(2), 0.0);

        EXPECT_DOUBLE_EQ(stat.tmean_m, 5.0);
        EXPECT_DOUBLE_EQ(stat.trms_m, 0.0);

        EXPECT_DOUBLE_EQ(stat.totalCharge_m, -2.0e-17);
        EXPECT_DOUBLE_EQ(stat.totalMass_m, 0.51099895);
    }

    TEST_F(LossDataSinkTest, MaxRUsesMaximumAbsoluteExtent) {
        LossDataSink sink;

        sink.addParticle(makeParticle(1, makeVector(-2.0, 5.0, -7.0), makeVector(0.0, 0.0, 1.0)));

        sink.addParticle(makeParticle(2, makeVector(1.0, -6.0, 4.0), makeVector(0.0, 0.0, 1.0)));

        const auto stats = sink.computeStatistics(1);

        ASSERT_EQ(stats.size(), 1u);

        const SetStatistics& stat = *stats.begin();

        EXPECT_DOUBLE_EQ(stat.rmin_m(0), -2.0);
        EXPECT_DOUBLE_EQ(stat.rmax_m(0), 1.0);
        EXPECT_DOUBLE_EQ(stat.maxR_m(0), 2.0);

        EXPECT_DOUBLE_EQ(stat.rmin_m(1), -6.0);
        EXPECT_DOUBLE_EQ(stat.rmax_m(1), 5.0);
        EXPECT_DOUBLE_EQ(stat.maxR_m(1), 6.0);

        EXPECT_DOUBLE_EQ(stat.rmin_m(2), -7.0);
        EXPECT_DOUBLE_EQ(stat.rmax_m(2), 4.0);
        EXPECT_DOUBLE_EQ(stat.maxR_m(2), 7.0);
    }

    TEST_F(LossDataSinkTest, MeanAndRmsTimeAreComputedCorrectly) {
        LossDataSink sink;

        sink.addParticle(
                makeParticle(1, makeVector(0.0, 0.0, 0.0), makeVector(0.0, 0.0, 1.0), 1.0));

        sink.addParticle(
                makeParticle(2, makeVector(0.0, 0.0, 0.0), makeVector(0.0, 0.0, 1.0), 3.0));

        const auto stats = sink.computeStatistics(1);

        ASSERT_EQ(stats.size(), 1u);

        const SetStatistics& stat = *stats.begin();

        EXPECT_DOUBLE_EQ(stat.tmean_m, 2.0);
        EXPECT_DOUBLE_EQ(stat.trms_m, 1.0);
    }

    TEST_F(LossDataSinkTest, StdKineticEnergyIsStableForIdenticalParticles) {
        LossDataSink sink;

        const Vector_t<double, 3> r = makeVector(0.0, 0.0, 0.0);
        const Vector_t<double, 3> p = makeVector(0.0, 0.0, 13.87990113);

        constexpr std::size_t numParticles = 10000;

        for (std::size_t i = 0; i < numParticles; ++i) {
            sink.addParticle(makeParticle(i, r, p, 1.0, -1.5e-17, 0.51099895));
        }

        const auto stats = sink.computeStatistics(1);

        ASSERT_EQ(stats.size(), 1u);

        const SetStatistics& stat = *stats.begin();

        EXPECT_EQ(stat.nTotal_m, numParticles);
        EXPECT_NEAR(stat.meanKineticEnergy_m, 6.6, 1.0e-6);
        EXPECT_NEAR(stat.stdKineticEnergy_m, 0.0, 1.0e-12);
    }

    TEST_F(LossDataSinkTest, SplitSetsClearsPreviousStateForSingleSet) {
        LossDataSink sink;

        sink.startSet_m = {0, 1, 2};

        sink.addParticle(
                makeParticle(1, makeVector(0.0, 0.0, 0.0), makeVector(0.0, 0.0, 1.0), 1.0));

        sink.splitSets(1);

        EXPECT_TRUE(sink.startSet_m.empty());
    }

    TEST_F(LossDataSinkTest, SplitSetsCreatesMonotonicBoundaries) {
        LossDataSink sink;

        sink.addParticle(
                makeParticle(1, makeVector(0.0, 0.0, 0.0), makeVector(0.0, 0.0, 1.0), 0.0));

        sink.addParticle(
                makeParticle(2, makeVector(0.0, 0.0, 0.0), makeVector(0.0, 0.0, 1.0), 1.0));

        sink.addParticle(
                makeParticle(3, makeVector(0.0, 0.0, 0.0), makeVector(0.0, 0.0, 1.0), 10.0));

        sink.addParticle(
                makeParticle(4, makeVector(0.0, 0.0, 0.0), makeVector(0.0, 0.0, 1.0), 11.0));

        sink.splitSets(2);

        ASSERT_EQ(sink.startSet_m.size(), 3u);

        EXPECT_EQ(sink.startSet_m.front(), 0u);
        EXPECT_EQ(sink.startSet_m.back(), sink.particles_m.size());

        EXPECT_LE(sink.startSet_m[0], sink.startSet_m[1]);
        EXPECT_LE(sink.startSet_m[1], sink.startSet_m[2]);

        EXPECT_EQ(sink.startSet_m[1], 2u);
    }

    TEST_F(LossDataSinkTest, KineticEnergyUsesParticleMass) {
        LossDataSink sink;

        const auto r = makeVector(0.0, 0.0, 0.0);
        const auto p = makeVector(0.0, 0.0, 13.87990113);

        sink.addParticle(makeParticle(1, r, p, 1.0, -1.0e-17, 0.51099895));

        const auto stats = sink.computeStatistics(1);
        ASSERT_EQ(stats.size(), 1u);

        const SetStatistics& stat = *stats.begin();

        EXPECT_NEAR(stat.meanKineticEnergy_m, 6.6, 1.0e-6);
        EXPECT_NEAR(stat.totalMass_m, 0.51099895, 1.0e-12);
    }

    TEST_F(LossDataSinkTest, BufferedRetryAfterFailedReplacement) {
        namespace fs         = std::filesystem;
        const auto directory = temporaryDirectory("retry");
        const auto base      = directory + "/monitor";
        const auto path      = base + ".h5";
        if (!ippl::Comm->rank()) {
            // A directory at the destination forces the final rename to fail.
            fs::create_directory(path);
        }
        ippl::Comm->barrier();
        LossDataSink sink(base, true);
        const auto r = makeVector(1., 2., 3.);
        const auto p = makeVector(4., 5., 6.);
        sink.addReferenceParticle(r, p, 2.e-9, 0.75, 7);
        if (ippl::Comm->rank() == ippl::Comm->size() - 1)
            sink.addParticle(makeParticle(42, r, p, 1.e-9));
        EXPECT_THROW(sink.save(1, OpalData::OpenMode::WRITE), GeneralOpalException);
        ippl::Comm->barrier();
        if (!ippl::Comm->rank()) {
            EXPECT_TRUE(fs::is_directory(path));
            for (const auto& entry : fs::directory_iterator(directory))
                EXPECT_EQ(entry.path(), fs::path(path));
            fs::remove(path);
            std::ofstream(path + ".new") << "unrelated";
        }
        ippl::Comm->barrier();
        sink.save(1, OpalData::OpenMode::WRITE);
        EXPECT_EQ(readGlobalTrackSteps(path), (std::vector<std::int64_t>{7}));
        std::string contents;
        std::ifstream(path + ".new") >> contents;
        EXPECT_EQ(contents, "unrelated");
    }

    TEST_F(LossDataSinkTest, BufferedLossSchemaAppendAndRewind) {
        const auto base = temporaryDirectory("buffered") + "/monitor";
        const auto path = base + ".h5";
        LossDataSink sink(base, true);
        const auto r  = makeVector(1., 2., 3.);
        const auto p  = makeVector(4., 5., 6.);
        const auto id = std::int64_t{1} << 40;
        auto save     = [&](int step, bool extended, OpalData::OpenMode mode) {
            sink.addReferenceParticle(r, p, 2.e-9, 0.75, step);
            if (ippl::Comm->rank() == ippl::Comm->size() - 1) {
                auto particle = makeParticle(id + step, r, p, 1.e-9);
                if (extended) {
                    particle.setPol(makeVector(.25, .5, -.25));
                    sink.addParticle(particle, std::pair<int, short>{7, 2});
                } else {
                    sink.addParticle(particle);
                }
            }
            sink.save(1, mode);
        };
        save(4, false, OpalData::OpenMode::WRITE);
        save(8, true, OpalData::OpenMode::APPEND);
        LossDataSink::rewindH5ToGlobalTrackStep(path, 8);
        save(9, true, OpalData::OpenMode::APPEND);
        EXPECT_EQ(readGlobalTrackSteps(path), (std::vector<std::int64_t>{4, 9}));

        ippl::IOReader reader(path, ippl::Comm->getCommunicator());
        reader.open();
        const auto header = reader.fileAttributes();
        EXPECT_EQ(std::get<std::string>(header.at("RefPartPUnit")), "#beta#gamma");
        EXPECT_EQ(header.size(), 32u);
        for (int step : {0, 1}) {
            auto attrs = reader.stepAttributes(step);
            EXPECT_EQ(attrs.size(), 18u);
            const auto particles = reader.inspect(step).particles.at(0);
            EXPECT_EQ(particles.count, 1u);
            EXPECT_EQ(particles.records.size(), step ? 15 : 10);
            auto integer = [&](const char* name) {
                return reader.readParticleComponent<std::int64_t>(step, "particles", name, "", 0, 1)
                        .at(0);
            };
            auto real = [&](const char* name) {
                return reader.readParticleComponent<double>(step, "particles", name, "", 0, 1)
                        .at(0);
            };
            EXPECT_EQ(integer("id"), id + (step ? 9 : 4));
            EXPECT_EQ(std::get<std::vector<double>>(attrs.at("RefPartR")).at(1), 2.);
            for (auto [name, expected] : std::vector<std::pair<const char*, double>>{
                         {"x", 1.},
                         {"y", 2.},
                         {"z", 3.},
                         {"px", 4.},
                         {"py", 5.},
                         {"pz", 6.},
                         {"q", -1.e-17},
                         {"m", .51099895},
                         {"time", 1.e-9}}) {
                EXPECT_EQ(real(name), expected) << name;
            }
            if (step) {
                EXPECT_EQ(real("polz"), -.25);
                EXPECT_EQ(integer("turn"), 7);
                EXPECT_EQ(integer("bunchNumber"), 2);
            }
        }
        reader.close();
    }

    TEST_F(LossDataSinkTest, RewindH5RemovesCheckpointAndLaterStepsBeforeAppend) {
        const std::string fileName = temporaryDirectory("checkpoint-rewind") + "/monitor.h5";
        writeGlobalTrackSteps(fileName, {4, 8, 12});

        LossDataSink::rewindH5ToGlobalTrackStep(fileName, 8);
        EXPECT_EQ(readGlobalTrackSteps(fileName), std::vector<std::int64_t>({4}));

        appendGlobalTrackStep(fileName, 8);
        EXPECT_EQ(readGlobalTrackSteps(fileName), std::vector<std::int64_t>({4, 8}));

        // Restarting from the same checkpoint again removes the abandoned replacement
        // before appending it once more, so repeated restart cannot accumulate duplicates.
        LossDataSink::rewindH5ToGlobalTrackStep(fileName, 8);
        EXPECT_EQ(readGlobalTrackSteps(fileName), std::vector<std::int64_t>({4}));
        appendGlobalTrackStep(fileName, 8);
        EXPECT_EQ(readGlobalTrackSteps(fileName), std::vector<std::int64_t>({4, 8}));
    }

    TEST_F(LossDataSinkTest, RewindH5KeepsEveryStepBeforeCheckpoint) {
        const std::string fileName = temporaryDirectory("checkpoint-keep-all") + "/monitor.h5";
        writeGlobalTrackSteps(fileName, {2, 5});

        LossDataSink::rewindH5ToGlobalTrackStep(fileName, 8);

        EXPECT_EQ(readGlobalTrackSteps(fileName), std::vector<std::int64_t>({2, 5}));
    }

    TEST_F(LossDataSinkTest, RewindH5RejectsStepWithoutGlobalTrackStep) {
        const std::string fileName = temporaryDirectory("checkpoint-missing-step") + "/monitor.h5";
        writeGlobalTrackSteps(fileName, {0}, 0, false, true);

        EXPECT_THROW(LossDataSink::rewindH5ToGlobalTrackStep(fileName, 1), GeneralOpalException);
    }

    TEST_F(LossDataSinkTest, RewindH5CompactsPhysicalStorageAcrossRestartCycles) {
        const std::string fileName = temporaryDirectory("checkpoint-compaction") + "/monitor.h5";
        constexpr std::size_t payloadSize = 32768;
        writeGlobalTrackSteps(fileName, {4, 8, 12}, payloadSize);
        const auto originalSize = std::filesystem::file_size(fileName);

        LossDataSink::rewindH5ToGlobalTrackStep(fileName, 8);
        const auto firstCompactedSize = std::filesystem::file_size(fileName);
        EXPECT_LT(firstCompactedSize, originalSize);
        EXPECT_EQ(readRootMetadata(fileName), 17);
        EXPECT_EQ(readGlobalTrackSteps(fileName), std::vector<std::int64_t>({4}));

        appendGlobalTrackStep(fileName, 8, payloadSize);
        appendGlobalTrackStep(fileName, 12, payloadSize);
        const auto firstRestartSize = std::filesystem::file_size(fileName);

        LossDataSink::rewindH5ToGlobalTrackStep(fileName, 8);
        const auto secondCompactedSize = std::filesystem::file_size(fileName);
        EXPECT_EQ(secondCompactedSize, firstCompactedSize);

        appendGlobalTrackStep(fileName, 8, payloadSize);
        appendGlobalTrackStep(fileName, 12, payloadSize);
        EXPECT_EQ(std::filesystem::file_size(fileName), firstRestartSize);
        EXPECT_EQ(readGlobalTrackSteps(fileName), std::vector<std::int64_t>({4, 8, 12}));
    }

}  // namespace
