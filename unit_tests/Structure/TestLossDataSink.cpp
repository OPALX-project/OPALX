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
 * 1. Basic statistics
 *    - total particle count
 *    - centroids in position and momentum
 *    - RMS position and momentum
 *    - total charge and total mass
 *
 * 2. Time statistics
 *    - mean particle time
 *    - RMS particle time
 *
 * 3. Spatial extent statistics
 *    - rmin / rmax are computed correctly
 *    - maxR uses the maximum absolute position extent
 *
 * 4. Energy statistics
 *    - mean kinetic energy is computed from particle momentum and mass
 *    - kinetic-energy RMS is stable for identical particle energies
 *
 * 9. Rank-local idle-sink cleanup (also run by TestLossDataSinkMPI)
 *    - normal destruction and exception unwinding require no peer participation
 *    - ASCII and HDF5-configured sinks that have not opened files are covered
 *
 * 10. Collective output creation (also run by TestLossDataSinkMPI)
 *    - asymmetric metadata views cannot change collective header ordering
 *    - append preserves the existing header across repeated flushes
 *    - rank 0 filesystem inspection errors reach all ranks before output opens
 *    - the turn of a row added on rank 1 reaches the ASCII file of rank 0
 *
 * 11. Turns
 *    - the turn of each row is in the H5 dataset turn and the last ASCII column
 *    - one H5 step per turn number that has rows, with the statistics of its rows only
 *    - rows added in mixed turn order are grouped by turn and keep their order; ASCII keeps
 *      the order of adding
 *    - a step gets the first reference row of its turn, or no reference attributes
 *    - a turn with rows on one rank only is one step on every rank (also run by
 *      TestLossDataSinkMPI)
 *
 * ---------------------------------------------------------------------------
 * Notes
 * ---------------------------------------------------------------------------
 *
 * - The sinks compute no percentiles (the constructor default), so these tests
 *   focus on the core LossDataSink statistics and do not depend on percentile
 *   histogram behavior.
 *
 * - The tests initialize IPPL in SetUpTestSuite(), because LossDataSink uses
 *   ippl::Comm reductions and barriers even in single-rank unit tests.
 *
 * - The private/public macro is used only to test internal bookkeeping that is
 *   not exposed through the public interface.
 */

#include <gtest/gtest.h>
#include <unistd.h>

#include "Ippl.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#define private public
#include "Structure/LossDataSink.h"
#undef private

#include "Utilities/GeneralOpalException.h"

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

        void TearDown() override {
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

        /// @brief The int64 dataset @p name of each step of the H5 file @p fileName.
        static std::vector<std::vector<h5_int64_t>> readInt64Steps(
                const std::string& fileName, const char* name) {
            const h5_file_t file = H5OpenFile(fileName.c_str(), H5_O_RDONLY, H5_PROP_DEFAULT);
            std::vector<std::vector<h5_int64_t>> steps(
                    std::max<h5_int64_t>(0, H5GetNumSteps(file)));
            for (std::size_t step = 0; step < steps.size(); ++step) {
                H5SetStep(file, static_cast<h5_int64_t>(step));
                steps[step].resize(std::max<h5_ssize_t>(0, H5PartGetNumParticles(file)));
                if (!steps[step].empty()) H5PartReadDataInt64(file, name, steps[step].data());
            }
            H5CloseFile(file);
            return steps;
        }

        /**
         * @brief The step attribute @p name, of @p size values of type @p T (double or
         *        h5_int64_t), of each step of the H5 file @p fileName; empty for a step without it.
         */
        template <typename T>
        static std::vector<std::vector<T>> readStepAttribute(
                const std::string& fileName, const char* name, std::size_t size) {
            const h5_file_t file = H5OpenFile(fileName.c_str(), H5_O_RDONLY, H5_PROP_DEFAULT);
            std::vector<std::vector<T>> steps(std::max<h5_int64_t>(0, H5GetNumSteps(file)));
            for (std::size_t step = 0; step < steps.size(); ++step) {
                H5SetStep(file, static_cast<h5_int64_t>(step));
                if (H5HasStepAttrib(file, name) <= 0) continue;
                steps[step].resize(size);
                if constexpr (std::is_same_v<T, double>) {
                    H5ReadStepAttribFloat64(file, name, steps[step].data());
                } else {
                    H5ReadStepAttribInt64(file, name, steps[step].data());
                }
            }
            H5CloseFile(file);
            return steps;
        }

        /// @brief The string file attribute @p name of the H5 file @p fileName.
        static std::string readFileAttribute(const std::string& fileName, const char* name) {
            const h5_file_t file = H5OpenFile(fileName.c_str(), H5_O_RDONLY, H5_PROP_DEFAULT);
            char value[64]       = {};
            H5ReadFileAttribString(file, name, value);
            H5CloseFile(file);
            return value;
        }

        /// @brief The rows of the ASCII file @p fileName after its header line, split at blanks.
        static std::vector<std::vector<std::string>> readAsciiRows(const std::string& fileName) {
            std::ifstream input(fileName);
            std::vector<std::vector<std::string>> rows;
            std::string line;
            while (std::getline(input, line)) {
                if (line.empty() || line.front() == '#') continue;
                std::istringstream columns(line);
                rows.emplace_back();
                for (std::string column; columns >> column;)
                    rows.back().push_back(column);
            }
            return rows;
        }

    private:
        inline static std::unique_ptr<Inform> message_m;
        inline static Inform* savedMessage_m = nullptr;
        std::vector<std::string> temporaryDirectories_m;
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
            if (rank < 2) EXPECT_EQ(completed, 1);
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
            if (rank < 2) EXPECT_EQ(caught, 1);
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
            // The rows carry the turns 4 and 5. On two ranks rank 1 adds them, so their turns
            // must reach rank 0 with the rows.
            for (int batch = 0; batch < 2; ++batch) {
                if (rank == owner) {
                    sink.addParticle(
                            makeParticle(batch + 1, makeVector(batch, 0, 0), makeVector(0, 0, 1)),
                            batch + 4);
                }
                sink.save(true);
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
                        EXPECT_EQ(
                                std::stoll(line.substr(line.find_last_of(' ') + 1)),
                                static_cast<long long>(4 + records));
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
            EXPECT_THROW(sink.save(true), GeneralOpalException);
        }
        if (rank == 0) {
            EXPECT_FALSE(std::filesystem::exists(directory + "/peer-view-ascii.loss"));
            EXPECT_FALSE(std::filesystem::exists(directory + "/peer-view-h5.h5"));
        }
    }

    TEST_F(LossDataSinkTest, ComputeStatisticsSingleParticle) {
        LossDataSink sink;

        const Vector_t<double, 3> r = makeVector(1.0, -2.0, 3.0);
        const Vector_t<double, 3> p = makeVector(0.1, -0.2, 4.0);

        sink.addParticle(makeParticle(1, r, p, 5.0, -2.0e-17, 0.51099895));

        const auto stats = sink.computeStatistics();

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

        const auto stats = sink.computeStatistics();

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

        const auto stats = sink.computeStatistics();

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

        const auto stats = sink.computeStatistics();

        ASSERT_EQ(stats.size(), 1u);

        const SetStatistics& stat = *stats.begin();

        EXPECT_EQ(stat.nTotal_m, numParticles);
        EXPECT_NEAR(stat.meanKineticEnergy_m, 6.6, 1.0e-6);
        EXPECT_NEAR(stat.stdKineticEnergy_m, 0.0, 1.0e-12);
    }

    TEST_F(LossDataSinkTest, KineticEnergyUsesParticleMass) {
        LossDataSink sink;

        const auto r = makeVector(0.0, 0.0, 0.0);
        const auto p = makeVector(0.0, 0.0, 13.87990113);

        sink.addParticle(makeParticle(1, r, p, 1.0, -1.0e-17, 0.51099895));

        const auto stats = sink.computeStatistics();
        ASSERT_EQ(stats.size(), 1u);

        const SetStatistics& stat = *stats.begin();

        EXPECT_NEAR(stat.meanKineticEnergy_m, 6.6, 1.0e-6);
        EXPECT_NEAR(stat.totalMass_m, 0.51099895, 1.0e-12);
    }

    // Proves that the turn given with each row comes back with that row, in the H5 dataset turn
    // (unit "1") and in the last ASCII column after the polarization, and that a row added
    // without a turn has 0.
    TEST_F(LossDataSinkTest, TurnOfEachRowIsWritten) {
        const auto directory                               = temporaryDirectory("turns");
        const std::map<long long, long long> expectedTurns = {{1, 0}, {2, 3}, {3, 7}, {4, 0}};
        for (const bool hdf5 : {true, false}) {
            LossDataSink sink(directory + "/monitor", hdf5);
            sink.addParticle(makeParticle(1, makeVector(0, 0, 0), makeVector(0, 0, 1)), 0);
            sink.addParticle(makeParticle(2, makeVector(0, 0, 0), makeVector(0, 0, 1)), 3);
            sink.addParticle(
                    OpalParticle(
                            3, makeVector(0, 0, 0), makeVector(0, 0, 1), 0.0, -1.0e-17, 0.51099895,
                            makeVector(0, 0, 1)),
                    7);
            sink.addParticle(makeParticle(4, makeVector(0, 0, 0), makeVector(0, 0, 1)));
            sink.save(false);
        }

        // One H5 step per turn: 0, 3 and 7.
        const auto ids   = readInt64Steps(directory + "/monitor.h5", "id");
        const auto turns = readInt64Steps(directory + "/monitor.h5", "turn");
        ASSERT_EQ(ids.size(), 3u);
        ASSERT_EQ(turns.size(), 3u);
        std::map<long long, long long> h5Turns;
        for (std::size_t step = 0; step < ids.size(); ++step) {
            ASSERT_EQ(ids[step].size(), turns[step].size());
            for (std::size_t i = 0; i < ids[step].size(); ++i)
                h5Turns[ids[step][i]] = turns[step][i];
        }
        EXPECT_EQ(h5Turns, expectedTurns);
        EXPECT_EQ(readFileAttribute(directory + "/monitor.h5", "turnUnit"), "1");

        // x y z px py pz id time polx poly polz turn
        std::map<long long, long long> asciiTurns;
        for (const auto& row : readAsciiRows(directory + "/monitor.loss")) {
            ASSERT_EQ(row.size(), 12u);
            asciiTurns[std::stoll(row[6])] = std::stoll(row.back());
        }
        EXPECT_EQ(asciiTurns, expectedTurns);
    }

    // Proves that the rows with the turns 0, 0, 2, 2, 2 give two H5 steps, none for turn 1, each
    // with exactly its rows and its turn, and with the statistics of its rows only: the rows are
    // at x = 1 to 5 m, so the centroid is at x = 1.5 m in turn 0 and 4 m in turn 2.
    TEST_F(LossDataSinkTest, OneStepPerTurnNumber) {
        const auto directory = temporaryDirectory("turn-steps");
        LossDataSink sink(directory + "/monitor", true);
        const std::vector<long long> turns = {0, 0, 2, 2, 2};
        for (std::size_t i = 0; i < turns.size(); ++i) {
            sink.addParticle(
                    makeParticle(i + 1, makeVector(i + 1.0, 0, 0), makeVector(0, 0, 1)), turns[i]);
        }
        sink.save(false);

        const std::string fileName                               = directory + "/monitor.h5";
        const std::vector<std::vector<h5_int64_t>> expectedIds   = {{1, 2}, {3, 4, 5}};
        const std::vector<std::vector<h5_int64_t>> expectedTurns = {{0, 0}, {2, 2, 2}};
        EXPECT_EQ(readInt64Steps(fileName, "id"), expectedIds);
        EXPECT_EQ(readInt64Steps(fileName, "turn"), expectedTurns);
        const std::vector<std::vector<double>> expectedCentroids = {{1.5, 0, 0}, {4, 0, 0}};
        EXPECT_EQ(readStepAttribute<double>(fileName, "centroid", 3), expectedCentroids);
    }

    // Proves that rows added in the turn order 2, 0, 2, 0 go to the steps of the turns 0 and 2
    // and keep their order inside a step, while the ASCII file keeps the order of adding.
    TEST_F(LossDataSinkTest, RowsInMixedTurnOrderAreGroupedByTurn) {
        const auto directory = temporaryDirectory("mixed-turns");
        for (const bool hdf5 : {true, false}) {
            LossDataSink sink(directory + "/monitor", hdf5);
            const std::vector<long long> turns = {2, 0, 2, 0};
            for (std::size_t i = 0; i < turns.size(); ++i) {
                sink.addParticle(
                        makeParticle(i + 1, makeVector(0, 0, 0), makeVector(0, 0, 1)), turns[i]);
            }
            sink.save(false);
        }

        const std::vector<std::vector<h5_int64_t>> expectedIds   = {{2, 4}, {1, 3}};
        const std::vector<std::vector<h5_int64_t>> expectedTurns = {{0, 0}, {2, 2}};
        EXPECT_EQ(readInt64Steps(directory + "/monitor.h5", "id"), expectedIds);
        EXPECT_EQ(readInt64Steps(directory + "/monitor.h5", "turn"), expectedTurns);
        std::vector<std::string> asciiIds;
        for (const auto& row : readAsciiRows(directory + "/monitor.loss"))
            asciiIds.push_back(row[6]);
        EXPECT_EQ(asciiIds, (std::vector<std::string>{"1", "2", "3", "4"}));
    }

    // Proves that a step gets the attributes of the first reference row with its turn and none if
    // no reference row has its turn: reference rows of the turns 2, 0 and 2 at the path lengths
    // 20, 1 and 21 m, rows of the turns 0, 1 and 2.
    TEST_F(LossDataSinkTest, StepGetsTheReferenceRowOfItsTurn) {
        const auto directory = temporaryDirectory("turn-references");
        LossDataSink sink(directory + "/monitor", true);
        for (const auto& [spos, turn] :
             std::vector<std::pair<double, long long>>{{20.0, 2}, {1.0, 0}, {21.0, 2}}) {
            sink.addReferenceParticle(
                    makeVector(spos, 0, 0), makeVector(0, 0, spos), 1e-9 * spos, spos, 10 * turn,
                    turn);
        }
        for (long long turn = 0; turn < 3; ++turn) {
            sink.addParticle(
                    makeParticle(turn + 1, makeVector(0, 0, 0), makeVector(0, 0, 1)), turn);
        }
        sink.save(false);

        const std::string fileName = directory + "/monitor.h5";
        EXPECT_EQ(
                readStepAttribute<double>(fileName, "SPOS", 1),
                (std::vector<std::vector<double>>{{1.0}, {}, {20.0}}));
        EXPECT_EQ(
                readStepAttribute<double>(fileName, "TIME", 1),
                (std::vector<std::vector<double>>{{1e-9 * 1.0}, {}, {1e-9 * 20.0}}));
        EXPECT_EQ(
                readStepAttribute<double>(fileName, "RefPartR", 3),
                (std::vector<std::vector<double>>{{1, 0, 0}, {}, {20, 0, 0}}));
        EXPECT_EQ(
                readStepAttribute<double>(fileName, "RefPartP", 3),
                (std::vector<std::vector<double>>{{0, 0, 1}, {}, {0, 0, 20}}));
        EXPECT_EQ(
                readStepAttribute<h5_int64_t>(fileName, "GlobalTrackStep", 1),
                (std::vector<std::vector<h5_int64_t>>{{0}, {}, {20}}));
    }

    // Proves that every rank takes part in the step of a turn that only one rank has rows of, and
    // in no step of a turn that no rank has. On two ranks rank 0 has rows of the turns 0 and 3,
    // rank 1 of the turns 0 and 1; turn 1 gets the reference row of turn 1.
    TEST_F(LossDataSinkTest, TurnOnOneRankOnlyIsOneStep) {
        const int rank       = ippl::Comm->rank();
        const int owner      = ippl::Comm->size() > 1 ? 1 : 0;
        const auto directory = temporaryDirectory("turn-one-rank");
        LossDataSink sink(directory + "/monitor", true);
        sink.addReferenceParticle(makeVector(0, 0, 0), makeVector(0, 0, 1), 0.0, 5.0, 4, 1);
        sink.addParticle(makeParticle(rank + 1, makeVector(0, 0, 0), makeVector(0, 0, 1)), 0);
        if (rank == owner) {
            sink.addParticle(makeParticle(100, makeVector(0, 0, 0), makeVector(0, 0, 1)), 1);
        }
        if (rank == 0) {
            sink.addParticle(makeParticle(300, makeVector(0, 0, 0), makeVector(0, 0, 1)), 3);
        }
        sink.save(false);

        // The reading is collective: every rank opens the file.
        const std::string fileName = directory + "/monitor.h5";
        std::vector<h5_int64_t> firstIds(ippl::Comm->size());
        std::iota(firstIds.begin(), firstIds.end(), 1);
        EXPECT_EQ(
                readInt64Steps(fileName, "id"),
                (std::vector<std::vector<h5_int64_t>>{firstIds, {100}, {300}}));
        EXPECT_EQ(
                readInt64Steps(fileName, "turn"),
                (std::vector<std::vector<h5_int64_t>>{
                        std::vector<h5_int64_t>(firstIds.size(), 0), {1}, {3}}));
        EXPECT_EQ(
                readStepAttribute<double>(fileName, "SPOS", 1),
                (std::vector<std::vector<double>>{{}, {5.0}, {}}));
    }

}  // namespace
