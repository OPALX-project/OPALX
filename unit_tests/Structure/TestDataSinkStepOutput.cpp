//
// Tests of the step output of DataSink: which outputs are due at a step, the moments they read,
// that writeStep() writes handed-in moments instead of computing them again, the phase-space
// dumps of container 0 under C0PSDUMPFREQ, the dumps after the self-field solve of
// SCFIELDDUMPSTEPS, and that every record holds positions relative to its RefPartR.
//
#include <gtest/gtest.h>

#include "Ippl.h"

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "../TemporaryDirectory.h"
#include "Moments/BeamMoments.h"
#include "PartBunch/PartBunch.h"
#include "Structure/Beam.h"
#include "Structure/DataSink.h"
#include "Structure/H5PartWrapperForPT.h"

#include <array>
#include <cstdint>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

extern Inform* gmsg;

namespace {
    using opalx::moments::Moment;
    using Vector = Vector_t<double, 3>;

    class DataSinkStepOutputTest : public ::testing::Test {
    protected:
        static void SetUpTestSuite() {
            int argc    = 0;
            char** argv = nullptr;
            ippl::initialize(argc, argv);
            gmsg = new Inform(nullptr, -1);
        }
        static void TearDownTestSuite() {
            delete gmsg;
            gmsg = nullptr;
            ippl::finalize();
        }

        void SetUp() override {
            directory_m.create("opalx-data-sink-step");
            const auto beam  = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
            auto withSpin    = opalx::test::bunchBeam(*beam, 8);
            auto withoutSpin = withSpin;
            withSpin.hasSpin = true;
            bunch_m          = std::make_unique<PartBunch_t>(
                    std::vector{withoutSpin, withSpin},
                    opalx::spacecharge::CartesianDomainConfig3D{});
            for (const auto& pc : bunch_m->getParticleContainers())
                place(*pc, {1e-3, 2e-3, 3e-3, 6e-3});
        }

        /// Particles at x = @p x [m] moving along z.
        static void place(ParticleContainer_t& pc, const std::vector<double>& x) {
            if (pc.getLocalNum() < x.size()) pc.createParticles(x.size() - pc.getLocalNum());
            auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.R.getView());
            auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.P.getView());
            for (size_t i = 0; i < x.size(); ++i) {
                R(i) = Vector({x[i], 0.0, 0.0});
                P(i) = Vector({0.0, 0.0, 1.0});
            }
            Kokkos::deep_copy(pc.R.getView(), R);
            Kokkos::deep_copy(pc.P.getView(), P);
        }

        /// The data rows of SDDS file @p file, by column name.
        static std::vector<std::map<std::string, double>> readRows(const std::string& file) {
            std::ifstream in(file);
            std::vector<std::string> names;
            std::vector<std::map<std::string, double>> rows;
            bool column = false, data = false;
            for (std::string line; std::getline(in, line);) {
                if (line == "&column") {
                    column = true;
                } else if (const auto at = line.find("name="); column && at != std::string::npos) {
                    names.push_back(line.substr(at + 5, line.find(',') - at - 5));
                    column = false;
                } else if (line == "&data") {
                    data = true;
                } else if (data) {
                    // The parameter values before the rows have fewer fields.
                    std::istringstream tokens(line);
                    std::vector<std::string> values;
                    for (std::string token; tokens >> token;)
                        values.push_back(token);
                    if (values.size() != names.size()) continue;
                    auto& row = rows.emplace_back();
                    for (size_t i = 0; i < names.size(); ++i)
                        row[names[i]] = std::stod(values[i]);
                }
            }
            return rows;
        }

        opalx::test::TemporaryDirectory directory_m;
        std::unique_ptr<PartBunch_t> bunch_m;
    };

    TEST_F(DataSinkStepOutputTest, OutputsAreDueAtTheirCadence) {
        const DataSink sink(
                {.psDumpFreq = 4, .statDumpFreq = 3, .stepInfoFreq = 5, .printRankDistrFreq = 1},
                {}, 1, (directory_m.path() / "due").string(), "test.in");
        std::set<long long> phaseSpace, statistics, stepLine, rankLoad;
        for (long long step = 0; step <= 10; ++step) {
            const auto due = sink.outputsDue(step);
            if (due.phaseSpace) phaseSpace.insert(step);
            if (due.statistics) statistics.insert(step);
            if (due.stepLine) stepLine.insert(step);
            if (due.rankLoad) rankLoad.insert(step);
        }
        // Dumps and the rank load at the last step of each cycle, the step line at its start.
        EXPECT_EQ(phaseSpace, (std::set<long long>{3, 7}));
        EXPECT_EQ(statistics, (std::set<long long>{2, 5, 8}));
        EXPECT_EQ(stepLine, (std::set<long long>{0, 5, 10}));
        EXPECT_EQ(rankLoad, (std::set<long long>{0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10}));

        const DataSink never({}, {}, 1, (directory_m.path() / "never").string(), "test.in");
        for (long long step = 0; step <= 10; ++step) {
            const auto due = never.outputsDue(step);
            EXPECT_FALSE(due.phaseSpace || due.statistics || due.stepLine || due.rankLoad);
        }
    }

    TEST_F(DataSinkStepOutputTest, RequiredMomentsAreWhatComputeProvides) {
        const DataSink sink({}, {}, 2, (directory_m.path() / "moments").string(), "test.in");
        EXPECT_TRUE(sink.requiredMoments({}, false).empty());
        EXPECT_TRUE(sink.requiredMoments({}, true).empty());
        // No phase-space moments without HDF5.
        EXPECT_TRUE(sink.requiredMoments({.phaseSpace = true}, true).empty());
        EXPECT_EQ(sink.requiredMoments({.stepLine = true}, false), Moment::MeanMomentum);

        for (const auto& pc : bunch_m->getParticleContainers()) {
            const auto request = sink.requiredMoments({.statistics = true}, pc->hasSpin());
            EXPECT_EQ(request.contains(Moment::Polarization), pc->hasSpin());
            EXPECT_TRUE(opalx::moments::compute(*pc, request).available().contains(request));
        }
    }

    TEST_F(DataSinkStepOutputTest, WriteStepUsesHandedInMoments) {
        const std::string stem = (directory_m.path() / "write").string();
        DataSink sink({.statDumpFreq = 1}, {}, 2, stem, "test.in");
        auto pc        = bunch_m->getParticleContainer(0);
        const auto due = sink.outputsDue(0);
        ASSERT_TRUE(due.statistics);
        const auto before  = opalx::moments::compute(*pc, sink.requiredMoments(due, false));
        const auto partial = opalx::moments::compute(*pc, Moment::MeanPosition);
        place(*pc, {0.101, 0.102, 0.103, 0.106});

        int fieldCalls        = 0;
        const auto zeroFields = [&fieldCalls] {
            ++fieldCalls;
            return DataSink::ReferenceFields(2);
        };
        sink.writeStep(*bunch_m, {}, {}, zeroFields, 1);
        EXPECT_EQ(fieldCalls, 0);
        sink.writeStep(*bunch_m, due, std::vector{before}, zeroFields, 1);
        sink.writeStep(*bunch_m, due, {}, zeroFields, 1);
        // Moments without what the statistics read are computed again.
        sink.writeStep(*bunch_m, due, std::vector{partial}, zeroFields, 1);
        EXPECT_EQ(fieldCalls, 3);

        const auto rows = readRows(stem + "_c0.stat");
        ASSERT_EQ(rows.size(), 3u);
        EXPECT_NEAR(rows[0].at("mean_x"), 3e-3, 1e-15);
        EXPECT_NEAR(rows[0].at("max_x"), 6e-3, 1e-15);
        for (size_t row : {1, 2}) {
            EXPECT_NEAR(rows[row].at("mean_x"), 0.103, 1e-14);
            EXPECT_NEAR(rows[row].at("max_x"), 0.106, 1e-14);
        }
    }

    // Container 0 is written in the phase-space dumps of the steps C0PSDUMPFREQ selects, the dump
    // after the last step included, for which the rule takes the last step and not the step
    // counter, which is one past it then; the other container in every dump.
    TEST_F(DataSinkStepOutputTest, FirstContainerDumpsFollowC0PsDumpFreq) {
        using Steps        = std::array<h5_ssize_t, 2>;
        const auto dumpsOf = [this](int c0PsDumpFreq, int psDumpFreq) {
            DataSinkOptions options;
            options.enableHDF5     = true;
            options.psDumpFreq     = psDumpFreq;
            options.c0PsDumpFreq   = c0PsDumpFreq;
            const std::string stem = (directory_m.path()
                                      / ("c0-" + std::to_string(c0PsDumpFreq + 1) + "-ps"
                                         + std::to_string(psDumpFreq)))
                                             .string();
            const std::array<std::string, 2> files{stem + "_c0.h5", stem + "_c1.h5"};
            {
                std::vector<std::unique_ptr<H5PartWrapperForPT>> wrappers;
                std::vector<H5PartWrapper*> borrowed;
                for (const std::string& file : files) {
                    wrappers.push_back(
                            std::make_unique<H5PartWrapperForPT>(file, options, H5_O_WRONLY));
                    borrowed.push_back(wrappers.back().get());
                }
                DataSink sink(options, borrowed, 2, stem, "test.in");
                const auto zeroFields = [] {
                    return DataSink::ReferenceFields(2);
                };
                for (long long step = 0; step < 5; ++step) {
                    bunch_m->setGlobalTrackStep(step);
                    sink.writeStep(*bunch_m, sink.outputsDue(step), {}, zeroFields, 1);
                }
                bunch_m->setGlobalTrackStep(5);
                sink.writeLastStep(*bunch_m, zeroFields, 1);
            }
            Steps result{};
            for (std::size_t i = 0; i < files.size(); ++i) {
                auto props    = H5CreateFileProp();
                MPI_Comm comm = ippl::Comm->getCommunicator();
                EXPECT_EQ(H5SetPropFileMPIOCollective(props, &comm), H5_SUCCESS);
                auto file = H5OpenFile(files[i].c_str(), H5_O_RDONLY, props);
                EXPECT_EQ(H5CloseProp(props), H5_SUCCESS);
                result[i] = H5GetNumSteps(file);
                EXPECT_EQ(H5CloseFile(file), H5_SUCCESS);
            }
            return result;
        };
        // PSDUMPFREQ = 2 dumps at steps 1 and 3; the last step, 4, is dumped after the loop, with
        // the step counter at 5. Container 0 at f > 0: steps 3 (f = 4), 1 and 3 (f = 2), none of
        // 1, 3 and 4 (f = 3), 4 (f = 5).
        EXPECT_EQ(dumpsOf(-1, 2), (Steps{3, 3}));
        EXPECT_EQ(dumpsOf(0, 2), (Steps{0, 3}));
        EXPECT_EQ(dumpsOf(4, 2), (Steps{1, 3}));
        EXPECT_EQ(dumpsOf(2, 2), (Steps{2, 3}));
        EXPECT_EQ(dumpsOf(3, 2), (Steps{0, 3}));
        EXPECT_EQ(dumpsOf(5, 2), (Steps{1, 3}));
        // PSDUMPFREQ = 1 dumps at every step, the last one in the loop; container 0 at none.
        EXPECT_EQ(dumpsOf(0, 1), (Steps{0, 5}));
    }

    // Up to and including step SCFIELDDUMPSTEPS every container is written, container 0 also
    // with C0PSDUMPFREQ = 0; -1 writes nothing, and neither does a run without HDF5.
    TEST_F(DataSinkStepOutputTest, SelfFieldDumpsUpToTheirLastStep) {
        const auto dumpsOf = [this](int scFieldDumpSteps) {
            DataSinkOptions options;
            options.enableHDF5       = true;
            options.c0PsDumpFreq     = 0;
            options.scFieldDumpSteps = scFieldDumpSteps;
            const std::string stem =
                    (directory_m.path() / ("sc-" + std::to_string(scFieldDumpSteps + 1))).string();
            const std::array<std::string, 2> files{stem + "_c0.h5", stem + "_c1.h5"};
            {
                std::vector<std::unique_ptr<H5PartWrapperForPT>> wrappers;
                std::vector<H5PartWrapper*> borrowed;
                for (const std::string& file : files) {
                    wrappers.push_back(
                            std::make_unique<H5PartWrapperForPT>(file, options, H5_O_WRONLY));
                    borrowed.push_back(wrappers.back().get());
                }
                DataSink sink(options, borrowed, 2, stem, "test.in");
                for (long long step = 0; step < 4; ++step) {
                    bunch_m->setGlobalTrackStep(step);
                    sink.writeSelfFieldDump(*bunch_m);
                }
            }
            std::array<h5_ssize_t, 2> result{};
            for (std::size_t i = 0; i < files.size(); ++i) {
                auto props    = H5CreateFileProp();
                MPI_Comm comm = ippl::Comm->getCommunicator();
                EXPECT_EQ(H5SetPropFileMPIOCollective(props, &comm), H5_SUCCESS);
                auto file = H5OpenFile(files[i].c_str(), H5_O_RDONLY, props);
                EXPECT_EQ(H5CloseProp(props), H5_SUCCESS);
                result[i] = H5GetNumSteps(file);
                EXPECT_EQ(H5CloseFile(file), H5_SUCCESS);
            }
            return result;
        };
        EXPECT_EQ(dumpsOf(-1), (std::array<h5_ssize_t, 2>{0, 0}));
        EXPECT_EQ(dumpsOf(0), (std::array<h5_ssize_t, 2>{1, 1}));
        EXPECT_EQ(dumpsOf(1), (std::array<h5_ssize_t, 2>{2, 2}));

        DataSink withoutHdf(
                {.scFieldDumpSteps = 3}, {}, 2, (directory_m.path() / "nohdf").string(), "test.in");
        EXPECT_NO_THROW(withoutHdf.writeSelfFieldDump(*bunch_m));
    }

    // Every phase-space record holds positions relative to the RefPartR written with it, both a
    // self-field record of a container whose frame is not yet on its reference particle (step 0
    // of a run from ZSTART = 0: the frame is the beamline frame) and a step dump after
    // updateRefToLabCSTrafo() has moved the frame onto the reference particle.
    TEST_F(DataSinkStepOutputTest, RecordsArePositionsRelativeToRefPartR) {
        if (ippl::Comm->size() != 1) GTEST_SKIP() << "one rank only";
        auto& pc = *bunch_m->getParticleContainer(0);
        {
            auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.R.getView());
            for (size_t i = 0; i < pc.getLocalNum(); ++i)
                R(i)(2) = 1e-3 * static_cast<double>(i);
            Kokkos::deep_copy(pc.R.getView(), R);
        }
        // The frame is the identity, so these are the lab positions.
        std::map<std::int64_t, Vector> lab;
        {
            auto R  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.R.getView());
            auto id = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.ID.getView());
            for (size_t i = 0; i < pc.getLocalNum(); ++i)
                lab[id(i)] = R(i);
        }
        pc.setRefPartR(Vector({1e-4, -2e-4, 8e-3}));
        pc.setRefPartP(Vector({0.0, 0.0, 1.0}));

        DataSinkOptions options;
        options.enableHDF5       = true;
        options.psDumpFreq       = 1;
        options.scFieldDumpSteps = 0;
        const std::string stem   = (directory_m.path() / "relative").string();
        const std::array<std::string, 2> files{stem + "_c0.h5", stem + "_c1.h5"};
        {
            std::vector<std::unique_ptr<H5PartWrapperForPT>> wrappers;
            std::vector<H5PartWrapper*> borrowed;
            for (const std::string& file : files) {
                wrappers.push_back(
                        std::make_unique<H5PartWrapperForPT>(file, options, H5_O_WRONLY));
                borrowed.push_back(wrappers.back().get());
            }
            DataSink sink(options, borrowed, 2, stem, "test.in");
            bunch_m->setGlobalTrackStep(0);
            sink.writeSelfFieldDump(*bunch_m);
            (void)pc.updateRefToLabCSTrafo(1e-12);
            sink.writeStep(
                    *bunch_m, sink.outputsDue(0), {},
                    [] {
                        return DataSink::ReferenceFields(2);
                    },
                    1);
        }

        auto props    = H5CreateFileProp();
        MPI_Comm comm = ippl::Comm->getCommunicator();
        EXPECT_EQ(H5SetPropFileMPIOCollective(props, &comm), H5_SUCCESS);
        auto file = H5OpenFile(files[0].c_str(), H5_O_RDONLY, props);
        EXPECT_EQ(H5CloseProp(props), H5_SUCCESS);
        ASSERT_EQ(H5GetNumSteps(file), 2);
        for (h5_int64_t step = 0; step < 2; ++step) {
            SCOPED_TRACE(step);
            EXPECT_EQ(H5SetStep(file, step), H5_SUCCESS);
            h5_float64_t reference[3]{};
            EXPECT_EQ(H5ReadStepAttribFloat64(file, "RefPartR", reference), H5_SUCCESS);
            const h5_ssize_t count = H5PartGetNumParticles(file);
            ASSERT_EQ(count, static_cast<h5_ssize_t>(lab.size()));
            std::vector<h5_int64_t> ids(count);
            std::array<std::vector<h5_float64_t>, 3> r;
            EXPECT_EQ(H5PartReadDataInt64(file, "id", ids.data()), H5_SUCCESS);
            const std::array<const char*, 3> names{"x", "y", "z"};
            for (unsigned d = 0; d < 3; ++d) {
                r[d].resize(count);
                EXPECT_EQ(H5PartReadDataFloat64(file, names[d], r[d].data()), H5_SUCCESS);
            }
            for (h5_ssize_t i = 0; i < count; ++i) {
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_NEAR(reference[d] + r[d][i], lab.at(ids[i])(d), 1e-15)
                            << "id " << ids[i] << " d " << d;
                }
            }
            h5_float64_t centroid[3]{};
            EXPECT_EQ(H5ReadStepAttribFloat64(file, "centroid", centroid), H5_SUCCESS);
            EXPECT_NEAR(centroid[2], 1.5e-3 - 8e-3, 1e-15);
        }
        EXPECT_EQ(H5CloseFile(file), H5_SUCCESS);
    }
}  // namespace
