/**
 * @file TestDataSinkChargeDensity.cpp
 * @brief Charge-density snapshots of DataSink: the HDF5 step with its metadata, the text file of
 *        ASCIIDUMP, nothing without HDF5 and ASCIIDUMP, and the one-rank rule with its warning.
 */
#include <gtest/gtest.h>

#include "Ippl.h"

#include "../TemporaryDirectory.h"
#include "PartBunch/CartesianDomain.h"
#include "SpaceCharge/CartesianPIC3D/CartesianPIC3DFieldStorage.h"
#include "Structure/DataSink.h"
#include "Structure/H5PartWrapperForPT.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

extern Inform* gmsg;

namespace {
    using namespace opalx::spacecharge;
    using Vector = Vector_t<double, 3>;

    /// The value the fixture stores at mesh point (i, j, k).
    double valueAt(int i, int j, int k) { return 1.0 + i + 10.0 * j + 100.0 * k; }

    class DataSinkChargeDensityTest : public ::testing::Test {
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
            directory_m.create("opalx-data-sink-rho");
            CartesianDomainConfig3D config;
            config.meshSize = {4, 3, 5};
            domain_m        = std::make_unique<CartesianDomain<double, 3>>(config);
            fields_m        = std::make_unique<CartesianPIC3DFieldStorage<double, 3>>(*domain_m);
            fields_m->initializeFields(PoissonSolverType::None);

            auto& rho       = fields_m->chargeDensity();
            auto host       = Kokkos::create_mirror_view(rho.getView());
            const int halo  = rho.getNghost();
            const auto mesh = rho.getLayout().getLocalNDIndex();
            Kokkos::deep_copy(host, 0.0);
            const int nx = static_cast<int>(mesh[0].length());
            const int ny = static_cast<int>(mesh[1].length());
            const int nz = static_cast<int>(mesh[2].length());
            for (int i = 0; i < nx; ++i)
                for (int j = 0; j < ny; ++j)
                    for (int k = 0; k < nz; ++k)
                        host(i + halo, j + halo, k + halo) = valueAt(i, j, k);
            Kokkos::deep_copy(rho.getView(), host);
        }

        DataSink::ChargeDensitySnapshot snapshot() const {
            DataSink::ChargeDensitySnapshot result;
            result.label          = "interaction_start";
            result.step           = 7;
            result.time           = 1.5e-11;
            result.pathLength     = 0.0123;
            result.frame          = "solve_centroid";
            result.shape          = {4, 3, 5};
            result.origin         = Vector(-1e-3, -2e-3, -3e-3);
            result.spacing        = Vector(1e-4, 2e-4, 3e-4);
            result.lower          = Vector(-1.05e-3, -2.1e-3, -3.15e-3);
            result.upper          = Vector(-0.65e-3, -1.5e-3, -1.65e-3);
            result.particleCount  = 4000;
            result.particleCharge = -1e-12;
            result.mirrorPlaneZ   = 2.5e-3;
            return result;
        }

        std::string stem() const { return (directory_m.path() / "run").string(); }

        /// The lines of text file @p path.
        static std::vector<std::string> lines(const std::filesystem::path& path) {
            std::ifstream in(path);
            std::vector<std::string> result;
            for (std::string line; std::getline(in, line);)
                result.push_back(line);
            return result;
        }

        opalx::test::TemporaryDirectory directory_m;
        std::unique_ptr<CartesianDomain<double, 3>> domain_m;
        std::unique_ptr<CartesianPIC3DFieldStorage<double, 3>> fields_m;
    };

    // With HDF5 and without ASCIIDUMP: one step per snapshot in one file, with the metadata that
    // has a value. Keys without a value here, such as interaction_window_active, are not written.
    TEST_F(DataSinkChargeDensityTest, HdfSnapshotHoldsTheMetadata) {
        if (ippl::Comm->size() != 1) GTEST_SKIP() << "one rank only";
        DataSinkOptions options;
        options.enableHDF5 = true;
        auto wrapper       = std::make_unique<H5PartWrapperForPT>(
                (directory_m.path() / "run.h5").string(), options, H5_O_WRONLY);
        {
            DataSink sink(options, {wrapper.get()}, 1, stem(), "test.in");
            sink.writeChargeDensity(snapshot(), fields_m->chargeDensity());
            auto second         = snapshot();
            second.label        = "later";
            second.mirrorPlaneZ = std::nullopt;
            sink.writeChargeDensity(second, fields_m->chargeDensity());
        }
        const std::string name = stem() + "-RHO_scalar-collwin_vis.h5";
        ASSERT_TRUE(std::filesystem::exists(name));

        auto props    = H5CreateFileProp();
        MPI_Comm comm = ippl::Comm->getCommunicator();
        ASSERT_EQ(H5SetPropFileMPIOCollective(props, &comm), H5_SUCCESS);
        auto file = H5OpenFile(name.c_str(), H5_O_RDONLY, props);
        ASSERT_EQ(H5CloseProp(props), H5_SUCCESS);
        EXPECT_EQ(H5GetNumSteps(file), 2);

        ASSERT_EQ(H5SetStep(file, 0), H5_SUCCESS);
        h5_int64_t step = 0, count = 0;
        h5_int64_t shape[3]{};
        h5_float64_t time = 0, path = 0, charge = 0, plane = 0;
        h5_float64_t origin[3]{}, spacing[3]{};
        char frame[64]{}, kind[64]{}, stage[64]{};
        EXPECT_EQ(H5ReadStepAttribInt64(file, "global_step", &step), H5_SUCCESS);
        EXPECT_EQ(H5ReadStepAttribFloat64(file, "time", &time), H5_SUCCESS);
        EXPECT_EQ(H5ReadStepAttribFloat64(file, "path_length_s", &path), H5_SUCCESS);
        EXPECT_EQ(H5ReadStepAttribInt64(file, "shape", shape), H5_SUCCESS);
        EXPECT_EQ(H5ReadStepAttribFloat64(file, "mesh_origin", origin), H5_SUCCESS);
        EXPECT_EQ(H5ReadStepAttribFloat64(file, "mesh_spacing", spacing), H5_SUCCESS);
        EXPECT_EQ(H5ReadStepAttribString(file, "coordinate_frame", frame), H5_SUCCESS);
        EXPECT_EQ(H5ReadStepAttribString(file, "snapshot_kind", kind), H5_SUCCESS);
        EXPECT_EQ(H5ReadStepAttribString(file, "field_stage", stage), H5_SUCCESS);
        EXPECT_EQ(H5ReadStepAttribInt64(file, "particle_total_num", &count), H5_SUCCESS);
        EXPECT_EQ(H5ReadStepAttribFloat64(file, "particle_total_charge", &charge), H5_SUCCESS);
        EXPECT_EQ(H5ReadStepAttribFloat64(file, "interaction_point_local_z", &plane), H5_SUCCESS);
        EXPECT_EQ(step, 7);
        EXPECT_EQ(time, 1.5e-11);
        EXPECT_EQ(path, 0.0123);
        EXPECT_EQ(shape[0], 4);
        EXPECT_EQ(shape[1], 3);
        EXPECT_EQ(shape[2], 5);
        EXPECT_EQ(origin[2], -3e-3);
        EXPECT_EQ(spacing[1], 2e-4);
        EXPECT_EQ(std::string(frame), "solve_centroid");
        EXPECT_EQ(std::string(kind), "interaction_start");
        EXPECT_EQ(std::string(stage), "normalized_primary_rho_before_solve");
        EXPECT_EQ(count, 4000);
        EXPECT_EQ(charge, -1e-12);
        EXPECT_EQ(plane, 2.5e-3);
        for (const char* key :
             {"interaction_window_active", "interaction_point_s", "ip_element_s_range",
              "particle_mean_r", "particle_mean_s"}) {
            EXPECT_EQ(H5HasStepAttrib(file, key), 0) << key;
        }

        std::vector<h5_float64_t> values(4 * 3 * 5);
        ASSERT_EQ(H5Block3dSetView(file, 0, 3, 0, 2, 0, 4), H5_SUCCESS);
        ASSERT_EQ(H5Block3dReadScalarFieldFloat64(file, "collwin_vis", values.data()), H5_SUCCESS);
        // H5Block stores x fastest.
        for (int k = 0; k < 5; ++k)
            for (int j = 0; j < 3; ++j)
                for (int i = 0; i < 4; ++i)
                    EXPECT_EQ(values[(k * 3 + j) * 4 + i], valueAt(i, j, k)) << i << j << k;

        // The second snapshot has no mirror plane.
        ASSERT_EQ(H5SetStep(file, 1), H5_SUCCESS);
        EXPECT_EQ(H5ReadStepAttribString(file, "snapshot_kind", kind), H5_SUCCESS);
        EXPECT_EQ(std::string(kind), "later");
        EXPECT_EQ(H5HasStepAttrib(file, "interaction_point_local_z"), 0);
        EXPECT_EQ(H5CloseFile(file), H5_SUCCESS);
    }

    // With ASCIIDUMP, also together with HDF5, the snapshot is a text file named by its step.
    TEST_F(DataSinkChargeDensityTest, TextSnapshotWithAsciiDump) {
        if (ippl::Comm->size() != 1) GTEST_SKIP() << "one rank only";
        DataSinkOptions withHdf;
        withHdf.enableHDF5 = true;
        withHdf.asciiDump  = true;
        auto wrapper       = std::make_unique<H5PartWrapperForPT>(
                (directory_m.path() / "run.h5").string(), withHdf, H5_O_WRONLY);
        for (const bool hdf : {false, true}) {
            const std::filesystem::path file =
                    stem() + "-RHO_scalar-collwin_vis-00000" + (hdf ? "8" : "7") + ".dat";
            auto shot = snapshot();
            shot.step = hdf ? 8 : 7;
            if (hdf) {
                DataSink sink(withHdf, {wrapper.get()}, 1, stem(), "test.in");
                EXPECT_TRUE(sink.takesChargeDensity(shot.label, shot.step));
                sink.writeChargeDensity(shot, fields_m->chargeDensity());
            } else {
                DataSink sink({.asciiDump = true}, {}, 1, stem(), "test.in");
                EXPECT_TRUE(sink.takesChargeDensity(shot.label, shot.step));
                sink.writeChargeDensity(shot, fields_m->chargeDensity());
            }
            ASSERT_TRUE(std::filesystem::exists(file)) << file;
            const auto text = lines(file);
            ASSERT_EQ(text.size(), 16u + 4 * 3 * 5) << file;
            EXPECT_EQ(text[0], "# RHO scalar data on grid");
            const std::vector<std::string> keys{
                    "coordinate_frame=solve_centroid",
                    "global_step=" + std::to_string(shot.step),
                    "time=1.5e-11",
                    "path_length_s=0.0123",
                    "snapshot_kind=interaction_start",
                    "mesh_origin=( -0.001 , -0.002 , -0.003 )",
                    "mesh_spacing=( 0.0001 , 0.0002 , 0.0003 )",
                    "field_domain_rmin=( -0.00105 , -0.0021 , -0.00315 )",
                    "field_domain_rmax=( -0.00065 , -0.0015 , -0.00165 )",
                    "particle_total_num=4000",
                    "particle_total_charge=-1e-12",
                    "interaction_point_local_z=0.0025",
                    "field_stage=normalized_primary_rho_before_solve",
                    "i j k x[m] y[m] z[m] normalized_rho"};
            for (std::size_t n = 0; n < keys.size(); ++n)
                EXPECT_EQ(text[2 + n], "# " + keys[n]) << n;
            // Rows run over k fastest; the last is the point (3, 2, 4).
            std::istringstream last(text.back());
            int i = 0, j = 0, k = 0;
            double x = 0, y = 0, z = 0, value = 0;
            last >> i >> j >> k >> x >> y >> z >> value;
            EXPECT_EQ(i, 3);
            EXPECT_EQ(j, 2);
            EXPECT_EQ(k, 4);
            EXPECT_DOUBLE_EQ(z, -3e-3 + 4 * 3e-4);
            EXPECT_EQ(value, valueAt(3, 2, 4));
        }
        EXPECT_FALSE(std::filesystem::exists(stem() + "-RHO_scalar-collwin_vis.h5"));
    }

    // Without HDF5 and ASCIIDUMP no snapshot is taken or written.
    TEST_F(DataSinkChargeDensityTest, NothingWithoutHdfOrAsciiDump) {
        if (ippl::Comm->size() != 1) GTEST_SKIP() << "one rank only";
        DataSink sink({}, {}, 1, stem(), "test.in");
        EXPECT_FALSE(sink.takesChargeDensity("interaction_start", 7));
        sink.writeChargeDensity(snapshot(), fields_m->chargeDensity());
        for (const auto& entry : std::filesystem::recursive_directory_iterator(directory_m.path()))
            EXPECT_EQ(entry.path().string().find("RHO"), std::string::npos) << entry.path();
    }

    // On more than one rank nothing is taken or written; the first refusal of a snapshot that
    // would otherwise be written warns, once. By hand: mpirun -n 2 ./TestDataSinkChargeDensity
    TEST_F(DataSinkChargeDensityTest, NothingIsWrittenOnMoreRanks) {
        if (ippl::Comm->size() != 2) GTEST_SKIP() << "needs two ranks";
        opalx::test::TemporaryDirectory shared;
        shared.create("opalx-data-sink-rho-ranks", ippl::Comm->getCommunicator());
        const std::string stemOnAllRanks = (shared.path() / "run").string();
        const int level                  = ippl::Info->getOutputLevel();
        ippl::Info->setOutputLevel(1);
        std::ostringstream output;
        std::streambuf* const previous = std::cout.rdbuf(output.rdbuf());
        {
            DataSink silent({}, {}, 1, stemOnAllRanks, "test.in");
            EXPECT_FALSE(silent.takesChargeDensity("interaction_start", 7));
            DataSink sink({.asciiDump = true}, {}, 1, stemOnAllRanks, "test.in");
            EXPECT_FALSE(sink.takesChargeDensity("interaction_start", 7));
            EXPECT_FALSE(sink.takesChargeDensity("interaction_start", 8));
            sink.writeChargeDensity(snapshot(), fields_m->chargeDensity());
        }
        std::cout.rdbuf(previous);
        ippl::Info->setOutputLevel(level);
        ippl::Comm->barrier();
        for (const auto& entry : std::filesystem::recursive_directory_iterator(shared.path()))
            EXPECT_EQ(entry.path().string().find("RHO"), std::string::npos) << entry.path();
        const std::string text = output.str();
        const std::string warning =
                "written on one MPI rank only; the snapshot \"interaction_start\" of step 7 is not "
                "written";
        if (ippl::Comm->rank() == 0) {
            EXPECT_NE(text.find(warning), std::string::npos) << text;
            EXPECT_EQ(text.find(warning), text.rfind(warning)) << text;
            EXPECT_EQ(text.find("of step 8"), std::string::npos) << text;
        } else {
            EXPECT_EQ(text.find(warning), std::string::npos) << text;
        }
        ippl::Comm->barrier();
    }

}  // namespace
