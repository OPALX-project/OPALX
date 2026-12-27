//
// Unit tests for BeamBeam HDF5 diagnostics metadata and collective I/O.
//

#include <gtest/gtest.h>
#include <hdf5.h>

#include "PartBunch/CartesianDomain.h"
#include "SpaceCharge/CartesianPIC3D/CartesianPIC3DFieldStorage.h"
#include "Structure/H5BeamBeamDiagnosticsWriter.h"
#include "Utilities/OpalException.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <type_traits>
#include <vector>

TEST(BeamBeamDiagnosticsWriterTest, PreservesPhysicalParticleMeanS) {
    H5BeamBeamDiagnosticsWriter::StepMetadata meta;
    meta.pathLengthS      = 0.0128910489;
    meta.particleMeanR[2] = 0.0133407366;
    meta.particleMeanS    = 0.0133407366;

    EXPECT_DOUBLE_EQ(H5BeamBeamDiagnosticsWriter::normalizeParticleMeanS(meta), meta.particleMeanS);
}

TEST(BeamBeamDiagnosticsWriterTest, CorrectsLegacyDoubleCountedParticleMeanS) {
    H5BeamBeamDiagnosticsWriter::StepMetadata meta;
    meta.pathLengthS      = 0.0128910489;
    meta.particleMeanR[2] = 0.0133407366;
    meta.particleMeanS    = meta.pathLengthS + meta.particleMeanR[2];

    EXPECT_DOUBLE_EQ(
            H5BeamBeamDiagnosticsWriter::normalizeParticleMeanS(meta), meta.particleMeanR[2]);
}

TEST(BeamBeamDiagnosticsWriterTest, PreservesNonFiniteDiagnosticsForCallerVisibility) {
    H5BeamBeamDiagnosticsWriter::StepMetadata meta;
    meta.pathLengthS      = 0.0128910489;
    meta.particleMeanR[2] = 0.0133407366;
    meta.particleMeanS    = std::numeric_limits<double>::quiet_NaN();

    EXPECT_TRUE(std::isnan(H5BeamBeamDiagnosticsWriter::normalizeParticleMeanS(meta)));
}

TEST(BeamBeamDiagnosticsWriterTest, BuildsOneFilePerDiagnosticQuantityName) {
    EXPECT_EQ(
            H5BeamBeamDiagnosticsWriter::makeOutputFileName(
                    "gamma_gamma_pairs", "RHO", "scalar", "beambeam_rho_pre"),
            "data/gamma_gamma_pairs-RHO_scalar-beambeam_rho_pre.h5");
    EXPECT_EQ(
            H5BeamBeamDiagnosticsWriter::makeOutputFileName(
                    "gamma_gamma_pairs", "EF", "vector", "beambeam_e"),
            "data/gamma_gamma_pairs-EF_vector-beambeam_e.h5");
}

namespace {
    // Check the physical HDF5 contract independently of both IPPL and H5hut.
    template <class T, std::size_t N>
    void checkAttribute(
            hid_t object, const char* name, hid_t type, const std::array<T, N>& expected) {
        const auto attr = H5Aopen(object, name, H5P_DEFAULT);
        ASSERT_GE(attr, 0);
        const auto space      = H5Aget_space(attr);
        const auto actualType = H5Aget_type(attr);
        EXPECT_GT(H5Tequal(actualType, type), 0);
        std::array<T, N> actual{};
        if (H5Sget_simple_extent_npoints(space) == N) {
            EXPECT_GE(H5Aread(attr, type, actual.data()), 0);
            EXPECT_EQ(actual, expected) << name;
        } else {
            ADD_FAILURE() << "Unexpected attribute size for " << name;
        }
        H5Tclose(actualType);
        H5Sclose(space);
        H5Aclose(attr);
    }

    void checkText(hid_t object, const char* name, const char* expected) {
        const auto attr = H5Aopen(object, name, H5P_DEFAULT);
        ASSERT_GE(attr, 0);
        const auto type = H5Aget_type(attr);
        EXPECT_EQ(H5Tget_class(type), H5T_STRING);
        std::vector<char> text(H5Aget_storage_size(attr) + 1, 0);
        EXPECT_GE(H5Aread(attr, type, text.data()), 0);
        EXPECT_STREQ(text.data(), expected);
        H5Tclose(type);
        H5Aclose(attr);
    }

    template <class Expected>
    void checkGrid(hid_t step, const char* path, Expected expected) {
        const auto dataset = H5Dopen2(step, path, H5P_DEFAULT);
        ASSERT_GE(dataset, 0) << path;
        const auto type = H5Dget_type(dataset);
        EXPECT_GT(H5Tequal(type, H5T_NATIVE_DOUBLE), 0);
        const auto space = H5Dget_space(dataset);
        std::array<hsize_t, 3> dims{};
        if (H5Sget_simple_extent_ndims(space) == 3) {
            H5Sget_simple_extent_dims(space, dims.data(), nullptr);
        }
        if (dims == std::array<hsize_t, 3>{4, 4, 4}) {
            std::array<double, 64> values{};
            EXPECT_GE(
                    H5Dread(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                            values.data()),
                    0);
            for (int i = 0; i < 64; ++i)
                EXPECT_DOUBLE_EQ(values[i], expected(i % 4, (i / 4) % 4, i / 16))
                        << path << " cell " << i;
        } else {
            ADD_FAILURE() << "Unexpected shape for " << path;
        }
        H5Sclose(space);
        H5Tclose(type);
        H5Dclose(dataset);
    }

    class BeamBeamDiagnosticsIOTest : public ::testing::Test {
    protected:
        static void SetUpTestSuite() {
            int argc    = 0;
            char** argv = nullptr;
            ippl::initialize(argc, argv);
        }
        static void TearDownTestSuite() { ippl::finalize(); }

        void SetUp() override {
            char pattern[64] = "beambeam-diagnostics-XXXXXX";
            if (ippl::Comm->rank() == 0 && !mkdtemp(pattern)) {
                pattern[0] = '\0';
            }
            MPI_Bcast(pattern, sizeof(pattern), MPI_CHAR, 0, ippl::Comm->getCommunicator());
            ASSERT_NE(pattern[0], '\0');
            directory = pattern;
        }
        void TearDown() override {
            ippl::Comm->barrier();
            if (ippl::Comm->rank() == 0 && !directory.empty()) {
                std::filesystem::remove_all(directory);
            }
        }
        opalx::spacecharge::CartesianDomainConfig3D config() const {
            opalx::spacecharge::CartesianDomainConfig3D result;
            result.meshSize      = {4, 4, 4};
            result.decomposition = {true, true, true};
            return result;
        }
        std::filesystem::path directory;
    };

    TEST_F(BeamBeamDiagnosticsIOTest, ScalarOutputAppendsAndPreservesOwnedValues) {
        using namespace opalx::spacecharge;
        CartesianDomain<double, 3> domain(config());
        CartesianPIC3DFieldStorage<double, 3> fields(domain);
        fields.initializeFields(PoissonSolverType::None);
        auto& rho = fields.chargeDensity();
        H5BeamBeamDiagnosticsWriter::StepMetadata meta;
        meta.shape                   = {4, 4, 4};
        meta.spacing                 = {0.25, 0.5, 1.};
        meta.pathLengthS             = 3.;
        meta.particleMeanR           = {0., 0., 5.};
        meta.particleMeanS           = 8.;
        meta.interactionWindowActive = true;
        meta.interactionPointS       = 7.;
        meta.interactionPointLocalZ  = -2.;
        meta.beamBeamSRange          = {6., 8.};
        meta.particleTotalNum        = 1LL << 34;
        meta.particleTotalCharge     = -2.e-9;
        meta.time                    = 1.e-9;
        const auto name              = (directory / "rho.h5").string();
        const auto owned             = rho.getOwned();
        const auto g                 = rho.getNghost();
        auto host                    = Kokkos::create_mirror_view(rho.getView());
        for (int step = 0; step < 2; ++step) {
            Kokkos::deep_copy(host, -999.);
            for (int z = 0; z < int(owned[2].length()); ++z)
                for (int y = 0; y < int(owned[1].length()); ++y)
                    for (int x = 0; x < int(owned[0].length()); ++x)
                        host(x + g, y + g, z + g) = 1000 * step + x + owned[0].first()
                                                    + 10 * (y + owned[1].first())
                                                    + 100 * (z + owned[2].first());
            Kokkos::deep_copy(rho.getView(), host);
            meta.origin     = {-1., 2., 3. + step};
            meta.globalStep = 42 + step;
            if (step) meta.fieldStage = "normalized_primary_rho_before_solve";
            H5BeamBeamDiagnosticsWriter::writeScalarQuantity(name, "collwin_vis", meta, rho);
        }
        const auto file = H5Fopen(name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
        ASSERT_GE(file, 0);
        checkText(file, "OPAL_flavour", "OPALX");
        checkText(file, "diagnostics_kind", "beambeam_field_diagnostics");
        for (int i = 0; i < 2; ++i) {
            const auto step = H5Gopen2(file, i ? "Step#1" : "Step#0", H5P_DEFAULT);
            ASSERT_GE(step, 0);
            checkAttribute(
                    step, "global_step", H5T_NATIVE_INT64, std::array<std::int64_t, 1>{42 + i});
            checkAttribute(step, "shape", H5T_NATIVE_INT64, std::array<std::int64_t, 3>{4, 4, 4});
            checkAttribute(step, "particle_mean_s", H5T_NATIVE_DOUBLE, std::array<double, 1>{5.});
            checkText(step, "snapshot_kind", "active_beambeam");
            checkText(step, "coordinate_frame", "beam");
            checkAttribute(
                    step, "interaction_window_active", H5T_NATIVE_INT64,
                    std::array<std::int64_t, 1>{1});
            checkAttribute(
                    step, "particle_total_num", H5T_NATIVE_INT64,
                    std::array<std::int64_t, 1>{1LL << 34});
            checkAttribute(step, "ip_element_s_range", H5T_NATIVE_DOUBLE, meta.beamBeamSRange);
            checkAttribute(step, "particle_mean_r", H5T_NATIVE_DOUBLE, meta.particleMeanR);
            checkAttribute(step, "time", H5T_NATIVE_DOUBLE, std::array{meta.time});
            checkAttribute(step, "path_length_s", H5T_NATIVE_DOUBLE, std::array{meta.pathLengthS});
            checkAttribute(
                    step, "particle_total_charge", H5T_NATIVE_DOUBLE,
                    std::array{meta.particleTotalCharge});
            checkAttribute(
                    step, "interaction_point_s", H5T_NATIVE_DOUBLE,
                    std::array{meta.interactionPointS});
            checkAttribute(
                    step, "interaction_point_local_z", H5T_NATIVE_DOUBLE,
                    std::array{meta.interactionPointLocalZ});
            const std::array<double, 3> origin{-1., 2., 3. + i};
            checkAttribute(step, "mesh_origin", H5T_NATIVE_DOUBLE, origin);
            checkAttribute(step, "mesh_spacing", H5T_NATIVE_DOUBLE, meta.spacing);
            if (i)
                checkText(step, "field_stage", "normalized_primary_rho_before_solve");
            else
                EXPECT_EQ(H5Aexists(step, "field_stage"), 0);
            const auto field = H5Gopen2(step, "Block/collwin_vis", H5P_DEFAULT);
            ASSERT_GE(field, 0);
            checkAttribute(field, "__Origin__", H5T_NATIVE_DOUBLE, origin);
            checkAttribute(field, "__Spacing__", H5T_NATIVE_DOUBLE, meta.spacing);
            H5Gclose(field);
            checkGrid(step, "Block/collwin_vis/0", [i](int x, int y, int z) {
                return 1000 * i + x + 10 * y + 100 * z;
            });
            H5Gclose(step);
        }
        EXPECT_GE(H5Fclose(file), 0);
    }

    TEST_F(BeamBeamDiagnosticsIOTest, PreparationFailureIsReportedOnEveryRankAndRetryWorks) {
        using namespace opalx::spacecharge;
        CartesianDomain<double, 3> domain(config());
        CartesianPIC3DFieldStorage<double, 3> fields(domain);
        fields.initializeFields(PoissonSolverType::None);
        fields.chargeDensity() = 1.0;
        const auto parent      = directory / "not-a-directory";
        if (ippl::Comm->rank() == 0) {
            std::ofstream file(parent);
            file << "sentinel";
        }
        ippl::Comm->barrier();
        const auto name = (parent / "rho.h5").string();
        EXPECT_THROW(
                H5BeamBeamDiagnosticsWriter::writeScalarQuantity(
                        name, "rho", {}, fields.chargeDensity()),
                OpalException);
        EXPECT_THROW(H5BeamBeamDiagnosticsWriter writer(name), OpalException);
        if (ippl::Comm->rank() == 0) {
            std::filesystem::remove(parent);
        }
        ippl::Comm->barrier();
        EXPECT_NO_THROW(
                H5BeamBeamDiagnosticsWriter::writeScalarQuantity(
                        name, "rho", {}, fields.chargeDensity()));
    }

    TEST_F(BeamBeamDiagnosticsIOTest, InvalidFieldNameAllowsRetry) {
        using namespace opalx::spacecharge;
        CartesianDomain<double, 3> domain(config());
        CartesianPIC3DFieldStorage<double, 3> fields(domain);
        fields.initializeFields(PoissonSolverType::None);
        fields.chargeDensity() = 1.0;
        const auto name        = (directory / "retry.h5").string();
        // IPPL rejects paths in field names before opening the output.
        EXPECT_THROW(
                H5BeamBeamDiagnosticsWriter::writeScalarQuantity(
                        name, "missing/rho", {}, fields.chargeDensity()),
                OpalException);
        EXPECT_NO_THROW(
                H5BeamBeamDiagnosticsWriter::writeScalarQuantity(
                        name, "rho", {}, fields.chargeDensity()));
    }

    TEST_F(BeamBeamDiagnosticsIOTest, DISABLED_FailedHdf5OpenIsCheckedWithoutAssertions) {
        using namespace opalx::spacecharge;
        CartesianDomain<double, 3> domain(config());
        CartesianPIC3DFieldStorage<double, 3> fields(domain);
        fields.initializeFields(PoissonSolverType::None);
        fields.chargeDensity() = 1.0;
        const auto name        = (directory / "corrupted.h5").string();
        H5BeamBeamDiagnosticsWriter::writeScalarQuantity(name, "rho", {}, fields.chargeDensity());
        const auto backup = directory / "valid.h5";
        // A valid signature alone is not sufficient: also reject a truncated header.
        for (const std::string& damaged :
             {std::string("not an HDF5 file"), std::string("\211HDF\r\n\032\n", 8)}) {
            if (ippl::Comm->rank() == 0) {
                std::filesystem::copy_file(
                        name, backup, std::filesystem::copy_options::overwrite_existing);
                std::ofstream corrupt(name, std::ios::binary);
                corrupt << damaged;
            }
            ippl::Comm->barrier();
            H5E_auto2_t handler = nullptr;
            void* handlerData   = nullptr;
            EXPECT_GE(H5Eget_auto2(H5E_DEFAULT, &handler, &handlerData), 0);
#if H5_VERSION_GE(1, 14, 5)
            bool pausedBefore = false;
            EXPECT_GE(H5Eis_paused(H5E_DEFAULT, &pausedBefore), 0);
#endif
            const auto openFiles = H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_FILE);
            EXPECT_THROW(
                    H5BeamBeamDiagnosticsWriter::writeScalarQuantity(
                            name, "rho", {}, fields.chargeDensity()),
                    OpalException);
#if H5_VERSION_GE(1, 14, 5)
            // The GH200 workaround must suppress recording, not merely printing.
            // Check before another HDF5 API call can clear the error stack.
            EXPECT_EQ(H5Eget_num(H5E_DEFAULT), 0);
#endif
            EXPECT_THROW(
                    H5BeamBeamDiagnosticsWriter::writeVectorQuantity(
                            name, "E", {}, fields.electricField()),
                    OpalException);
#if H5_VERSION_GE(1, 14, 5)
            EXPECT_EQ(H5Eget_num(H5E_DEFAULT), 0);
#endif
            H5E_auto2_t restoredHandler = nullptr;
            void* restoredHandlerData   = nullptr;
            EXPECT_GE(H5Eget_auto2(H5E_DEFAULT, &restoredHandler, &restoredHandlerData), 0);
            EXPECT_EQ(restoredHandler, handler);
            EXPECT_EQ(restoredHandlerData, handlerData);
            EXPECT_EQ(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_FILE), openFiles);
#if H5_VERSION_GE(1, 14, 5)
            bool pausedAfter = false;
            EXPECT_GE(H5Eis_paused(H5E_DEFAULT, &pausedAfter), 0);
            EXPECT_EQ(pausedAfter, pausedBefore);
#endif
            if (ippl::Comm->rank() == 0) {
                std::ifstream rejected(name, std::ios::binary);
                const std::string contents{
                        std::istreambuf_iterator<char>(rejected), std::istreambuf_iterator<char>()};
                EXPECT_EQ(contents, damaged);  // No silent truncation/replacement on failure.
                rejected.close();
                std::filesystem::copy_file(
                        backup, name, std::filesystem::copy_options::overwrite_existing);
            }
            ippl::Comm->barrier();
            EXPECT_NO_THROW(
                    H5BeamBeamDiagnosticsWriter::writeScalarQuantity(
                            name, "rho", {}, fields.chargeDensity()));
        }
    }

// HDF5 error-stack pause/resume was introduced in 1.14.5. Older installations
// still exercise the corrupt-file rejection and callback restoration above.
#if H5_VERSION_GE(1, 14, 5)
    TEST_F(BeamBeamDiagnosticsIOTest, DISABLED_AppendProbePreservesNestedErrorStackPause) {
        using namespace opalx::spacecharge;
        CartesianDomain<double, 3> domain(config());
        CartesianPIC3DFieldStorage<double, 3> fields(domain);
        fields.initializeFields(PoissonSolverType::None);
        fields.chargeDensity() = 1.0;
        const auto name        = (directory / "paused.h5").string();
        H5BeamBeamDiagnosticsWriter::writeScalarQuantity(name, "rho", {}, fields.chargeDensity());

        bool paused = true;
        // Do not return early on just one rank before the collective writes.
        EXPECT_GE(H5Eis_paused(H5E_DEFAULT, &paused), 0);
        EXPECT_FALSE(paused);
        EXPECT_GE(H5Epause_stack(H5E_DEFAULT), 0);
        // A successful append must not resume the caller's surrounding pause.
        EXPECT_NO_THROW(
                H5BeamBeamDiagnosticsWriter::writeScalarQuantity(
                        name, "rho", {}, fields.chargeDensity()));
        EXPECT_GE(H5Eis_paused(H5E_DEFAULT, &paused), 0);
        EXPECT_TRUE(paused);

        if (ippl::Comm->rank() == 0) {
            std::ofstream corrupt(name, std::ios::binary);
            corrupt << "not an HDF5 file";
        }
        ippl::Comm->barrier();
        EXPECT_THROW(
                H5BeamBeamDiagnosticsWriter::writeScalarQuantity(
                        name, "rho", {}, fields.chargeDensity()),
                OpalException);
        EXPECT_GE(H5Eis_paused(H5E_DEFAULT, &paused), 0);
        EXPECT_TRUE(paused);
        EXPECT_GE(H5Eresume_stack(H5E_DEFAULT), 0);
        EXPECT_GE(H5Eis_paused(H5E_DEFAULT, &paused), 0);
        EXPECT_FALSE(paused);  // No leaked extra pause after success or rejection.
    }
#endif

    TEST_F(BeamBeamDiagnosticsIOTest, VectorAndTwoStageOutputsPreserveValues) {
        using namespace opalx::spacecharge;
        CartesianDomain<double, 3> domain(config());
        CartesianPIC3DFieldStorage<double, 3> fields(domain);
        fields.initializeFields(PoissonSolverType::None);
        H5BeamBeamDiagnosticsWriter::StepMetadata meta;
        meta.shape            = {4, 4, 4};
        meta.spacing          = {1., 1., 1.};
        const auto vectorName = (directory / "vector.h5").string();
        const auto stepName   = (directory / "step.h5").string();
        H5BeamBeamDiagnosticsWriter writer(stepName);
        EXPECT_THROW(writer.endStep(fields.chargeDensity(), fields.electricField()), OpalException);
        for (int i = 0; i < 2; ++i) {
            meta.globalStep        = 10 + i;
            fields.electricField() = Vector_t<double, 3>(1. + i, -2. + i, 4. + i);
            H5BeamBeamDiagnosticsWriter::writeVectorQuantity(
                    vectorName, "E", meta, fields.electricField());
            fields.chargeDensity() = 3.5 + i;
            writer.beginStep(meta, fields.chargeDensity());
            // The solve reuses the rho storage for phi. The snapshot must retain the old values.
            fields.chargeDensity() = -0.5 - i;
            writer.endStep(fields.chargeDensity(), fields.electricField());
        }
        writer.close();
        for (const bool vector : {true, false}) {
            const auto& name = vector ? vectorName : stepName;
            const auto file  = H5Fopen(name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
            ASSERT_GE(file, 0);
            for (int i = 0; i < 2; ++i) {
                const auto block = H5Gopen2(file, i ? "Step#1/Block" : "Step#0/Block", H5P_DEFAULT);
                ASSERT_GE(block, 0);
                H5G_info_t info{};
                EXPECT_GE(H5Gget_info(block, &info), 0);
                EXPECT_EQ(info.nlinks, vector ? 1u : 5u);
                auto checkConstant = [&](const char* path, double value) {
                    checkGrid(block, path, [value](int, int, int) {
                        return value;
                    });
                };
                checkConstant(vector ? "E/0" : "Ex/0", 1. + i);
                checkConstant(vector ? "E/1" : "Ey/0", -2. + i);
                checkConstant(vector ? "E/2" : "Ez/0", 4. + i);
                if (!vector) {
                    checkConstant("rho/0", 3.5 + i);
                    checkConstant("phi/0", -0.5 - i);
                }
                H5Gclose(block);
            }
            EXPECT_GE(H5Fclose(file), 0);
        }
    }

    TEST_F(BeamBeamDiagnosticsIOTest, ExplicitCloseIsIdempotentAndDestructorIsNonthrowing) {
        static_assert(std::is_nothrow_destructible_v<H5BeamBeamDiagnosticsWriter>);
        const auto name = (directory / "instance.h5").string();
        {
            H5BeamBeamDiagnosticsWriter writer(name);
            EXPECT_NO_THROW(writer.close());
            EXPECT_NO_THROW(writer.close());
        }
        // Reopen after destructor-owned cleanup too; handles must not remain live.
        {
            H5BeamBeamDiagnosticsWriter writer(name);
        }
        {
            H5BeamBeamDiagnosticsWriter writer(name);
        }
    }
}  // namespace
