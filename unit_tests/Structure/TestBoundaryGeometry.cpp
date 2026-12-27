#include <gtest/gtest.h>
#include <hdf5.h>
#include "../TemporaryDirectory.h"
#include "Attributes/Attributes.h"
#include "Ippl.h"
#include "Stream/IO/IOReader.h"
#include "Structure/BoundaryGeometry.h"
#include "Utilities/OpalException.h"
#include "Utilities/Options.h"
#include "Utility/Inform.h"

extern Inform* gmsg;

namespace {
    // Write H5Fed compound records independently of IPPL. The second level adds
    // a vertex and an element which must not enter the coarse geometry.
    void writeMesh(const std::string& path, bool broken) {
        struct Vertex {
            int64_t idx;
            double P[3];
        };
        struct Element {
            int64_t idx, parent, child, vertices[3], neighbors[3];
        };
        // An octahedron spans more than one longest edge along every axis.
        Vertex points[] = {{8, {1, 0, 0}}, {4, {0, 1, 0}},  {6, {-1, 0, 0}}, {2, {0, -1, 0}},
                           {3, {0, 0, 1}}, {7, {0, 0, -1}}, {9, {9, 9, 9}}};
        Element faces[] = {{0, -1, -1, {8, 4, 3}, {}}, {1, -1, -1, {4, 6, 3}, {}},
                           {2, -1, -1, {6, 2, 3}, {}}, {3, -1, -1, {2, 8, broken ? 99 : 3}, {}},
                           {4, -1, -1, {4, 8, 7}, {}}, {5, -1, -1, {6, 4, 7}, {}},
                           {6, -1, -1, {2, 6, 7}, {}}, {7, -1, -1, {8, 2, 7}, {}},
                           {8, 0, -1, {8, 4, 9}, {}}};
        auto file       = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
        auto props      = H5Pcreate(H5P_LINK_CREATE);
        EXPECT_GE(H5Pset_create_intermediate_group(props, 1), 0);
        auto mesh = H5Gcreate2(file, "/Topo/TriangleMeshes/0", props, H5P_DEFAULT, H5P_DEFAULT);
        H5Pclose(props);
        hsize_t two = 2, three = 3;
        auto levels      = H5Screate_simple(1, &two, nullptr);
        auto writeCounts = [&](const char* name, std::array<std::int64_t, 2> counts) {
            auto attr = H5Acreate2(mesh, name, H5T_NATIVE_INT64, levels, H5P_DEFAULT, H5P_DEFAULT);
            EXPECT_GE(H5Awrite(attr, H5T_NATIVE_INT64, counts.data()), 0);
            H5Aclose(attr);
        };
        writeCounts("__num_vertices__", {6, 7});
        writeCounts("__num_elems__", {8, 9});
        H5Sclose(levels);

        auto xyz = H5Tarray_create2(H5T_NATIVE_DOUBLE, 1, &three);
        auto ids = H5Tarray_create2(H5T_NATIVE_INT64, 1, &three);
        auto v   = H5Tcreate(H5T_COMPOUND, sizeof(Vertex));
        H5Tinsert(v, "idx", HOFFSET(Vertex, idx), H5T_NATIVE_INT64);
        H5Tinsert(v, "P", HOFFSET(Vertex, P), xyz);
        auto t = H5Tcreate(H5T_COMPOUND, sizeof(Element));
        H5Tinsert(t, "idx", HOFFSET(Element, idx), H5T_NATIVE_INT64);
        H5Tinsert(t, "parent_idx", HOFFSET(Element, parent), H5T_NATIVE_INT64);
        H5Tinsert(t, "child_idx", HOFFSET(Element, child), H5T_NATIVE_INT64);
        H5Tinsert(t, "vertex_indices", HOFFSET(Element, vertices), ids);
        H5Tinsert(t, "neighbor_indices", HOFFSET(Element, neighbors), ids);
        auto write = [&](const char* name, hid_t type, const void* data, hsize_t size) {
            auto space = H5Screate_simple(1, &size, nullptr);
            auto d     = H5Dcreate2(mesh, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            EXPECT_GE(H5Dwrite(d, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data), 0);
            H5Dclose(d);
            H5Sclose(space);
            H5Tclose(type);
        };
        write("Vertices", v, points, 7);
        write("Elems", t, faces, 9);
        H5Tclose(ids);
        H5Tclose(xyz);

        H5Gclose(mesh);
        EXPECT_GE(H5Fclose(file), 0);
    }

    class BoundaryGeometryTest : public ::testing::Test {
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
        bool vtk_m = Options::enableVTK;
        void SetUp() override { Options::enableVTK = false; }
        void TearDown() override {
            Options::enableVTK = vtk_m;
            ippl::Comm->barrier();
        }
        std::string input(bool broken) {
            auto path = (directory_m.create("mesh", ippl::Comm->getCommunicator()) / "boundary.h5")
                                .string();
            if (ippl::Comm->rank() == 0) writeMesh(path, broken);
            ippl::Comm->barrier();
            return path;
        }
        opalx::test::TemporaryDirectory directory_m;
    };

    TEST_F(BoundaryGeometryTest, ReplicatesCoarseMeshAndTransformsCoordinates) {
        auto path = input(false);
        auto mesh = ippl::IOReader::readTriangleMesh(path, ippl::Comm->getCommunicator());
        EXPECT_EQ(mesh.vertices.size(), 6u);
        EXPECT_EQ(mesh.triangles.size(), 8u);
        if (!mesh.triangles.empty())
            EXPECT_EQ(mesh.triangles[0], (std::array<int64_t, 3>{0, 1, 4}));
        BoundaryGeometry geometry;
        Attributes::setString(*geometry.findAttribute("FGEOM"), path);
        Attributes::setReal(*geometry.findAttribute("XYZSCALE"), 2.);
        Attributes::setReal(*geometry.findAttribute("XSCALE"), 3.5);
        Attributes::setReal(*geometry.findAttribute("YSCALE"), 4.);
        Attributes::setReal(*geometry.findAttribute("ZSCALE"), 5.);
        Attributes::setReal(*geometry.findAttribute("ZSHIFT"), -3.);
        Attributes::setRealArray(*geometry.findAttribute("INSIDEPOINT"), {1., 1., -2.});
        geometry.initialize();
        EXPECT_EQ(geometry.getNumBFaces(), 8u);
        EXPECT_EQ(geometry.getmincoords()[2], -13.);
        EXPECT_EQ(geometry.getmaxcoords()[0], 7.);
        EXPECT_EQ(geometry.getmaxcoords()[1], 8.);
        EXPECT_EQ(geometry.getmaxcoords()[2], 7.);
    }

    TEST_F(BoundaryGeometryTest, RejectsUnknownVertexOnEveryRank) {
        auto path = input(true);
        BoundaryGeometry geometry;
        Attributes::setString(*geometry.findAttribute("FGEOM"), path);
        EXPECT_THROW(geometry.initialize(), OpalException);
    }
}  // namespace
