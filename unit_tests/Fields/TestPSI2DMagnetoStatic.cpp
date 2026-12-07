/**
 * \file TestPSI2DMagnetoStatic.cpp
 * \brief Unit tests for the PSI sector map reader
 *
 * Tests cover:
 * - Units, the derivatives and the column that repeats the first angle
 * - The five-point stencil is exact for a cubic, ends included
 * - The field off the median plane
 * - No field outside the radius and angle range, or at NaN and infinite positions
 * - The box around a narrow and a wide sector
 * - Sectors of 60, 210, 270 and 360 deg: field where they reach, none elsewhere, and their box
 * - A full-circle map closes its last cell with the first column
 * - Bad files are rejected, also a map of more than 360 deg
 * - The format argument decides the reader and is kept in the dictionary
 * - The device kernel gives the same field as the host function
 */

#include "Fields/Fieldmap.h"
#include "Fields/PSI2DMagnetoStatic.h"
#include "Ippl.h"
#include "PartBunch/BunchStateHandler.h"
#include "PartBunch/ParticleContainer.hpp"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "Utilities/GeneralOpalException.h"

#include "gtest/gtest.h"

#include "../PSISectorMap.h"
#include "../TemporaryDirectory.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace {

    using opalx::test::writePSISectorMap;

    /// 5 radii from 1000 mm in steps of 100 mm, 8 angles of 5.625 deg, F = 10 (1 + 0.1 i) kG.
    void writeLinearMap(const std::string& path) {
        writePSISectorMap(path, 5, 8, 1000, 100, 0, 5.625, [](int i, int) {
            return 10 * (1 + 0.1 * i);
        });
    }

    /// A minimal G4beamline grid map, found by its header.
    void writeGridMap(const std::string& path) {
        std::ofstream out(path);
        out << "grid X0=0 Y0=0 Z0=0 nX=2 nY=2 nZ=2 dX=1 dY=1 dZ=1\ndata\n";
    }

    /// The message of the exception @p call throws, or "" if it throws none.
    std::string messageOf(const std::function<void()>& call) {
        try {
            call();
        } catch (const GeneralOpalException& e) {
            return e.what();
        }
        return "";
    }

}  // namespace

class PSI2DMagnetoStaticTest : public ::testing::Test {
protected:
    using Vector = Vector_t<double, 3>;

    static void SetUpTestSuite() {
        int argc    = 0;
        char** argv = nullptr;
        ippl::initialize(argc, argv);
    }

    static void TearDownTestSuite() { ippl::finalize(); }

    void SetUp() override { directory_.create("opalx-psi2d-magnetostatic"); }

    void TearDown() override {
        Fieldmap::clearDictionary();
        directory_.reset();
    }

    std::string path(const std::string& name) const { return (directory_.path() / name).string(); }

    /// Load and read a map as a PSI sector map, the way an element does.
    static PSI2DMagnetoStatic* load(const std::string& file) {
        auto* map = dynamic_cast<PSI2DMagnetoStatic*>(
                Fieldmap::getFieldmap(file, false, false, TPSI2DMagnetoStatic));
        Fieldmap::readMap(file);
        return map;
    }

    opalx::test::TemporaryDirectory directory_;
};

TEST_F(PSI2DMagnetoStaticTest, UnitsDerivativesAndSeam) {
    const auto file = path("linear.dat");
    writeLinearMap(file);
    const PSI2DMagnetoStatic* map = load(file);
    ASSERT_NE(map, nullptr);
    EXPECT_TRUE(map->isStatic());

    const auto grid = map->getGrid();
    EXPECT_NEAR(grid.rmin, 1.0, 1e-15);
    EXPECT_NEAR(grid.dr, 0.1, 1e-15);
    EXPECT_NEAR(grid.dtheta, 5.625 * Physics::pi / 180, 1e-15);
    EXPECT_EQ(grid.nr, 5);
    EXPECT_EQ(grid.nt, 8);

    const auto data = map->getData().view_host();
    ASSERT_EQ(data.extent(0), 5u);
    ASSERT_EQ(data.extent(1), 9u);
    ASSERT_EQ(data.extent(2), 3u);
    for (int i = 0; i < 5; ++i) {
        for (int j = 0; j <= 8; ++j) {
            EXPECT_NEAR(data(i, j, 0), 1 + 0.1 * i, 1e-14) << i << ", " << j;
            EXPECT_NEAR(data(i, j, 1), 1, 1e-12) << i << ", " << j;
            EXPECT_NEAR(data(i, j, 2), 0, 1e-12) << i << ", " << j;
        }
        for (int k = 0; k < 3; ++k) {
            EXPECT_EQ(data(i, 8, k), data(i, 0, k));
        }
    }
}

// F = r^3 + theta^3 [T, r in m, theta in rad]: the five-point stencil is exact for it, both the
// central one and the one-sided ones at the ends.
TEST_F(PSI2DMagnetoStaticTest, StencilIsExactForACubic) {
    const auto file     = path("cubic.dat");
    const double dtheta = 5.625 * Units::deg2rad;
    writePSISectorMap(file, 5, 8, 1000, 100, 0, 5.625, [dtheta](int i, int j) {
        const double r = 1 + 0.1 * i, theta = j * dtheta;
        return Units::T2kG * (r * r * r + theta * theta * theta);
    });
    const PSI2DMagnetoStatic* map = load(file);

    const auto grid = map->getGrid();
    const auto data = map->getData().view_host();
    for (int i = 0; i < grid.nr; ++i) {
        for (int j = 0; j < grid.nt; ++j) {
            const double r = grid.rmin + i * grid.dr, theta = j * grid.dtheta;
            EXPECT_NEAR(data(i, j, 1), 3 * r * r, 1e-9) << i << ", " << j;
            EXPECT_NEAR(data(i, j, 2), 3 * theta * theta, 1e-9) << i << ", " << j;
        }
    }
}

// F = r [T] with dF/dr = 1 T/m: B_r = y, B_theta = 0, B_y = r.
TEST_F(PSI2DMagnetoStaticTest, FieldOffThePlane) {
    const auto file = path("linear.dat");
    writeLinearMap(file);
    const PSI2DMagnetoStatic* map = load(file);

    const double theta = 0.2, r = 1.25;
    const Vector R(r * std::cos(theta), 0.01, r * std::sin(theta));
    Vector E(0.0), B(0.0);
    ASSERT_TRUE(map->isInside(R));
    ASSERT_FALSE(map->getFieldstrength(R, E, B));
    EXPECT_NEAR(B(0), 0.01 * std::cos(theta), 1e-14);
    EXPECT_NEAR(B(1), 1.25, 1e-14);
    EXPECT_NEAR(B(2), 0.01 * std::sin(theta), 1e-14);
}

TEST_F(PSI2DMagnetoStaticTest, NoFieldOutsideTheRange) {
    const auto file = path("linear.dat");
    writeLinearMap(file);
    const PSI2DMagnetoStatic* map = load(file);
    const auto grid               = map->getGrid();
    const double alpha            = grid.nt * grid.dtheta;
    const double rmax             = grid.rmin + (grid.nr - 1) * grid.dr;
    const double nan              = std::numeric_limits<double>::quiet_NaN();
    const double inf              = std::numeric_limits<double>::infinity();
    const auto at                 = [](double r, double theta) {
        return Vector(r * std::cos(theta), 0.01, r * std::sin(theta));
    };

    // The point at the angle alpha, moved until atan2 gives at least alpha.
    Vector atAlpha = at(1.25, alpha);
    while (std::atan2(atAlpha(2), atAlpha(0)) < alpha) {
        atAlpha(2) = std::nextafter(atAlpha(2), inf);
    }

    const std::vector<Vector> outside{at(1.25, -1e-8),           atAlpha,
                                      at(grid.rmin - 1e-9, 0.2), at(rmax + 1e-9, 0.2),
                                      Vector(nan, 0.01, 0.1),    Vector(1.25, nan, 0.1),
                                      Vector(1.25, 0.01, nan),   Vector(1.25, inf, 0.1),
                                      Vector(1.25, -inf, 0.1)};
    for (const Vector& R : outside) {
        const Vector initial(0.1, 0.2, 0.3);
        Vector E(0.0), B(initial);
        EXPECT_FALSE(map->isInside(R)) << R;
        EXPECT_TRUE(map->getFieldstrength(R, E, B)) << R;
        for (unsigned d = 0; d < 3; ++d) {
            EXPECT_EQ(B(d), initial(d)) << R;
        }
    }

    // Both radial ends belong to the map.
    for (const double r : {grid.rmin, rmax}) {
        Vector E(0.0), B(0.0);
        EXPECT_FALSE(map->getFieldstrength(Vector(r, 0.0, 0.0), E, B)) << r;
        EXPECT_NEAR(B(1), r, 1e-14);
    }
}

TEST_F(PSI2DMagnetoStaticTest, BoxForWideAndNarrowSectors) {
    for (const double dthetaDeg : {5.625, 22.5}) {  // alpha = 45 and 180 deg
        SCOPED_TRACE(dthetaDeg);
        const auto file = path("box" + std::to_string(dthetaDeg) + ".dat");
        writePSISectorMap(file, 5, 8, 1000, 100, 0, dthetaDeg, [](int, int) {
            return 10.0;
        });
        const PSI2DMagnetoStatic* map = load(file);
        const double alpha            = 8 * dthetaDeg * Physics::pi / 180;
        const double rmin = 1.0, rmax = 1.4;
        // The box reaches boxMargin beyond the sector, except at z = 0.
        const double m = PSI2DMagnetoStatic::boxMargin;
        const double xMin =
                (alpha <= Physics::pi / 2 ? rmin * std::cos(alpha) : rmax * std::cos(alpha)) - m;
        const double zMax = (alpha < Physics::pi / 2 ? rmax * std::sin(alpha) : rmax) + m;

        double zBegin = -1, zEnd = -1;
        map->getFieldDimensions(zBegin, zEnd);
        EXPECT_EQ(zBegin, 0.0);
        EXPECT_NEAR(zEnd, zMax, 1e-12);

        double xIni = 0, xFinal = 0, yIni = 0, yFinal = 0, zIni = -1, zFinal = 0;
        map->getFieldDimensions(xIni, xFinal, yIni, yFinal, zIni, zFinal);
        EXPECT_NEAR(xIni, xMin, 1e-12);
        EXPECT_NEAR(xFinal, rmax + m, 1e-12);
        EXPECT_EQ(yIni, -std::numeric_limits<double>::max());
        EXPECT_EQ(yFinal, std::numeric_limits<double>::max());
        EXPECT_EQ(zIni, 0.0);
        EXPECT_NEAR(zFinal, zMax, 1e-12);

        const auto range = map->getTransverseRange();
        ASSERT_TRUE(range.has_value());
        EXPECT_EQ(range->type, ApertureType::RECTANGULAR);
        EXPECT_NEAR(range->centreX - range->halfX, xMin, 1e-12);
        EXPECT_NEAR(range->centreX + range->halfX, rmax + m, 1e-12);
        EXPECT_EQ(range->centreY, 0.0);
        EXPECT_EQ(range->halfY, std::numeric_limits<double>::max());
    }
}

// F = r [T]. Points at r = 1.2 m every 10 deg from 5 deg on, in all four quadrants, have field
// exactly where theta < alpha. The box is worked out from the corners of the sector and the
// angles pi/2, pi and 3*pi/2 that it reaches.
TEST_F(PSI2DMagnetoStaticTest, SectorsUpToTheFullCircle) {
    const double pi = Physics::pi, m = PSI2DMagnetoStatic::boxMargin;
    const double rmin = 1.0, rmax = 1.4;
    for (const auto& [nt, dthetaDeg] :
         std::vector<std::pair<int, double>>{{12, 5.0}, {7, 30.0}, {9, 30.0}, {8, 45.0}}) {
        const double alphaDeg = nt * dthetaDeg, alpha = alphaDeg * Units::deg2rad;
        SCOPED_TRACE(alphaDeg);
        const auto file = path("sector" + std::to_string(nt) + ".dat");
        writePSISectorMap(file, 5, nt, 1000, 100, 0, dthetaDeg, [](int i, int) {
            return 10 * (1 + 0.1 * i);
        });
        const PSI2DMagnetoStatic* map = load(file);
        const auto at                 = [](double r, double theta) {
            return Vector(r * std::cos(theta), 0.0, r * std::sin(theta));
        };

        for (int degrees = 5; degrees < 360; degrees += 10) {
            const Vector R    = at(1.2, degrees * Units::deg2rad);
            const bool inside = degrees < alphaDeg;
            Vector E(0.0), B(0.0);
            EXPECT_EQ(map->isInside(R), inside) << degrees;
            EXPECT_EQ(map->getFieldstrength(R, E, B), !inside) << degrees;
            EXPECT_NEAR(B(1), inside ? 1.2 : 0.0, 1e-14) << degrees;
        }
        EXPECT_EQ(map->isInside(at(1.2, -1e-9)), alphaDeg == 360);
        EXPECT_FALSE(map->isInside(at(rmin - 1e-9, 0.5 * alpha)));
        EXPECT_FALSE(map->isInside(at(rmax + 1e-9, 0.5 * alpha)));

        std::vector<Vector> extremes;
        for (const double r : {rmin, rmax}) {
            extremes.push_back(at(r, 0.0));
            extremes.push_back(at(r, alpha));
        }
        for (const double theta : {0.5 * pi, pi, 1.5 * pi}) {
            if (theta <= alpha) extremes.push_back(at(rmax, theta));
        }
        double xMin = rmax, xMax = -rmax, zMin = rmax, zMax = -rmax;
        for (const Vector& R : extremes) {
            xMin = std::min(xMin, R(0));
            xMax = std::max(xMax, R(0));
            zMin = std::min(zMin, R(2));
            zMax = std::max(zMax, R(2));
        }
        // Grown by boxMargin on every side but z = 0.
        const double zBox = zMin < 0 ? zMin - m : 0.0;

        double zBegin = 1, zEnd = -1;
        map->getFieldDimensions(zBegin, zEnd);
        EXPECT_NEAR(zBegin, zBox, 1e-12);
        EXPECT_NEAR(zEnd, zMax + m, 1e-12);

        double xIni = 0, xFinal = 0, yIni = 0, yFinal = 0, zIni = 1, zFinal = 0;
        map->getFieldDimensions(xIni, xFinal, yIni, yFinal, zIni, zFinal);
        EXPECT_NEAR(xIni, xMin - m, 1e-12);
        EXPECT_NEAR(xFinal, xMax + m, 1e-12);
        EXPECT_NEAR(zIni, zBox, 1e-12);
        EXPECT_NEAR(zFinal, zMax + m, 1e-12);

        const auto range = map->getTransverseRange();
        ASSERT_TRUE(range.has_value());
        EXPECT_NEAR(range->centreX - range->halfX, xMin - m, 1e-12);
        EXPECT_NEAR(range->centreX + range->halfX, xMax + m, 1e-12);
    }
}

// 8 angles of 45 deg, F = (1 + 0.1 i + 0.01 j) T. At r = 1.2 m (i = 2) the last cell, 315 to
// 360 deg, runs from F = 1.27 T at j = 7 to F = 1.2 T at j = 0.
TEST_F(PSI2DMagnetoStaticTest, FullCircleClosesTheLastCell) {
    const auto file = path("full.dat");
    writePSISectorMap(file, 5, 8, 1000, 100, 0, 45, [](int i, int j) {
        return 10 * (1 + 0.1 * i + 0.01 * j);
    });
    const PSI2DMagnetoStatic* map = load(file);
    const auto fieldAt            = [map](double theta) {
        Vector E(0.0), B(0.0);
        EXPECT_FALSE(map->getFieldstrength(
                Vector(1.2 * std::cos(theta), 0.0, 1.2 * std::sin(theta)), E, B))
                << theta;
        return B(1);
    };
    EXPECT_NEAR(fieldAt(0.0), 1.2, 1e-14);
    EXPECT_NEAR(fieldAt(1.75 * Physics::pi), 1.27, 1e-14);
    EXPECT_NEAR(fieldAt(1.875 * Physics::pi), 1.235, 1e-14);
    // 1e-9 rad below 360 deg.
    EXPECT_NEAR(fieldAt(-1e-9), 1.2 + 0.07 * 1e-9 / (0.25 * Physics::pi), 1e-14);
}

TEST_F(PSI2DMagnetoStaticTest, BadFilesAreRejected) {
    const auto request = [](const std::string& file) {
        Fieldmap::getFieldmap(file, false, false, TPSI2DMagnetoStatic);
    };

    const auto truncated = path("truncated.dat");
    {
        std::ofstream out(truncated);
        out << "1000 100 0 5.625";
    }
    EXPECT_NE(
            messageOf([&] {
                request(truncated);
            }).find("Invalid PSI sector map"),
            std::string::npos);

    const auto rotated = path("rotated.dat");
    writePSISectorMap(rotated, 5, 8, 1000, 100, 5.625, 5.625, [](int, int) {
        return 10.0;
    });
    EXPECT_NE(
            messageOf([&] {
                request(rotated);
            }).find("first angle must be 0"),
            std::string::npos);

    const auto beyondFullCircle = path("beyond_full_circle.dat");
    writePSISectorMap(beyondFullCircle, 5, 9, 1000, 100, 0, 45, [](int, int) {
        return 10.0;
    });
    EXPECT_NE(
            messageOf([&] {
                request(beyondFullCircle);
            }).find("covers the angles 0 .. 405.000000 deg; a map can cover at most 360 deg"),
            std::string::npos);

    const auto fourRadii = path("four_radii.dat");
    writePSISectorMap(fourRadii, 4, 8, 1000, 100, 0, 5.625, [](int, int) {
        return 10.0;
    });
    EXPECT_NE(
            messageOf([&] {
                request(fourRadii);
            }).find("Invalid PSI sector map"),
            std::string::npos);

    const auto missing = path("missing.dat");
    EXPECT_NE(
            messageOf([&] {
                request(missing);
            }).find("doesn't exist"),
            std::string::npos);

    // A header that reads, followed by too few values: readMap() fails.
    const auto shortData = path("short_data.dat");
    writeLinearMap(shortData);
    {
        std::ifstream in(shortData);
        const std::string text((std::istreambuf_iterator<char>(in)), {});
        std::ofstream out(shortData);
        out << text.substr(0, text.size() - 20);
    }
    request(shortData);
    EXPECT_NE(
            messageOf([&] {
                Fieldmap::readMap(shortData);
            }).find("Invalid PSI sector map"),
            std::string::npos);
}

TEST_F(PSI2DMagnetoStaticTest, FormatDecidesAndIsCached) {
    const auto file = path("sector.dat");
    writeLinearMap(file);

    // The file has no keyword line, so without the format its type is unknown.
    EXPECT_NE(
            messageOf([&] {
                Fieldmap::getFieldmap(file);
            }).find("Couldn't determine type"),
            std::string::npos);

    Fieldmap* map = Fieldmap::getFieldmap(file, false, false, TPSI2DMagnetoStatic);
    ASSERT_NE(dynamic_cast<PSI2DMagnetoStatic*>(map), nullptr);
    EXPECT_EQ(map->getType(), TPSI2DMagnetoStatic);
    EXPECT_EQ(Fieldmap::getFieldmap(file, false, false, TPSI2DMagnetoStatic), map);

    // First with the format, then without.
    EXPECT_NE(
            messageOf([&] {
                Fieldmap::getFieldmap(file);
            }).find("different format"),
            std::string::npos);

    // First without (found by its header), then with.
    const auto grid = path("grid.g4blmap");
    writeGridMap(grid);
    ASSERT_NE(Fieldmap::getFieldmap(grid), nullptr);
    EXPECT_NE(
            messageOf([&] {
                Fieldmap::getFieldmap(grid, false, false, TPSI2DMagnetoStatic);
            }).find("different format"),
            std::string::npos);
}

TEST_F(PSI2DMagnetoStaticTest, KernelMatchesHost) {
    const auto file     = path("cubic.dat");
    const double dtheta = 5.625 * Units::deg2rad;
    writePSISectorMap(file, 5, 8, 1000, 100, 0, 5.625, [dtheta](int i, int j) {
        const double r = 1 + 0.1 * i, theta = j * dtheta;
        return Units::T2kG * (r * r * r + theta * theta * theta);
    });
    PSI2DMagnetoStatic* map = load(file);

    // r from 0.9 to 1.5 m, theta from -0.2 to 1 rad, y from -0.05 to 0.05 m, spread over the
    // range in different orders so the points mix inside and outside.
    constexpr int n = 50;
    std::vector<Vector> points;
    for (int k = 0; k < n; ++k) {
        const double r     = 0.9 + 0.6 * ((7 * k) % n) / (n - 1);
        const double theta = -0.2 + 1.2 * ((13 * k) % n) / (n - 1);
        const double y     = -0.05 + 0.1 * ((17 * k) % n) / (n - 1);
        points.push_back(Vector(r * std::cos(theta), y, r * std::sin(theta)));
    }

    ippl::NDIndex<3> domain;
    for (unsigned d = 0; d < 3; ++d) {
        domain[d] = ippl::Index(8);
    }
    std::array<bool, 3> decomp{true, true, true};
    ippl::UniformCartesian<double, 3> mesh(domain, Vector(0.25), Vector(-1.0));
    ippl::FieldLayout<3> layout(MPI_COMM_WORLD, domain, decomp, false);
    auto pc = std::make_shared<ParticleContainer_t>(mesh, layout);
    pc->setBunchStateHandler(std::make_shared<BunchStateHandler>());
    pc->allocateParticles(n);
    pc->createParticles(n);

    const Vector initial(0.1, 0.2, 0.3);
    auto hostR = Kokkos::create_mirror_view(pc->R.getView());
    for (int k = 0; k < n; ++k) {
        hostR(k) = points[k];
    }
    Kokkos::deep_copy(pc->R.getView(), hostR);
    Kokkos::deep_copy(pc->B.getView(), initial);

    map->applyField(pc);
    const auto B = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());

    int inside = 0;
    for (int k = 0; k < n; ++k) {
        Vector E(0.0), hostB(initial);
        if (!map->getFieldstrength(points[k], E, hostB)) ++inside;
        for (unsigned d = 0; d < 3; ++d) {
            EXPECT_NEAR(B(k)(d), hostB(d), 1e-13) << points[k];
        }
    }
    EXPECT_GE(inside, 10);
    EXPECT_GE(n - inside, 10);
}
