/**
 * \file TestCyclotronSector.cpp
 * \brief Unit tests for the CyclotronSector element
 *
 * Tests cover:
 * - The field extent, length and lookup box come from the map, y from VMIN and VMAX; nothing is
 *   deleted
 * - VMIN and VMAX end the field
 * - SYM, RMIN and RMAX must match the map; SYM is checked only if given
 * - A full-circle sector has field at every angle and a box below z = 0
 * - The edges of the wedge (theta = 0, r = rmin, r = rmax, the largest z) have field
 * - Eight sectors placed around the machine centre: every seam belongs to exactly one sector
 * - The trim coil profile; coils act only where the map does and BSCALE does not scale them
 * - A cylindrical field dump around eight sectors shows the map at its nodes
 */

#include "AbsBeamline/CyclotronSector.h"
#include "Algorithms/CoordinateSystemTrafo.h"
#include "Algorithms/Quaternion.hpp"
#include "Elements/OpalBeamline.h"
#include "Fields/Fieldmap.h"
#include "Fields/PSI2DMagnetoStatic.h"
#include "Ippl.h"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "Structure/EMFieldDumpWriter.h"
#include "Track/RunDescription.h"
#include "Utilities/GeneralOpalException.h"

#include "gtest/gtest.h"

#include "../PSISectorMap.h"
#include "../TemporaryDirectory.h"

#include <cmath>
#include <fstream>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

extern Inform* gmsg;

class CyclotronSectorTest : public ::testing::Test {
protected:
    using Vector = Vector_t<double, 3>;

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

    void SetUp() override { directory_.create("opalx-cyclotron-sector"); }

    void TearDown() override {
        Fieldmap::clearDictionary();
        directory_.reset();
    }

    /**
     * @brief Write a map of 5 radii from 1 m in steps of 0.1 m and 8 angles of @p dthetaDeg,
     *        with F(i, j) [kG]; return its path.
     */
    std::string writeMap(
            const std::string& name, double dthetaDeg,
            const std::function<double(int, int)>& field) const {
        const std::string path = (directory_.path() / name).string();
        opalx::test::writePSISectorMap(path, 5, 8, 1000, 100, 0, dthetaDeg, field);
        return path;
    }

    /// A 45 deg map with F = (1 + 0.1 i + 0.01 j) T, different at every node.
    std::string writeSloped() const {
        return writeMap("sloped.dat", 5.625, [](int i, int j) {
            return 10 * (1 + 0.1 * i + 0.01 * j);
        });
    }

    /// The map of @p file as the element loads it.
    static const PSI2DMagnetoStatic* mapOf(const std::string& file) {
        return static_cast<const PSI2DMagnetoStatic*>(
                Fieldmap::getFieldmap(file, false, false, TPSI2DMagnetoStatic));
    }

    /// A sector of @p file with SYM @p symmetry, initialised.
    static std::shared_ptr<CyclotronSector> makeSector(
            const std::string& file, std::optional<int> symmetry = 8,
            const std::string& name = "SECTOR") {
        auto sector = std::make_shared<CyclotronSector>(name);
        sector->setFieldMapFN(file);
        sector->setSymmetry(symmetry);
        sector->initialise(nullptr);
        return sector;
    }

    /// The field the element adds at local position @p R, starting from zero.
    static Vector fieldOf(CyclotronSector& sector, const Vector& R) {
        Vector E(0.0), B(0.0);
        sector.applyOnHost(R, 0.0, E, B);
        return B;
    }

    /// The message of the exception @p call throws, or "" if it throws none.
    static std::string messageOf(const std::function<void()>& call) {
        try {
            call();
        } catch (const GeneralOpalException& e) {
            return e.what();
        }
        return "";
    }

    opalx::test::TemporaryDirectory directory_;
};

TEST_F(CyclotronSectorTest, BoxAndRegionsOfOneSector) {
    const auto file = writeSloped();
    CyclotronSector sector("SECTOR");
    sector.setFieldMapFN(file);
    sector.setVerticalRange(-0.02, 0.05);
    sector.initialise(nullptr);
    EXPECT_EQ(sector.getType(), ElementType::CYCLOTRONSECTOR);
    EXPECT_EQ(sector.getTypeString(), "CyclotronSector");

    const double m    = PSI2DMagnetoStatic::boxMargin;
    const double xMin = std::cos(Physics::pi / 4) - m, xMax = 1.4 + m;
    const double zMax = 1.4 * std::sin(Physics::pi / 4) + m;

    double zBegin = -1, zEnd = -1;
    sector.getFieldExtent(zBegin, zEnd);
    EXPECT_EQ(zBegin, 0.0);
    EXPECT_NEAR(zEnd, zMax, 1e-12);
    EXPECT_NEAR(sector.getGeometry().getElementLength(), zMax, 1e-12);

    // The lookup box is the map's box with y from VMIN to VMAX, whatever the reach.
    const auto [lower, upper] = sector.getLocalSupportBox(0.5).getCorners();
    EXPECT_NEAR(lower[0], xMin, 1e-12);
    EXPECT_NEAR(upper[0], xMax, 1e-12);
    EXPECT_NEAR(lower[1], -0.02, 1e-12);
    EXPECT_NEAR(upper[1], 0.05, 1e-12);
    EXPECT_NEAR(lower[2], 0.0, 1e-12);
    EXPECT_NEAR(upper[2], zMax, 1e-12);

    const ElementRegions regions = sector.getRegions();
    EXPECT_FALSE(regions.deletesParticles);
    EXPECT_NEAR(regions.aperture.centreY, 0.015, 1e-15);
    EXPECT_NEAR(regions.aperture.halfY, 0.035, 1e-15);
}

TEST_F(CyclotronSectorTest, VerticalRangeGatesTheField) {
    auto sector    = makeSector(writeSloped());
    const double r = 1.2, theta = 0.3;
    for (const double y : {0.049, -0.049}) {
        EXPECT_GT(fieldOf(*sector, Vector(r * std::cos(theta), y, r * std::sin(theta)))(1), 1.0)
                << y;
    }
    for (const double y : {0.051, -0.051}) {
        const Vector B = fieldOf(*sector, Vector(r * std::cos(theta), y, r * std::sin(theta)));
        for (unsigned d = 0; d < 3; ++d) {
            EXPECT_EQ(B(d), 0.0) << y;
        }
    }
}

TEST_F(CyclotronSectorTest, SymmetryAndRadiiMustMatchTheMap) {
    const auto file = writeSloped();

    const std::string wrongSymmetry = messageOf([&] {
        makeSector(file, 6, "SIX");
    });
    EXPECT_NE(wrongSymmetry.find("\"SIX\""), std::string::npos) << wrongSymmetry;
    EXPECT_NE(wrongSymmetry.find("SYM = 6"), std::string::npos) << wrongSymmetry;
    EXPECT_NE(wrongSymmetry.find("0.785398163397448"), std::string::npos) << wrongSymmetry;
    EXPECT_NE(wrongSymmetry.find("1.0471975511966"), std::string::npos) << wrongSymmetry;

    const auto withRadii = [&](std::optional<double> rmin, std::optional<double> rmax) {
        return messageOf([&] {
            CyclotronSector sector("RADII");
            sector.setFieldMapFN(file);
            sector.setRadii(rmin, rmax);
            sector.initialise(nullptr);
        });
    };
    const std::string wrongRmin = withRadii(1.0 + 1e-6, std::nullopt);
    EXPECT_NE(wrongRmin.find("\"RADII\""), std::string::npos) << wrongRmin;
    EXPECT_NE(wrongRmin.find("RMIN = 1.000001 m"), std::string::npos) << wrongRmin;
    EXPECT_NE(wrongRmin.find("is 1 m"), std::string::npos) << wrongRmin;
    const std::string wrongRmax = withRadii(std::nullopt, 1.4 - 1e-6);
    EXPECT_NE(wrongRmax.find("RMAX = 1.399999 m"), std::string::npos) << wrongRmax;
    EXPECT_NE(wrongRmax.find("is 1.4 m"), std::string::npos) << wrongRmax;

    EXPECT_EQ(withRadii(1.0, 1.4), "");
    EXPECT_EQ(withRadii(std::nullopt, std::nullopt), "");
}

// A 60 deg map with F = r: without SYM the angle comes from the file; SYM = 6 matches it,
// SYM = 8 does not.
TEST_F(CyclotronSectorTest, SymmetryIsCheckedOnlyIfGiven) {
    const auto file = writeMap("sixty.dat", 7.5, [](int i, int) {
        return 10 * (1 + 0.1 * i);
    });
    for (const std::optional<int> symmetry : {std::optional<int>(), std::optional<int>(6)}) {
        auto sector = makeSector(file, symmetry);
        EXPECT_NEAR(
                fieldOf(*sector, Vector(1.2 * std::cos(1.0), 0.0, 1.2 * std::sin(1.0)))(1), 1.2,
                1e-14);
    }

    const std::string error = messageOf([&] {
        makeSector(file, 8, "EIGHT");
    });
    EXPECT_NE(error.find("\"EIGHT\""), std::string::npos) << error;
    EXPECT_NE(error.find("1.0471975511966 rad"), std::string::npos) << error;
    EXPECT_NE(error.find("SYM = 8"), std::string::npos) << error;
    EXPECT_NE(error.find("0.785398163397448 rad"), std::string::npos) << error;
}

// A full-circle map with F = r, with SYM = 1 and without SYM: field at every angle, also just
// below 0 and 360 deg, and a field extent and lookup box from -rmax to rmax in x and z.
TEST_F(CyclotronSectorTest, FullCircleSector) {
    const auto file   = writeMap("full.dat", 45, [](int i, int) {
        return 10 * (1 + 0.1 * i);
    });
    const double edge = 1.4 + PSI2DMagnetoStatic::boxMargin;
    for (const std::optional<int> symmetry : {std::optional<int>(1), std::optional<int>()}) {
        auto sector   = makeSector(file, symmetry);
        double zBegin = 0, zEnd = 0;
        sector->getFieldExtent(zBegin, zEnd);
        EXPECT_NEAR(zBegin, -edge, 1e-12);
        EXPECT_NEAR(zEnd, edge, 1e-12);
        EXPECT_NEAR(sector->getGeometry().getStartZ(), -edge, 1e-12);
        EXPECT_NEAR(sector->getGeometry().getElementLength(), 2 * edge, 1e-12);
        const auto [lower, upper] = sector->getLocalSupportBox(0.5).getCorners();
        for (const unsigned d : {0u, 2u}) {
            EXPECT_NEAR(lower[d], -edge, 1e-12) << d;
            EXPECT_NEAR(upper[d], edge, 1e-12) << d;
        }

        for (const double theta : {-1e-12, 0.0, 1.0, 2.5, 4.0, 5.5, Physics::two_pi - 1e-12}) {
            const Vector R(1.2 * std::cos(theta), 0.0, 1.2 * std::sin(theta));
            EXPECT_NEAR(fieldOf(*sector, R)(1), 1.2, 1e-14) << theta;
        }
    }
}

// The box is only a first filter; it must not cut off a point the map has field at.
TEST_F(CyclotronSectorTest, EdgesOfTheWedgeHaveField) {
    const double y          = 0.01;
    const auto sameAsTheMap = [&](const std::string& file, int symmetry,
                                  const std::vector<Vector>& points) {
        auto sector                   = makeSector(file, symmetry);
        const PSI2DMagnetoStatic* map = mapOf(file);
        for (const Vector& R : points) {
            Vector E(0.0), expected(0.0);
            ASSERT_FALSE(map->getFieldstrength(R, E, expected)) << R;
            ASSERT_GT(expected(1), 0.5) << R;
            const Vector B = fieldOf(*sector, R);
            for (unsigned d = 0; d < 3; ++d) {
                EXPECT_EQ(B(d), expected(d)) << R;
            }
        }
    };

    sameAsTheMap(writeSloped(), 8, {Vector(1.0, y, 0.0), Vector(1.2, y, 0.0), Vector(1.4, y, 0.0)});

    // A sector of 180 deg (SYM 2) reaches its largest z at theta = 90 deg.
    const auto wide = writeMap("wide.dat", 22.5, [](int i, int j) {
        return 10 * (1 + 0.1 * i + 0.01 * j);
    });
    sameAsTheMap(wide, 2, {Vector(0.0, y, 1.4), Vector(1.4, y, 0.0)});
}

// Eight sectors with the same centre, sector k turned by THETA = -k*pi/4 as OpalElement does for
// a 6D pose. 1e-8 rad to either side of every seam exactly one sector has field, and it is
// F(r) = r. On the seam itself the rounding of the rotation decides: the local angle is off by up
// to about 2e-16 rad, so the point can be at theta = 2*pi/SYM in one sector and just below 0 in
// the next, and get no field (7 of these 24 points), or in principle be inside both.
TEST_F(CyclotronSectorTest, EightSectorsOwnEverySeamOnce) {
    const auto file = writeMap("radial.dat", 5.625, [](int i, int) {
        return 10 * (1 + 0.1 * i);
    });
    const Vector centre(-2.1314, 0.0, 0.0);
    std::vector<std::shared_ptr<ElementBase>> sectors;
    for (int k = 0; k < 8; ++k) {
        auto sector        = makeSector(file, 8, "SECTOR" + std::to_string(k));
        const double theta = -k * Physics::pi / 4;
        const Quaternion rotation(std::cos(0.5 * theta), 0, std::sin(0.5 * theta), 0);
        sector->setCSTrafoGlobal2Local(CoordinateSystemTrafo(centre, rotation.conjugate()));
        sectors.push_back(sector);
    }

    for (int seam = 0; seam < 8; ++seam) {
        for (const double offset : {-1e-8, 0.0, 1e-8}) {
            for (const double r : {1.05, 1.2, 1.35}) {
                const double phi = seam * Physics::pi / 4 + offset;
                const Vector lab = centre + Vector(r * std::cos(phi), 0.0, r * std::sin(phi));
                int owners       = 0;
                double sum       = 0.0;
                for (const auto& element : sectors) {
                    const Vector local = OpalBeamline::transformToLocalCS(element, lab);
                    const Vector B     = fieldOf(static_cast<CyclotronSector&>(*element), local);
                    if (B(1) != 0.0) ++owners;
                    sum += B(1);
                }
                if (offset != 0.0) {
                    EXPECT_EQ(owners, 1) << "seam " << seam << ", offset " << offset << ", r " << r;
                }
                EXPECT_NEAR(sum, owners * r, 1e-12) << "seam " << seam << ", offset " << offset;
            }
        }
    }
}

TEST_F(CyclotronSectorTest, CoilShape) {
    // The coil of the PSI Ring input.
    const double rmin = 4.35, rmax = 4.47, bmax = 1.4e-3, slope = 600;
    const TrimCoil coil{rmin, rmax, bmax, slope};
    const auto added = [](const TrimCoil& coil, double r, double y) {
        double br = 0.0, by = 0.0;
        coil.add(r, y, br, by);
        return std::pair{br, by};
    };

    double br = 0.3, by = 0.7;
    TrimCoil{rmin, rmax, 0.0, slope}.add(4.41, 0.01, br, by);
    EXPECT_EQ(br, 0.3);
    EXPECT_EQ(by, 0.7);

    // Below RMIN, at the middle, above RMAX.
    for (const double r : {4.30, 4.41, 4.52}) {
        const double q = (r < 0.5 * (rmin + rmax) ? r - rmin : rmax - r) * slope;
        const double u = 1 / (1 + std::pow(10.0, 0.03 * (q - 4)));
        const double v = 1 / (1 + std::pow(10.0, -0.2 * (q - 8)));
        EXPECT_NEAR(added(coil, r, 0.02).second, bmax * (-3 + 3 * u + 5 * v) / 2.78, 1e-18) << r;
    }

    // Mirrored about the middle; B_r is proportional to y, B_y does not depend on it.
    const double middle = 0.5 * (rmin + rmax);
    for (const double d : {0.01, 0.05, 0.2}) {
        const auto [brInner, byInner] = added(coil, middle - d, 0.01);
        const auto [brOuter, byOuter] = added(coil, middle + d, 0.01);
        EXPECT_NEAR(byInner, byOuter, 1e-15) << d;
        EXPECT_NEAR(brInner, brOuter, 1e-13) << d;

        EXPECT_EQ(added(coil, middle - d, 0.0).first, 0.0);
        const auto [brTwice, byTwice] = added(coil, middle - d, 0.02);
        EXPECT_NEAR(brTwice, 2 * brInner, 1e-15 * std::abs(brInner)) << d;
        EXPECT_EQ(byTwice, byInner) << d;
    }
}

TEST_F(CyclotronSectorTest, CoilsAddInsideTheRangeOnlyAndIgnoreBScale) {
    const auto file = writeSloped();
    const std::vector<TrimCoil> coils{{1.15, 1.25, 0.1, 50.0}, {1.3, 1.36, -0.05, 200.0}};
    auto sector = std::make_shared<CyclotronSector>("SECTOR");
    sector->setFieldMapFN(file);
    sector->setBScale(2.0);
    sector->setTrimCoils(coils);
    sector->initialise(nullptr);
    const PSI2DMagnetoStatic* map = mapOf(file);

    const auto at = [](double r, double theta, double y) {
        return Vector(r * std::cos(theta), y, r * std::sin(theta));
    };
    for (const double r : {1.001, 1.05, 1.2, 1.33, 1.399}) {
        for (const double theta : {0.0, 0.3, 0.78}) {
            for (const double y : {0.0, 0.01, -0.04}) {
                const Vector R = at(r, theta, y);
                Vector E(0.0), mapB(0.0);
                ASSERT_FALSE(map->getFieldstrength(R, E, mapB)) << R;
                double br = 0.0, by = 0.0;
                for (const TrimCoil& coil : coils) {
                    coil.add(r, y, br, by);
                }
                const Vector expected = 2.0 * mapB + Vector(br * R(0) / r, by, br * R(2) / r);
                const Vector B        = fieldOf(*sector, R);
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_NEAR(B(d), expected(d), 1e-14) << R;
                }
            }
        }
    }

    // Outside the angle range, the radial range of the map, and VMIN .. VMAX (+-0.05 m).
    for (const Vector& R :
         {at(1.2, -1e-3, 0.0), at(1.2, Physics::pi / 4 + 1e-6, 0.0), at(0.99, 0.3, 0.0),
          at(1.41, 0.3, 0.0), at(1.2, 0.3, 0.051), at(1.2, 0.3, -0.051)}) {
        const Vector B = fieldOf(*sector, R);
        for (unsigned d = 0; d < 3; ++d) {
            EXPECT_EQ(B(d), 0.0) << R;
        }
    }
}

// Eight sectors of the sloped map around a centre away from the lab origin, sector k turned by
// THETA = -k*pi/4 and with BSCALE = k + 1, so a wrong rotation direction or sector order shows
// as wrong values. The cylindrical dump around the centre puts sector k from phi = k*45 deg on.
TEST_F(CyclotronSectorTest, CylindricalDumpShowsTheMapAtItsNodes) {
    const auto file = writeSloped();
    const Vector centre(-2.1314, 0.01, 0.4);
    ElementSet sectors;
    for (int k = 0; k < 8; ++k) {
        auto sector = std::make_shared<CyclotronSector>("SECTOR" + std::to_string(k));
        sector->setFieldMapFN(file);
        sector->setBScale(k + 1);
        sector->initialise(nullptr);
        const double theta = -k * Physics::pi / 4;
        const Quaternion rotation(std::cos(0.5 * theta), 0, std::sin(0.5 * theta), 0);
        sector->setCSTrafoGlobal2Local(CoordinateSystemTrafo(centre, rotation.conjugate()));
        sectors.insert(sector);
    }

    // The map has 5 radii from 1 m in steps of 0.1 m and 8 angles of 5.625 deg. The first and
    // last radius are left out: rounding can put them just outside the map.
    opalx::run::EMFieldDumpDescription dump;
    dump.fileName    = (directory_.path() / "dump.dat").string();
    dump.cylindrical = true;
    dump.start       = {1.1, 0.0, 0.0, 0.0};
    dump.spacing     = {0.1, 5.625 * Units::deg2rad, 0.1, 1.0};
    dump.steps       = {3, 64, 1, 1};
    dump.origin      = {centre(0), centre(1), centre(2)};
    writeEMFieldDumps({dump}, sectors);

    std::ifstream in(dump.fileName);
    int lines = 0;
    in >> lines;
    EXPECT_EQ(lines, 3 * 64);
    std::string header;
    for (int n = 0; n < 12; ++n) {
        std::getline(in, header);
    }
    int checked = 0;
    for (int n = 0; n < lines; ++n) {
        double r, phi, y, t, br, bphi, by, er, ephi, ey;
        in >> r >> phi >> y >> t >> br >> bphi >> by >> er >> ephi >> ey;
        ASSERT_TRUE(in) << n;
        const int i    = static_cast<int>(std::lround((r - 1.0) / 0.1));
        const int node = static_cast<int>(std::lround(phi / 5.625));
        const int k = node / 8, j = node % 8;
        // Each sector rounds the angle in its own frame, so a point within about 2e-16 rad of a
        // seam (j = 0) can get field from no sector.
        if (j == 0) continue;
        ++checked;
        EXPECT_NEAR(by, (k + 1) * (1 + 0.1 * i + 0.01 * j), 1e-9) << "r " << r << ", phi " << phi;
        EXPECT_NEAR(br, 0.0, 1e-9) << "r " << r << ", phi " << phi;
        EXPECT_NEAR(bphi, 0.0, 1e-9) << "r " << r << ", phi " << phi;
    }
    EXPECT_EQ(checked, 3 * 56);
}
