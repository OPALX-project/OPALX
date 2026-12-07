/**
 * \file TestFieldmapElement.cpp
 * \brief Unit tests for the FIELDMAP element
 *
 * Tests cover:
 * - The element's box comes from the map's extent, not from the deck
 * - The field is the map's field, times BSCALE
 * - Leaving the map transversely means no field, and is NOT a loss
 * - A genuine aperture hit still is a loss
 * - The geometry starts where the map starts, so markOutsideAperture gates on the field
 *   window, not on [0, L]
 * - getSupportEnvelope: aperture first, map extent second, false for a 1D map
 * - Time-dependent (RF) maps are rejected; the static readers say isStatic(), FM2DDynamic not
 * - Type name and field extent
 */

#include "AbsBeamline/FieldmapElement.h"
#include "AbstractObjects/OpalData.h"
#include "BeamlineGeometry/Geometry.h"
#include "Fields/Fieldmap.h"
#include "Ippl.h"
#include "PartBunch/BunchStateHandler.h"
#include "PartBunch/ParticleContainer.hpp"
#include "Utilities/GeneralOpalException.h"
#include "Utilities/Options.h"

#include "gtest/gtest.h"

#include "../TemporaryDirectory.h"

extern Inform* gmsg;

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {

    /// Uniform Bz over a cylinder, in the G4beamline `cylinder` format. That reader stores
    /// absolute Tesla and does not normalise, so the tabulated value is what comes back and
    /// the expected numbers below are exact.
    std::string writeUniformCylinderMap(
            const std::string& path, double z0_mm, int nZ, double dZ_mm, int nR, double dR_mm,
            double bz, double br = 0.0) {
        std::ofstream f(path);
        f << "param normB=1. current=1.\n";
        f << "cylinder Z0=" << z0_mm << " nZ=" << nZ << " dZ=" << dZ_mm << " nR=" << nR
          << " dR=" << dR_mm << "\n";
        f << "Bz\n";
        for (int iz = 0; iz < nZ; ++iz) {
            for (int ir = 0; ir < nR; ++ir) {
                f << bz << (ir + 1 == nR ? '\n' : '\t');
            }
        }
        f << "Br\n";
        for (int iz = 0; iz < nZ; ++iz) {
            for (int ir = 0; ir < nR; ++ir) {
                f << br << (ir + 1 == nR ? '\n' : '\t');
            }
        }
        return path;
    }

    /// A one-dimensional on-axis map. It has no transverse extent at all: its off-axis field
    /// is an expansion about the axis rather than a tabulated box.
    std::string writeAstra1DMap(
            const std::string& path, const std::vector<double>& z_m,
            const std::vector<double>& bz) {
        std::ofstream f(path);
        f << "AstraMagnetoStatic 8 TRUE\n";
        for (std::size_t i = 0; i < z_m.size(); ++i) {
            f << z_m[i] << " " << bz[i] << "\n";
        }
        return path;
    }

    /// A time-dependent map, which the element must refuse.
    std::string writeFM2DDynamicMap(const std::string& path) {
        std::ofstream f(path);
        f << "2DDynamic XZ\n";
        f << "0.0 10.0 4\n";  // z from/to [cm], intervals
        f << "100.0\n";       // frequency [MHz]
        f << "0.0 3.0 3\n";   // r from/to [cm], intervals
        for (int i = 0; i < 5 * 4; ++i) {
            f << "1.0 0.0 0.0 0.0\n";
        }
        return path;
    }

}  // namespace

class FieldmapElementTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        int argc    = 0;
        char** argv = nullptr;
        ippl::initialize(argc, argv);
        gmsg                = new Inform(nullptr, -1);
        Options::enableHDF5 = false;
    }

    static void TearDownTestSuite() {
        delete gmsg;
        gmsg = nullptr;
        ippl::finalize();
    }

    void SetUp() override {
        oldInputFn_ = OpalData::getInstance()->getInputFn();
        directory_.create("opalx-fieldmap-element");
        const auto* info = ::testing::UnitTest::GetInstance()->current_test_info();
        testStem_        = std::string("fieldmapelement_") + info->name();
        OpalData::getInstance()->storeInputFn((directory_.path() / (testStem_ + ".opal")).string());
    }

    void TearDown() override {
        for (const auto& file : mapFiles_) {
            Fieldmap::freeMap(file);
        }
        mapFiles_.clear();
        OpalData::getInstance()->storeInputFn(oldInputFn_);
        directory_.reset();
    }

    /// Release cached maps before removing this test's directory in TearDown.
    std::string track(const std::string& path) {
        mapFiles_.push_back(path);
        return path;
    }

    std::string mapPath(const std::string& suffix) const {
        return (directory_.path() / (testStem_ + suffix)).string();
    }

    opalx::test::TemporaryDirectory directory_;
    std::string oldInputFn_;
    std::string testStem_;
    std::vector<std::string> mapFiles_;
};

// The element's box is the map's box. Nothing about it comes from the deck.
TEST_F(FieldmapElementTest, BoxComesFromTheMap) {
    // z = 100 .. 600 mm, r = 0 .. 40 mm.
    const auto file = track(mapPath("_box.g4blmap"));
    writeUniformCylinderMap(file, 100.0, 11, 50.0, 5, 10.0, 0.25);

    FieldmapElement element("FM_BOX");
    element.setFieldMapFN(file);
    ASSERT_EQ(element.getGeometry().getElementLength(), 0.0);  // nothing set at parse time

    element.initialise(nullptr);

    double zBegin = 0.0, zEnd = 0.0;
    element.getFieldExtent(zBegin, zEnd);
    EXPECT_NEAR(zBegin, 0.100, 1e-12);
    EXPECT_NEAR(zEnd, 0.600, 1e-12);
    EXPECT_NEAR(element.getGeometry().getElementLength(), 0.500, 1e-12);
    // The body starts where the map starts, not at the local origin.
    EXPECT_NEAR(element.getGeometry().getStartZ(), 0.100, 1e-12);
    EXPECT_NEAR(element.getGeometry().getEdgeToBegin().getOrigin()(2), 0.100, 1e-12);
    EXPECT_NEAR(element.getGeometry().getEdgeToEnd().getOrigin()(2), 0.600, 1e-12);

    EXPECT_TRUE(element.hasTransverseExtent());
    double h = 0.0, v = 0.0;
    ASSERT_TRUE(element.getSupportEnvelope(h, v));
    EXPECT_NEAR(h, 0.040, 1e-12);
    EXPECT_NEAR(v, 0.040, 1e-12);

    // Without an APERTURE the element's grid box is the map: r < 40 mm across, z = 100 .. 600
    // mm along, not the 0.5 m reach.
    const auto [lower, upper] = element.getLocalSupportBox(0.5).getCorners();
    EXPECT_NEAR(lower[0], -0.040, 1e-12);
    EXPECT_NEAR(upper[1], 0.040, 1e-12);
    EXPECT_NEAR(lower[2], 0.100, 1e-12);
    EXPECT_NEAR(upper[2], 0.600, 1e-12);
}

// The field is the map's field, and BSCALE is a plain multiplier on it -- not a normalised
// strength. The G4beamline reader stores absolute Tesla, so 1.0 gives the tabulated value back.
TEST_F(FieldmapElementTest, FieldIsTheMapTimesBScale) {
    const auto file = track(mapPath("_bscale.g4blmap"));
    writeUniformCylinderMap(file, 0.0, 11, 100.0, 5, 10.0, 0.25);

    FieldmapElement element("FM_BSCALE");
    element.setFieldMapFN(file);
    element.setBScale(2.0);
    element.initialise(nullptr);
    Fieldmap::readMap(file);

    const Vector_t<double, 3> R(0.0, 0.0, 0.5);
    const Vector_t<double, 3> P(0.0);
    Vector_t<double, 3> E(0.0), B(0.0);
    element.applyOnHost(R, 0.0, E, B);

    EXPECT_NEAR(B(0), 0.0, 1e-12);
    EXPECT_NEAR(B(1), 0.0, 1e-12);
    EXPECT_NEAR(B(2), 0.5, 1e-12);  // 0.25 T x BSCALE 2

    // apply() accumulates, like every other element.
    element.applyOnHost(R, 0.0, E, B);
    EXPECT_NEAR(B(2), 1.0, 1e-12);
}

// Without an APERTURE the map is the whole element: past the map's radius there is no field and
// no material, so the particle is not lost.
TEST_F(FieldmapElementTest, OutsideTheMapMeansNoFieldAndNoLoss) {
    const auto file = track(mapPath("_oob.g4blmap"));
    writeUniformCylinderMap(file, 0.0, 11, 100.0, 5, 10.0, 0.25);  // r up to 40 mm

    FieldmapElement element("FM_OOB");
    element.setFieldMapFN(file);
    element.initialise(nullptr);
    Fieldmap::readMap(file);

    const Vector_t<double, 3> P(0.0);

    // Well inside the z range, past the map's radius.
    const Vector_t<double, 3> outside(0.1, 0.0, 0.5);
    Vector_t<double, 3> E(0.0), B(0.0);
    element.applyOnHost(outside, 0.0, E, B);
    EXPECT_NEAR(B(2), 0.0, 1e-12);
    EXPECT_FALSE(element.isInside(outside));
    element.applyOnHost(outside, 0.0, E, B);
    EXPECT_FALSE(element.getRegions().inLossRegion(outside));
    EXPECT_NEAR(B(2), 0.0, 1e-12);

    // Inside, the same call gives the field and reports no loss.
    const Vector_t<double, 3> inside(0.0, 0.0, 0.5);
    B = 0.0;
    element.applyOnHost(inside, 0.0, E, B);
    EXPECT_FALSE(element.getRegions().inLossRegion(inside));
    EXPECT_NEAR(B(2), 0.25, 1e-12);
}

// An APERTURE wider than the map leaves a field-free gap between them: no field, no loss.
TEST_F(FieldmapElementTest, MapNarrowerThanTheApertureLeavesAFieldFreeGap) {
    const auto file = track(mapPath("_gap.g4blmap"));
    writeUniformCylinderMap(file, 0.0, 11, 100.0, 5, 10.0, 0.25);  // r up to 40 mm

    FieldmapElement element("FM_GAP");
    element.setFieldMapFN(file);
    element.setAperture(ApertureType::ELLIPTICAL, {0.2, 0.2});
    element.initialise(nullptr);
    Fieldmap::readMap(file);

    const Vector_t<double, 3> P(0.0);
    const Vector_t<double, 3> gap(0.1, 0.0, 0.5);
    Vector_t<double, 3> E(0.0), B(0.0);
    element.applyOnHost(gap, 0.0, E, B);
    EXPECT_NEAR(B(2), 0.0, 1e-12);
    element.applyOnHost(gap, 0.0, E, B);
    EXPECT_FALSE(element.getRegions().inLossRegion(gap));
    EXPECT_NEAR(B(2), 0.0, 1e-12);
    EXPECT_FALSE(element.getRegions().inLossRegion(gap));

    // Past the APERTURE it is material again.
    EXPECT_TRUE(element.getRegions().inLossRegion(Vector_t<double, 3>(0.3, 0.0, 0.5)));
}

// A real aperture hit is still a loss, so the benign case above is not just "never true".
TEST_F(FieldmapElementTest, ApertureHitIsStillALoss) {
    const auto file = track(mapPath("_apert.g4blmap"));
    writeUniformCylinderMap(file, 0.0, 11, 100.0, 5, 10.0, 0.25);

    FieldmapElement element("FM_APERT");
    element.setFieldMapFN(file);
    element.setAperture(ApertureType::ELLIPTICAL, {0.01, 0.01});
    element.initialise(nullptr);
    Fieldmap::readMap(file);

    const Vector_t<double, 3> P(0.0);
    Vector_t<double, 3> E(0.0), B(0.0);

    // Inside the field window in z, outside the 10 mm aperture.
    element.applyOnHost(Vector_t<double, 3>(0.02, 0.0, 0.5), 0.0, E, B);
    EXPECT_TRUE(element.getRegions().inLossRegion(Vector_t<double, 3>(0.02, 0.0, 0.5)));

    // Outside the field window in z, the aperture is not enforced.
    element.applyOnHost(Vector_t<double, 3>(0.02, 0.0, 5.0), 0.0, E, B);
    EXPECT_FALSE(element.getRegions().inLossRegion(Vector_t<double, 3>(0.02, 0.0, 5.0)));
}

// A configured aperture wins over the map extent, because it is the physical bore.
TEST_F(FieldmapElementTest, ApertureWinsOverTheMapExtentForTheEnvelope) {
    const auto file = track(mapPath("_env.g4blmap"));
    writeUniformCylinderMap(file, 0.0, 11, 100.0, 9, 10.0, 0.25);  // r up to 80 mm

    FieldmapElement element("FM_ENV");
    element.setFieldMapFN(file);
    element.setAperture(ApertureType::ELLIPTICAL, {0.03, 0.02});
    element.initialise(nullptr);

    double h = 0.0, v = 0.0;
    ASSERT_TRUE(element.getSupportEnvelope(h, v));
    EXPECT_NEAR(h, 0.03, 1e-12);
    EXPECT_NEAR(v, 0.02, 1e-12);
}

// A one-dimensional map declares no transverse extent. That is not an error: the element
// loads, takes its length from the map, and simply has no envelope to report.
TEST_F(FieldmapElementTest, OneDimensionalMapHasNoTransverseExtent) {
    const auto file = track(mapPath("_1d.astra"));
    writeAstra1DMap(file, {0.0, 0.25, 0.5, 0.75, 1.0}, {1.0, 1.0, 1.0, 1.0, 1.0});

    FieldmapElement element("FM_1D");
    element.setFieldMapFN(file);
    element.initialise(nullptr);

    EXPECT_FALSE(element.hasTransverseExtent());
    double h = 0.0, v = 0.0;
    EXPECT_FALSE(element.getSupportEnvelope(h, v));

    // The length still comes from the map.
    EXPECT_NEAR(element.getGeometry().getElementLength(), 1.0, 1e-9);
}

// Time-dependent maps are refused. Their readers ignore the scale argument and their phase
// lives on the element rather than in the map, so RFCAVITY is the element for those.
TEST_F(FieldmapElementTest, DynamicMapIsRejected) {
    const auto file = track(mapPath("_dyn.map"));
    writeFM2DDynamicMap(file);

    FieldmapElement element("FM_DYN");
    element.setFieldMapFN(file);
    EXPECT_THROW(element.initialise(nullptr), GeneralOpalException);
}

// The element asks the map whether it is static: the four static readers say yes, an RF map no.
TEST_F(FieldmapElementTest, OnlyStaticMapsSayStatic) {
    const auto cylinder = track(mapPath("_cylinder.g4blmap"));
    writeUniformCylinderMap(cylinder, 0.0, 11, 100.0, 5, 10.0, 0.25);
    const auto astra = track(mapPath("_astra.txt"));
    writeAstra1DMap(astra, {0.0, 0.25, 0.5, 0.75, 1.0}, {1.0, 1.0, 1.0, 1.0, 1.0});
    const auto fm2d = track(mapPath("_fm2d.txt"));
    {
        std::ofstream f(fm2d);
        f << "2DMagnetoStatic XZ\n0.0 10.0 4\n0.0 3.0 3\n";
        for (int i = 0; i < 5 * 4; ++i) {
            f << "1.0 0.0\n";
        }
    }
    const auto grid = track(mapPath("_grid.g4blmap"));
    {
        std::ofstream f(grid);
        f << "grid X0=0 Y0=0 Z0=0 nX=2 nY=2 nZ=2 dX=1 dY=1 dZ=1\ndata\n";
    }

    for (const auto& file : {cylinder, astra, fm2d, grid}) {
        EXPECT_TRUE(Fieldmap::getFieldmap(file)->isStatic()) << file;
    }

    const auto dynamic = track(mapPath("_dynamic.txt"));
    writeFM2DDynamicMap(dynamic);
    EXPECT_FALSE(Fieldmap::getFieldmap(dynamic)->isStatic());
}

TEST_F(FieldmapElementTest, MissingFieldMapIsRejected) {
    FieldmapElement element("FM_NONE");
    EXPECT_THROW(element.initialise(nullptr), GeneralOpalException);
}

TEST_F(FieldmapElementTest, ReportsItsOwnType) {
    FieldmapElement element("FM_TYPE");
    EXPECT_EQ(element.getType(), ElementType::FIELDMAP);
    EXPECT_EQ(element.getTypeString(), "Fieldmap");
}

// isInside uses the field window, so an element whose map does not start at z = 0 is
// selected over the map's own interval rather than over [0, L].
TEST_F(FieldmapElementTest, SelectionFollowsTheOffsetFieldWindow) {
    const auto file = track(mapPath("_offset.g4blmap"));
    writeUniformCylinderMap(file, 200.0, 11, 50.0, 5, 10.0, 0.25);  // z = 200 .. 700 mm

    FieldmapElement element("FM_OFFSET");
    element.setFieldMapFN(file);
    element.initialise(nullptr);

    // Inside [0, L) = [0, 0.5) but before the field starts: not selected.
    EXPECT_FALSE(element.isInside(Vector_t<double, 3>(0.0, 0.0, 0.1)));
    // Inside the field window: selected.
    EXPECT_TRUE(element.isInside(Vector_t<double, 3>(0.0, 0.0, 0.3)));
    // Past the field window: not selected.
    EXPECT_FALSE(element.isInside(Vector_t<double, 3>(0.0, 0.0, 0.8)));
}

// markOutsideAperture gates on the field window [zBegin, zEnd), not on [0, L]. The two differ
// whenever the map's z range does not start at zero, and this map starts at 200 mm. The check is
// ElementBase's, which reads the start from the geometry.
TEST_F(FieldmapElementTest, ScrapingFollowsTheOffsetFieldWindow) {
    const auto file = track(mapPath("_scrape.g4blmap"));
    writeUniformCylinderMap(file, 200.0, 11, 50.0, 5, 10.0, 0.25);  // z = 200 .. 700 mm

    FieldmapElement element("FM_SCRAPE");
    element.setFieldMapFN(file);
    element.setAperture(ApertureType::ELLIPTICAL, {0.01, 0.01});
    element.setFlagDeleteOnTransverseExit(true);
    element.initialise(nullptr);

    const Vector_t<int, 3> nr(8);
    const Vector_t<double, 3> rmin(-1.0);
    const Vector_t<double, 3> hr(0.25);
    ippl::NDIndex<3> domain;
    for (unsigned d = 0; d < 3; ++d) {
        domain[d] = ippl::Index(nr[d]);
    }
    std::array<bool, 3> decomp{true, true, true};
    ippl::UniformCartesian<double, 3> mesh(domain, hr, rmin);
    ippl::FieldLayout<3> layout(MPI_COMM_WORLD, domain, decomp, false);

    auto pc = std::make_shared<ParticleContainer_t>(mesh, layout);
    pc->setBunchStateHandler(std::make_shared<BunchStateHandler>());
    pc->allocateParticles(3);
    pc->createParticles(3);

    auto R     = pc->R.getView();
    auto hostR = Kokkos::create_mirror_view(R);
    hostR(0)   = Vector_t<double, 3>(0.05, 0.0, 0.100);  // outside the aperture, BEFORE the field
    hostR(1)   = Vector_t<double, 3>(0.05, 0.0, 0.400);  // outside the aperture, inside the field
    hostR(2)   = Vector_t<double, 3>(0.00, 0.0, 0.400);  // inside both
    Kokkos::deep_copy(R, hostR);

    // Only the middle one is inside the field window, so only it is scraped. Gating on [0, L)
    // instead would have caught the first and missed the second.
    EXPECT_EQ(element.markOutsideAperture(pc, {}), 1u);

    auto invalid     = pc->InvalidMask.getView();
    auto hostInvalid = Kokkos::create_mirror_view(invalid);
    Kokkos::deep_copy(hostInvalid, invalid);
    EXPECT_FALSE(hostInvalid(0));
    EXPECT_TRUE(hostInvalid(1));
    EXPECT_FALSE(hostInvalid(2));
}
