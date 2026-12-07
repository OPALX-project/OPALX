/**
 * \file TestOpalCyclotronSector.cpp
 * \brief Unit tests for the CYCLOTRONSECTOR input element
 *
 * Tests cover:
 * - Each rejected input stops with its own message
 * - The built element has the sector type and the values given
 * - SYM may be left out; given, it is checked against the map
 * - A pose (X, Z, THETA) puts the map's origin and x axis where it says
 * - TRIMCOIL: each bad coil value is rejected; a sector gets every coil it lists; an unknown coil
 *   name is rejected
 */

#include "AbsBeamline/CyclotronSector.h"
#include "Attributes/Attributes.h"
#include "Elements/OpalBeamline.h"
#include "Elements/OpalCyclotronSector.h"
#include "Elements/OpalTrimCoil.h"
#include "Fields/Fieldmap.h"
#include "Ippl.h"
#include "Physics/Physics.h"
#include "Utilities/GeneralOpalException.h"
#include "Utilities/OpalException.h"

#include "gtest/gtest.h"

#include "../KeywordObjects.h"
#include "../PSISectorMap.h"
#include "../TemporaryDirectory.h"

#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

extern Inform* gmsg;

class OpalCyclotronSectorTest : public ::testing::Test {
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

    void SetUp() override {
        directory_.create("opalx-opal-cyclotron-sector");
        // 45 deg, r = 1 .. 1.4 m, F = (1 + 0.1 i + 0.01 j) T.
        file_ = (directory_.path() / "sector.dat").string();
        opalx::test::writePSISectorMap(file_, 5, 8, 1000, 100, 0, 5.625, [](int i, int j) {
            return 10 * (1 + 0.1 * i + 0.01 * j);
        });
    }

    void TearDown() override {
        OpalTrimCoil::clearCoils();
        Fieldmap::clearDictionary();
        directory_.reset();
    }

    /**
     * @brief A TRIMCOIL @p name with RMIN = 1.15, RMAX = 1.25, BMAX = 0.1 and SLPTC = 50, then
     *        @p change applied, as an input file would define it.
     */
    static std::unique_ptr<OpalTrimCoil> makeCoil(
            const std::string& name, const std::function<void(OpalTrimCoil&)>& change = {}) {
        auto coil = opalx::test::makeKeywordObject<OpalTrimCoil>("TRIMCOIL", name);
        Attributes::setReal(*coil->findAttribute("RMIN"), 1.15);
        Attributes::setReal(*coil->findAttribute("RMAX"), 1.25);
        Attributes::setReal(*coil->findAttribute("BMAX"), 0.1);
        Attributes::setReal(*coil->findAttribute("SLPTC"), 50);
        if (change) change(*coil);
        return coil;
    }

    /// A CYCLOTRONSECTOR "SM0" with FMAPFN and X = 0 set, then @p change applied, as an input
    /// file would define it.
    std::unique_ptr<OpalCyclotronSector> makeSector(
            const std::function<void(OpalCyclotronSector&)>& change = {}) const {
        auto sector = opalx::test::makeKeywordObject<OpalCyclotronSector>("CYCLOTRONSECTOR", "SM0");
        Attributes::setString(*sector->findAttribute("FMAPFN"), file_);
        Attributes::setReal(*sector->findAttribute("X"), 0.0);
        if (change) change(*sector);
        return sector;
    }

    /// The message building @p sector throws, or "" if it builds.
    static std::string buildError(const OpalCyclotronSector& sector) {
        try {
            opalx::test::buildFrom(sector);
        } catch (const OpalException& e) {
            return e.what();
        }
        return "";
    }

    /// Set the real attribute @p name to @p value.
    static std::function<void(OpalCyclotronSector&)> setReal(
            const std::string& name, double value) {
        return [name, value](OpalCyclotronSector& sector) {
            Attributes::setReal(*sector.findAttribute(name), value);
        };
    }

    opalx::test::TemporaryDirectory directory_;
    std::string file_;
};

TEST_F(OpalCyclotronSectorTest, EachBadInputIsRejected) {
    const double inf = std::numeric_limits<double>::infinity();
    const std::vector<std::pair<std::function<void(OpalCyclotronSector&)>, std::string>> cases{
            {setReal("ELEMEDGE", 0.0), "cannot be placed with ELEMEDGE"},
            {setReal("L", 1.0), "takes no L"},
            {[](OpalCyclotronSector& sector) {
                 Attributes::setString(*sector.findAttribute("APERTURE"), "CIRCLE(0.1)");
             },
             "does not delete particles; its field ends at VMIN, VMAX and at the radial range"},
            {[](OpalCyclotronSector& sector) {
                 Attributes::setString(*sector.findAttribute("FMAPFN"), "");
             },
             "requires FMAPFN"},
            {setReal("SYM", 0.0), "SYM must be a whole number of at least 1, not 0."},
            {setReal("SYM", 1.5), "SYM must be a whole number of at least 1, not 1.5."},
            {setReal("SYM", -2.0), "SYM must be a whole number of at least 1, not -2."},
            {setReal("VMIN", 0.05), "VMIN < VMAX, not VMIN = 0.05 m, VMAX = 0.05 m."},
            {setReal("VMAX", inf), "VMIN and VMAX must be finite"},
            {setReal("BSCALE", inf), "BSCALE must be finite"},
    };
    for (const auto& [change, message] : cases) {
        const std::string error = buildError(*makeSector(change));
        EXPECT_EQ(error.rfind("SM0: ", 0), 0u) << error;
        EXPECT_NE(error.find(message), std::string::npos) << error;
    }
}

TEST_F(OpalCyclotronSectorTest, BuiltElementHasTheValuesGiven) {
    auto built = opalx::test::buildFrom(*makeSector([](OpalCyclotronSector& sector) {
        Attributes::setReal(*sector.findAttribute("SYM"), 8);
        Attributes::setReal(*sector.findAttribute("RMIN"), 1.0);
        Attributes::setReal(*sector.findAttribute("RMAX"), 1.4);
        Attributes::setReal(*sector.findAttribute("VMIN"), -0.03);
        Attributes::setReal(*sector.findAttribute("VMAX"), 0.04);
        Attributes::setReal(*sector.findAttribute("BSCALE"), 2.0);
    }));
    EXPECT_EQ(built->getType(), ElementType::CYCLOTRONSECTOR);
    auto* sector = dynamic_cast<CyclotronSector*>(built.get());
    ASSERT_NE(sector, nullptr);
    EXPECT_EQ(sector->getFieldMapFN(), file_);

    // SYM, RMIN and RMAX match the map, so initialise() accepts them.
    sector->initialise(nullptr);
    const auto range = sector->getFieldMapRange();
    ASSERT_TRUE(range.has_value());
    EXPECT_NEAR(range->centreY - range->halfY, -0.03, 1e-15);
    EXPECT_NEAR(range->centreY + range->halfY, 0.04, 1e-15);

    // The field is BSCALE times the map's.
    const Vector R(1.2 * std::cos(0.3), 0.01, 1.2 * std::sin(0.3));
    Vector E(0.0), B(0.0), mapB(0.0);
    sector->applyOnHost(R, 0.0, E, B);
    Fieldmap::getFieldmap(file_, false, false, TPSI2DMagnetoStatic)->getFieldstrength(R, E, mapB);
    for (unsigned d = 0; d < 3; ++d) {
        EXPECT_NEAR(B(d), 2.0 * mapB(d), 1e-14);
    }

    // SYM and RMIN reach the element: values that do not match the map stop initialise().
    for (const auto& change : {setReal("SYM", 6), setReal("RMIN", 1.0 + 1e-6)}) {
        auto other = opalx::test::buildFrom(*makeSector(change));
        EXPECT_THROW(other->initialise(nullptr), GeneralOpalException);
    }
}

// A 60 deg map: without SYM the sector takes its angle from the file; SYM = 8 does not match it.
// SYM = 1 is a whole number of at least 1.
TEST_F(OpalCyclotronSectorTest, SymIsOptional) {
    const std::string sixty = (directory_.path() / "sixty.dat").string();
    opalx::test::writePSISectorMap(sixty, 5, 12, 1000, 100, 0, 5, [](int i, int) {
        return 10 * (1 + 0.1 * i);
    });
    const auto useSixty = [&sixty](OpalCyclotronSector& sector) {
        Attributes::setString(*sector.findAttribute("FMAPFN"), sixty);
    };
    auto noSym = opalx::test::buildFrom(*makeSector(useSixty));
    EXPECT_NO_THROW(noSym->initialise(nullptr));

    auto eight = opalx::test::buildFrom(*makeSector([&](OpalCyclotronSector& sector) {
        useSixty(sector);
        Attributes::setReal(*sector.findAttribute("SYM"), 8);
    }));
    EXPECT_THROW(eight->initialise(nullptr), GeneralOpalException);

    EXPECT_EQ(buildError(*makeSector(setReal("SYM", 1.0))), "");
}

// The sector's origin is at (X, Y, Z) and its x axis is turned by THETA about y: the local point
// at radius r and angle theta is the lab point (X, Y, Z) + (r cos(theta - THETA), y,
// r sin(theta - THETA)).
TEST_F(OpalCyclotronSectorTest, PosePutsTheMapOriginAndXAxisWhereItSays) {
    const double X = -2.1314, Z = 0.25, THETA = -Physics::pi / 4;
    auto built = opalx::test::buildFrom(*makeSector([&](OpalCyclotronSector& sector) {
        Attributes::setReal(*sector.findAttribute("X"), X);
        Attributes::setReal(*sector.findAttribute("Z"), Z);
        Attributes::setReal(*sector.findAttribute("THETA"), THETA);
    }));
    built->initialise(nullptr);
    const Fieldmap* map = Fieldmap::getFieldmap(file_, false, false, TPSI2DMagnetoStatic);

    for (const double theta : {0.1, 0.4, 0.7}) {
        const double r = 1.25, y = 0.01;
        const Vector lab(X + r * std::cos(theta - THETA), y, Z + r * std::sin(theta - THETA));
        const Vector local = OpalBeamline::transformToLocalCS(built, lab);
        EXPECT_NEAR(local(0), r * std::cos(theta), 1e-14);
        EXPECT_NEAR(local(1), y, 1e-14);
        EXPECT_NEAR(local(2), r * std::sin(theta), 1e-14);

        Vector E(0.0), B(0.0), mapB(0.0);
        built->applyOnHost(local, 0.0, E, B);
        map->getFieldstrength(Vector(r * std::cos(theta), y, r * std::sin(theta)), E, mapB);
        EXPECT_GT(mapB(1), 1.0);
        for (unsigned d = 0; d < 3; ++d) {
            EXPECT_NEAR(B(d), mapB(d), 1e-12) << theta;
        }
    }
}

TEST_F(OpalCyclotronSectorTest, EachBadCoilValueIsRejected) {
    const double inf   = std::numeric_limits<double>::infinity();
    const auto setReal = [](const std::string& name, double value) {
        return [name, value](OpalTrimCoil& coil) {
            Attributes::setReal(*coil.findAttribute(name), value);
        };
    };
    const std::vector<std::pair<std::function<void(OpalTrimCoil&)>, std::string>> cases{
            {[](OpalTrimCoil& coil) {
                 Attributes::setUpperCaseString(*coil.findAttribute("TYPE"), "PSI-BFIELD");
             },
             "TYPE must be \"PSI-BFIELD-MIRRORED\", not \"PSI-BFIELD\"."},
            {setReal("RMIN", inf), "RMIN must be finite, not inf."},
            {setReal("RMAX", -inf), "RMAX must be finite, not -inf."},
            {setReal("BMAX", std::nan("")), "BMAX must be finite, not nan."},
            {setReal("SLPTC", inf), "SLPTC must be finite, not inf."},
            {setReal("RMIN", 0.0), "RMIN must be above 0, not 0 m."},
            {setReal("RMAX", 1.15), "RMAX must be above RMIN = 1.15 m, not 1.15 m."},
            {setReal("SLPTC", -600), "SLPTC must be above 0, not -600 1/m."},
    };
    for (const auto& [change, message] : cases) {
        std::string error;
        try {
            opalx::test::registerModel(*makeCoil("TCBAD", change));
        } catch (const OpalException& e) {
            error = e.what();
        }
        EXPECT_EQ(error.rfind("TRIMCOIL \"TCBAD\": ", 0), 0u) << error;
        EXPECT_NE(error.find(message), std::string::npos) << error;
        EXPECT_FALSE(OpalTrimCoil::getCoil("TCBAD"));
    }
    EXPECT_NO_THROW(opalx::test::registerModel(*makeCoil("TCGOOD")));
    EXPECT_TRUE(OpalTrimCoil::getCoil("TCGOOD"));
}

TEST_F(OpalCyclotronSectorTest, SectorGetsEveryCoilItLists) {
    opalx::test::registerModel(*makeCoil("TC1"));
    opalx::test::registerModel(*makeCoil("TC2", [](OpalTrimCoil& coil) {
        Attributes::setReal(*coil.findAttribute("RMIN"), 1.3);
        Attributes::setReal(*coil.findAttribute("RMAX"), 1.36);
        Attributes::setReal(*coil.findAttribute("BMAX"), -0.05);
        Attributes::setReal(*coil.findAttribute("SLPTC"), 200);
    }));
    // The parser stores names in upper case; so does TRIMCOIL.
    auto built = opalx::test::buildFrom(*makeSector([](OpalCyclotronSector& sector) {
        Attributes::setUpperCaseStringArray(*sector.findAttribute("TRIMCOIL"), {"tc1", "TC2"});
    }));
    built->initialise(nullptr);

    const double r = 1.28, theta = 0.3, y = 0.01;
    const Vector R(r * std::cos(theta), y, r * std::sin(theta));
    Vector E(0.0), B(0.0), mapB(0.0);
    built->applyOnHost(R, 0.0, E, B);
    Fieldmap::getFieldmap(file_, false, false, TPSI2DMagnetoStatic)->getFieldstrength(R, E, mapB);
    double br = 0.0, by = 0.0;
    for (const char* name : {"TC1", "TC2"}) {
        const auto coil = OpalTrimCoil::getCoil(name);
        ASSERT_TRUE(coil);
        coil->add(r, y, br, by);
    }
    EXPECT_NE(by, 0.0);
    const Vector expected = mapB + Vector(br * R(0) / r, by, br * R(2) / r);
    for (unsigned d = 0; d < 3; ++d) {
        EXPECT_NEAR(B(d), expected(d), 1e-14);
    }
}

TEST_F(OpalCyclotronSectorTest, UnknownCoilNameIsRejected) {
    opalx::test::registerModel(*makeCoil("TC1"));
    const std::string error = buildError(*makeSector([](OpalCyclotronSector& sector) {
        Attributes::setUpperCaseStringArray(*sector.findAttribute("TRIMCOIL"), {"TC1", "TC9"});
    }));
    EXPECT_EQ(error.rfind("SM0: ", 0), 0u) << error;
    EXPECT_NE(error.find("TRIMCOIL \"TC9\" is not defined"), std::string::npos) << error;
}
