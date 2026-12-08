/**
 * \file TestOpalSingleGap.cpp
 * \brief Unit tests for the SINGLEGAP input element: rejected inputs, unit conversions and the
 *        built element.
 */

#include "AbsBeamline/SingleGap.h"
#include "Attributes/Attributes.h"
#include "Elements/OpalSingleGap.h"
#include "Ippl.h"
#include "Physics/Physics.h"
#include "Utilities/OpalException.h"

#include "gtest/gtest.h"

#include "../KeywordObjects.h"
#include "../TemporaryDirectory.h"

#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

extern Inform* gmsg;

class OpalSingleGapTest : public ::testing::Test {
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
        directory_.create("opalx-opal-single-gap");
        file_ = (directory_.path() / "profile.dat").string();
        std::ofstream(file_) << "2\n0 1 0\n1 1 0\n";
    }

    void TearDown() override { directory_.reset(); }

    /// A SINGLEGAP "G1" with FMAPFN, FREQ = 50 MHz, RMIN = -0.1, RMAX = 0.2 and ELEMEDGE = 0.5,
    /// then @p change applied, as an input file would define it.
    std::unique_ptr<OpalSingleGap> makeGap(
            const std::function<void(OpalSingleGap&)>& change = {}) const {
        auto gap = opalx::test::makeKeywordObject<OpalSingleGap>("SINGLEGAP", "G1");
        Attributes::setString(*gap->findAttribute("FMAPFN"), file_);
        Attributes::setReal(*gap->findAttribute("FREQ"), 50.0);
        Attributes::setReal(*gap->findAttribute("RMIN"), -0.1);
        Attributes::setReal(*gap->findAttribute("RMAX"), 0.2);
        Attributes::setReal(*gap->findAttribute("ELEMEDGE"), 0.5);
        if (change) change(*gap);
        return gap;
    }

    /// Set the real attribute @p name to @p value.
    static std::function<void(OpalSingleGap&)> setReal(const std::string& name, double value) {
        return [name, value](OpalSingleGap& gap) {
            Attributes::setReal(*gap.findAttribute(name), value);
        };
    }

    opalx::test::TemporaryDirectory directory_;
    std::string file_;
};

// L, APERTURE, an empty FMAPFN, RMIN >= RMAX, FREQ <= 0 and GAPWIDTH < 0 each stop the build
// with their own message.
TEST_F(OpalSingleGapTest, EachBadInputIsRejected) {
    const std::vector<std::pair<std::function<void(OpalSingleGap&)>, std::string>> cases{
            {setReal("L", 0.1), "takes no L"},
            {[](OpalSingleGap& gap) {
                 Attributes::setString(*gap.findAttribute("APERTURE"), "CIRCLE(0.1)");
             },
             "does not delete particles"},
            {[](OpalSingleGap& gap) {
                 Attributes::setString(*gap.findAttribute("FMAPFN"), "");
             },
             "requires FMAPFN"},
            {setReal("RMIN", 0.2), "RMIN < RMAX, not RMIN = 0.2 m, RMAX = 0.2 m."},
            {setReal("RMIN", 0.3), "RMIN < RMAX"},
            {setReal("FREQ", 0.0), "FREQ must be a finite frequency above 0 MHz, not 0."},
            {setReal("FREQ", -50.0), "FREQ must be a finite frequency above 0 MHz"},
            {setReal("GAPWIDTH", -0.01), "GAPWIDTH must be finite and not negative, not -0.01 m."},
    };
    for (const auto& [change, message] : cases) {
        std::string error;
        try {
            opalx::test::buildFrom(*makeGap(change));
        } catch (const OpalException& e) {
            error = e.what();
        }
        EXPECT_EQ(error.rfind("G1: ", 0), 0u) << error;
        EXPECT_NE(error.find(message), std::string::npos) << error;
    }
}

// The keyword builds a SingleGap with VOLT in V, FREQ as 2 pi FREQ in rad/s, PHI0 in rad, the
// lengths in m, FMAPFN as given, placed by ELEMEDGE; initialise() reads the file it names.
TEST_F(OpalSingleGapTest, UnitConversionsReachTheElement) {
    auto built = opalx::test::buildFrom(*makeGap([](OpalSingleGap& gap) {
        Attributes::setReal(*gap.findAttribute("VOLT"), 0.847);
        Attributes::setReal(*gap.findAttribute("FREQ"), 50.65);
        Attributes::setReal(*gap.findAttribute("PHI0"), 30.0);
        Attributes::setReal(*gap.findAttribute("GAPWIDTH"), 0.03);
    }));
    EXPECT_EQ(built->getType(), ElementType::SINGLEGAP);
    auto* gap = dynamic_cast<SingleGap*>(built.get());
    ASSERT_NE(gap, nullptr);
    EXPECT_EQ(gap->getProfileFile(), file_);
    EXPECT_DOUBLE_EQ(gap->getVoltage(), 847000.0);
    EXPECT_DOUBLE_EQ(gap->getAngularFrequency(), Physics::two_pi * 50.65e6);
    EXPECT_DOUBLE_EQ(gap->getPhase(), Physics::pi / 6);
    EXPECT_EQ(gap->getGapWidth(), 0.03);
    EXPECT_EQ(gap->getRMin(), -0.1);
    EXPECT_EQ(gap->getRMax(), 0.2);
    EXPECT_TRUE(gap->isElementPositionSet());
    EXPECT_EQ(gap->getElementPosition(), 0.5);
    EXPECT_EQ(gap->getGeometry().getElementLength(), 0.0);
    EXPECT_NO_THROW(gap->initialise(nullptr));
}
