/**
 * \file TestOpalProbe.cpp
 * \brief Unit tests for the PROBE input element: rejected inputs and the built Monitor.
 */

#include "AbsBeamline/Monitor.h"
#include "Attributes/Attributes.h"
#include "Elements/OpalProbe.h"
#include "Ippl.h"
#include "Utilities/OpalException.h"

#include "gtest/gtest.h"

#include "../KeywordObjects.h"

#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

extern Inform* gmsg;

class OpalProbeTest : public ::testing::Test {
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

    /// A PROBE "P1" with RMIN = -0.1, RMAX = 0.2 and ELEMEDGE = 0.5, then @p change applied, as
    /// an input file would define it.
    static std::unique_ptr<OpalProbe> makeProbe(
            const std::function<void(OpalProbe&)>& change = {}) {
        auto probe = opalx::test::makeKeywordObject<OpalProbe>("PROBE", "P1");
        Attributes::setReal(*probe->findAttribute("RMIN"), -0.1);
        Attributes::setReal(*probe->findAttribute("RMAX"), 0.2);
        Attributes::setReal(*probe->findAttribute("ELEMEDGE"), 0.5);
        if (change) change(*probe);
        return probe;
    }

    /// Set the real attribute @p name to @p value.
    static std::function<void(OpalProbe&)> setReal(const std::string& name, double value) {
        return [name, value](OpalProbe& probe) {
            Attributes::setReal(*probe.findAttribute(name), value);
        };
    }

    /// Unset the attribute @p name, as an input that does not give it.
    static std::function<void(OpalProbe&)> unset(const std::string& name) {
        return [name](OpalProbe& probe) {
            const auto fresh = opalx::test::makeKeywordObject<OpalProbe>("PROBE", "FRESH");
            *probe.findAttribute(name) = *fresh->findAttribute(name);
        };
    }

    /// The probe of makeProbe(), built after @p change.
    static Monitor& build(
            std::shared_ptr<ElementBase>& built, const std::function<void(OpalProbe&)>& change) {
        built         = opalx::test::buildFrom(*makeProbe(change));
        auto* monitor = dynamic_cast<Monitor*>(built.get());
        if (monitor == nullptr) throw std::logic_error("PROBE built no Monitor");
        return *monitor;
    }
};

// TYPE, L, APERTURE, a missing RMIN or RMAX, a non-finite end and RMIN >= RMAX each stop the build
// with a message that names the attribute.
TEST_F(OpalProbeTest, EachBadInputIsRejected) {
    const double inf = std::numeric_limits<double>::infinity();
    const std::vector<std::pair<std::function<void(OpalProbe&)>, std::string>> cases{
            {[](OpalProbe& probe) {
                 Attributes::setPredefinedString(*probe.findAttribute("TYPE"), "SPATIAL");
             },
             "takes no TYPE"},
            {setReal("L", 0.1), "takes no L"},
            {[](OpalProbe& probe) {
                 Attributes::setString(*probe.findAttribute("APERTURE"), "CIRCLE(0.1)");
             },
             "Remove APERTURE"},
            {unset("RMIN"), "requires RMIN and RMAX"},
            {unset("RMAX"), "requires RMIN and RMAX"},
            {setReal("RMIN", -inf), "RMIN and RMAX must be finite"},
            {setReal("RMAX", inf), "RMIN and RMAX must be finite"},
            {setReal("RMIN", 0.2), "RMIN < RMAX, not RMIN = 0.2 m, RMAX = 0.2 m."},
            {setReal("RMIN", 0.3), "RMIN < RMAX"},
    };
    for (const auto& [change, message] : cases) {
        std::string error;
        try {
            opalx::test::buildFrom(*makeProbe(change));
        } catch (const OpalException& e) {
            error = e.what();
        }
        EXPECT_EQ(error.rfind("P1: ", 0), 0u) << error;
        EXPECT_NE(error.find(message), std::string::npos) << error;
    }
}

// The keyword builds a Monitor of length 0 with the range and the output name, placed by
// ELEMEDGE; the lookup box is x from RMIN to RMAX. A negative RMIN is accepted.
TEST_F(OpalProbeTest, BuildsAMonitorWithTheRange) {
    std::shared_ptr<ElementBase> built;
    Monitor& probe = build(built, [](OpalProbe& probe) {
        Attributes::setString(*probe.findAttribute("OUTFN"), "probe1");
    });
    EXPECT_EQ(probe.getType(), ElementType::MONITOR);
    EXPECT_EQ(probe.getOutputFN(), "probe1");
    EXPECT_TRUE(probe.isElementPositionSet());
    EXPECT_EQ(probe.getElementPosition(), 0.5);
    EXPECT_EQ(probe.getGeometry().getElementLength(), 0.0);
    const auto range = probe.getFieldMapRange();
    ASSERT_TRUE(range.has_value());
    EXPECT_DOUBLE_EQ(range->centreX - range->halfX, -0.1);
    EXPECT_DOUBLE_EQ(range->centreX + range->halfX, 0.2);
}

// A pose X, Z, THETA in place of ELEMEDGE is accepted: the probe is then not placed by ELEMEDGE.
TEST_F(OpalProbeTest, PlacementByPoseIsAccepted) {
    std::shared_ptr<ElementBase> built;
    Monitor& probe = build(built, [](OpalProbe& probe) {
        unset("ELEMEDGE")(probe);
        Attributes::setReal(*probe.findAttribute("X"), 0.6967);
        Attributes::setReal(*probe.findAttribute("Z"), -1.9142);
        Attributes::setReal(*probe.findAttribute("THETA"), -0.6109);
    });
    EXPECT_FALSE(probe.isElementPositionSet());
    EXPECT_TRUE(probe.getFieldMapRange().has_value());
}
