/**
 * @file TestOpalBeamBeam.cpp
 * @brief Unit tests for the BEAMBEAM input element: its attributes, rejected inputs, and the
 *        interaction point of an element placed by ELEMEDGE or by a 6D pose.
 */

#include "AbsBeamline/BeamBeam.h"
#include "Attributes/Attributes.h"
#include "Elements/OpalBeamBeam.h"
#include "Elements/OpalBeamline.h"
#include "Ippl.h"
#include "PartBunch/PartBunch.h"
#include "SpaceCharge/SelfFieldRequest.h"
#include "Structure/Beam.h"
#include "Utilities/OpalException.h"

#include "gtest/gtest.h"

#include "../BunchBeam.h"
#include "../KeywordObjects.h"

#include <cmath>
#include <cstddef>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

extern Inform* gmsg;

namespace {
    using Vector = Vector_t<double, 3>;

    class OpalBeamBeamTest : public ::testing::Test {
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

        /// A BEAMBEAM "IP1" with L = 0.016 and ELEMEDGE = 0.3, then @p change applied, as an
        /// input file would define it.
        static std::unique_ptr<OpalBeamBeam> makeInput(
                const std::function<void(OpalBeamBeam&)>& change = {}) {
            auto input = opalx::test::makeKeywordObject<OpalBeamBeam>("BEAMBEAM", "IP1");
            Attributes::setReal(*input->findAttribute("L"), 0.016);
            Attributes::setReal(*input->findAttribute("ELEMEDGE"), 0.3);
            if (change) change(*input);
            return input;
        }

        static std::function<void(OpalBeamBeam&)> setReal(const std::string& name, double value) {
            return [name, value](OpalBeamBeam& input) {
                Attributes::setReal(*input.findAttribute(name), value);
            };
        }

        static std::function<void(OpalBeamBeam&)> setString(
                const std::string& name, const std::string& value) {
            return [name, value](OpalBeamBeam& input) {
                Attributes::setString(*input.findAttribute(name), value);
            };
        }

        /// Place @p element alone in a line and return the self-field request the line hands the
        /// solve while a bunch sits at the lab point @p at.
        static opalx::spacecharge::SelfFieldRequest requestOfPlaced(
                const std::shared_ptr<ElementBase>& element, const Vector& at) {
            const auto beam = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
            PartBunch_t bunch(
                    std::vector{opalx::test::bunchBeam(*beam, 2)},
                    opalx::spacecharge::CartesianDomainConfig3D{});
            const auto pc = bunch.getParticleContainer(0);
            pc->createParticles(2);
            auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
            R(0)   = at - Vector({1e-3, 0.0, 1e-3});
            R(1)   = at + Vector({1e-3, 0.0, 1e-3});
            Kokkos::deep_copy(pc->R.getView(), R);
            bunch.resetPcActive();
            bunch.setTimeStep(1e-12);

            OpalBeamline line;
            line.addElement(element, bunch);
            line.placeElements();
            line.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
            const auto request = line.selfFieldRequest(bunch, StepTime{1e-12, 1e-12, 1, 0.5});
            if (!request) throw std::logic_error("the placed BEAMBEAM was not asked");
            return *request;
        }
    };

    void expectNear(const Vector& actual, const Vector& expected) {
        for (unsigned d = 0; d < 3; ++d)
            EXPECT_NEAR(actual(d), expected(d), 1e-14) << d;
    }

}  // namespace

// The keyword builds a BeamBeam with L, ELEMEDGE and the four attributes of its own.
TEST_F(OpalBeamBeamTest, AttributesReachTheElement) {
    auto built = opalx::test::buildFrom(*makeInput([](OpalBeamBeam& input) {
        Attributes::setReal(*input.findAttribute("COPY_TIME"), 2.5e-12);
        Attributes::setBool(*input.findAttribute("BBRIGID"), true);
        Attributes::setString(*input.findAttribute("WITNESS_CONTAINERS"), " 2, 1");
        Attributes::setBool(*input.findAttribute("VISUALIZE"), true);
    }));
    EXPECT_EQ(built->getType(), ElementType::BEAMBEAM);
    const auto* element = dynamic_cast<const BeamBeam*>(built.get());
    ASSERT_NE(element, nullptr);
    EXPECT_EQ(element->getName(), "IP1");
    EXPECT_EQ(element->getGeometry().getElementLength(), 0.016);
    EXPECT_EQ(element->getElementPosition(), 0.3);
    EXPECT_EQ(element->getSettings().copyTime, 2.5e-12);
    EXPECT_TRUE(element->getSettings().rigidSource);
    EXPECT_EQ(element->getSettings().witnesses, (std::vector<std::size_t>{2, 1}));
    EXPECT_TRUE(element->getSettings().visualize);
    EXPECT_TRUE(element->requestsSelfField());
}

TEST_F(OpalBeamBeamTest, DefaultsKeepTheMirrorOffWithoutWitnesses) {
    auto built          = opalx::test::buildFrom(*makeInput());
    const auto* element = dynamic_cast<const BeamBeam*>(built.get());
    ASSERT_NE(element, nullptr);
    EXPECT_EQ(element->getSettings().copyTime, 0.0);
    EXPECT_FALSE(element->getSettings().rigidSource);
    EXPECT_TRUE(element->getSettings().witnesses.empty());
    EXPECT_FALSE(element->getSettings().visualize);
}

// L not above 0, a negative COPY_TIME and a malformed WITNESS_CONTAINERS each stop the build with
// a message that names the element and the setting.
TEST_F(OpalBeamBeamTest, EachBadInputIsRejected) {
    const std::vector<std::pair<std::function<void(OpalBeamBeam&)>, std::string>> cases{
            {setReal("L", 0.0), "needs a finite length L above 0 m, not 0 m"},
            {setReal("L", -0.1), "needs a finite length L above 0 m, not -0.1 m"},
            {setReal("COPY_TIME", -1e-12),
             "COPY_TIME must be a finite time of 0 s or more, not "
             "-1e-12 s"},
            {setString("WITNESS_CONTAINERS", "0"),
             "WITNESS_CONTAINERS = \"0\": beam 0 is the "
             "source"},
            {setString("WITNESS_CONTAINERS", "1,,2"),
             "WITNESS_CONTAINERS = \"1,,2\": an entry is "
             "empty"},
            {setString("WITNESS_CONTAINERS", "1,b"),
             "WITNESS_CONTAINERS = \"1,b\": \"b\" is not a "
             "beam index"},
            {setString("WITNESS_CONTAINERS", ""), "WITNESS_CONTAINERS = \"\": give NONE"},
    };
    for (const auto& [change, message] : cases) {
        std::string error;
        try {
            opalx::test::buildFrom(*makeInput(change));
        } catch (const OpalException& e) {
            error = e.what();
        }
        EXPECT_EQ(error.rfind("IP1: ", 0), 0u) << error;
        EXPECT_NE(error.find(message), std::string::npos) << error;
    }
}

// An element without L is refused too: the attribute reads as 0.
TEST_F(OpalBeamBeamTest, MissingLengthIsRejected) {
    auto input = opalx::test::makeKeywordObject<OpalBeamBeam>("BEAMBEAM", "IP1");
    Attributes::setReal(*input->findAttribute("ELEMEDGE"), 0.3);
    EXPECT_THROW(opalx::test::buildFrom(*input), OpalException);
}

// Placed by ELEMEDGE on the line from the lab origin along z, misaligned by DX: the IP is the
// entrance plus DX across and L/2 along the axis.
TEST_F(OpalBeamBeamTest, ElemedgePlacementPutsTheIpInTheMiddle) {
    const auto element = opalx::test::buildFrom(*makeInput([](OpalBeamBeam& input) {
        Attributes::setReal(*input.findAttribute("COPY_TIME"), 1e-15);
        Attributes::setReal(*input.findAttribute("DX"), 1e-3);
    }));
    const Vector ip({1e-3, 0.0, 0.308});
    const auto request = requestOfPlaced(element, ip);
    ASSERT_TRUE(request.mirror);
    expectNear(request.mirror->pointLab, ip);
    ASSERT_TRUE(request.witnessRegion);
    expectNear(request.witnessRegion->centre, ip);
    expectNear(request.witnessRegion->axes[2], Vector({0.0, 0.0, 1.0}));
}

// Placed by a 6D pose, the entrance frame at (X, Y, Z) turned by THETA about y: the IP is L/2
// along the turned axis (sin THETA, 0, cos THETA).
TEST_F(OpalBeamBeamTest, PosePlacementPutsTheIpInTheMiddle) {
    const double theta = 0.3;
    auto input         = opalx::test::makeKeywordObject<OpalBeamBeam>("BEAMBEAM", "IP1");
    Attributes::setReal(*input->findAttribute("L"), 0.016);
    Attributes::setReal(*input->findAttribute("X"), 0.01);
    Attributes::setReal(*input->findAttribute("Y"), -0.02);
    Attributes::setReal(*input->findAttribute("Z"), 0.5);
    Attributes::setReal(*input->findAttribute("THETA"), theta);
    Attributes::setReal(*input->findAttribute("COPY_TIME"), 1e-15);
    const auto element = opalx::test::buildFrom(*input);
    EXPECT_FALSE(element->isElementPositionSet());
    const Vector axis({std::sin(theta), 0.0, std::cos(theta)});
    const Vector ip    = Vector({0.01, -0.02, 0.5}) + 0.008 * axis;
    const auto request = requestOfPlaced(element, ip);
    ASSERT_TRUE(request.mirror);
    expectNear(request.mirror->pointLab, ip);
    ASSERT_TRUE(request.witnessRegion);
    expectNear(request.witnessRegion->centre, ip);
    expectNear(request.witnessRegion->axes[2], axis);
}
