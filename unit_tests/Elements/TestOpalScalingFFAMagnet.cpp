/**
 * \file TestOpalScalingFFAMagnet.cpp
 * \brief Unit tests for the SCALINGFFAMAGNET input element
 *
 * Tests cover:
 * - Each rejected input stops with its own message
 * - The built magnet has the values given (master's UserInterface test)
 * - Without END_FIELD_MODEL the end field is a tanh made from L and FRINGE_LENGTH
 * - A named end field model is used, found without regard to case
 * - An ENGE end field cannot give MAX_Y_POWER = 13, so building fails
 */

#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbsBeamline/EndFieldModel/Enge.h"
#include "AbsBeamline/EndFieldModel/Tanh.h"
#include "AbsBeamline/ScalingFFAMagnet.h"
#include "Attributes/Attributes.h"
#include "Elements/OpalEnge.h"
#include "Elements/OpalScalingFFAMagnet.h"
#include "Ippl.h"
#include "Utilities/OpalException.h"

#include "gtest/gtest.h"

#include "../KeywordObjects.h"

#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

extern Inform* gmsg;

class OpalScalingFFAMagnetTest : public ::testing::Test {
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

    void TearDown() override { endfieldmodel::EndFieldModelManager::clearEFMManager(); }

    /// A SCALINGFFAMAGNET "FFA" at ELEMEDGE = 0 with R0 = 19, then @p change applied, as an
    /// input file would define it.
    static std::unique_ptr<OpalScalingFFAMagnet> makeMagnet(
            const std::function<void(OpalScalingFFAMagnet&)>& change = {}) {
        auto magnet =
                opalx::test::makePlacedElement<OpalScalingFFAMagnet>("SCALINGFFAMAGNET", "FFA");
        Attributes::setReal(*magnet->findAttribute("R0"), 19);
        if (change) change(*magnet);
        return magnet;
    }

    /// The magnet built from @p input.
    static std::shared_ptr<ScalingFFAMagnet> build(const OpalScalingFFAMagnet& input) {
        return std::dynamic_pointer_cast<ScalingFFAMagnet>(opalx::test::buildFrom(input));
    }

    /// The message building @p magnet throws, or "" if it builds.
    static std::string buildError(const OpalScalingFFAMagnet& magnet) {
        try {
            opalx::test::buildFrom(magnet);
        } catch (const OpalException& e) {
            return e.what();
        }
        return "";
    }

    /// Set the real attribute @p name to @p value.
    static std::function<void(OpalScalingFFAMagnet&)> setReal(
            const std::string& name, double value) {
        return [name, value](OpalScalingFFAMagnet& magnet) {
            Attributes::setReal(*magnet.findAttribute(name), value);
        };
    }

    /// Set the string attribute @p name to @p value.
    static std::function<void(OpalScalingFFAMagnet&)> setString(
            const std::string& name, const std::string& value) {
        return [name, value](OpalScalingFFAMagnet& magnet) {
            Attributes::setString(*magnet.findAttribute(name), value);
        };
    }

    /// Register an ENGE @p name with LENGTH = 4, FRINGE_LENGTH = 2 and COEFFICIENTS = {0, 1, 2},
    /// as a RUN does.
    static void registerEnge(const std::string& name) {
        auto enge = opalx::test::makeKeywordObject<OpalEnge>("ENGE", name);
        Attributes::setReal(*enge->findAttribute("LENGTH"), 4);
        Attributes::setReal(*enge->findAttribute("FRINGE_LENGTH"), 2);
        Attributes::setRealArray(*enge->findAttribute("COEFFICIENTS"), {0.0, 1.0, 2.0});
        opalx::test::registerModel(*enge);
    }
};

TEST_F(OpalScalingFFAMagnetTest, EachBadInputIsRejected) {
    const std::vector<std::pair<std::function<void(OpalScalingFFAMagnet&)>, std::string>> cases{
            {setString("APERTURE", "CIRCLE(0.1)"),
             "a SCALINGFFAMAGNET does not use APERTURE. Remove APERTURE."},
            {setReal("R0", 0.0), "R0 must not be 0."},
            {setReal("AZIMUTHAL_EXTENT", -1.0), "AZIMUTHAL_EXTENT must be > 0.0"},
            {setString("END_FIELD_MODEL", "NOT_DEFINED"),
             "END_FIELD_MODEL \"NOT_DEFINED\" is not defined, or its definition has an error."},
            {setString("END_FIELD_MODEL", ""),
             "END_FIELD_MODEL \"\" is not defined, or its definition has an error."},
    };
    for (const auto& [change, message] : cases) {
        const std::string error = buildError(*makeMagnet(change));
        EXPECT_EQ(error, "FFA: " + message);
    }
    // R0 has no default; left out it is 0.
    auto noR0 = opalx::test::makePlacedElement<OpalScalingFFAMagnet>("SCALINGFFAMAGNET", "FFA");
    EXPECT_EQ(buildError(*noR0), "FFA: R0 must not be 0.");
}

// Master's UserInterface test. On this branch setupEndField() puts the middle of the magnet at
// phiStart = half the centre length; on master phiStart was 0.
TEST_F(OpalScalingFFAMagnetTest, BuiltMagnetHasTheValuesGiven) {
    auto ffa = build(*makeMagnet([](OpalScalingFFAMagnet& magnet) {
        Attributes::setReal(*magnet.findAttribute("L"), 1);
        Attributes::setReal(*magnet.findAttribute("B0"), 2);
        Attributes::setReal(*magnet.findAttribute("R0"), 19);
        Attributes::setReal(*magnet.findAttribute("FIELD_INDEX"), 4);
        Attributes::setReal(*magnet.findAttribute("TAN_DELTA"), 5);
        Attributes::setReal(*magnet.findAttribute("MAX_Y_POWER"), 6);
        Attributes::setReal(*magnet.findAttribute("FRINGE_LENGTH"), 8);
        Attributes::setReal(*magnet.findAttribute("RADIAL_NEG_EXTENT"), 10);
        Attributes::setReal(*magnet.findAttribute("RADIAL_POS_EXTENT"), 11);
        Attributes::setReal(*magnet.findAttribute("HEIGHT"), 12);
        Attributes::setReal(*magnet.findAttribute("AZIMUTHAL_EXTENT"), 14);
    }));
    ASSERT_TRUE(ffa);
    EXPECT_EQ(ffa->getType(), ElementType::SCALINGFFAMAGNET);
    EXPECT_NEAR(ffa->getEndField()->getCentreLength(), 1.0 / ffa->getR0(), 1e-12);
    EXPECT_NEAR(ffa->getDipoleConstant(), 2.0, 1e-12);
    EXPECT_NEAR(ffa->getR0(), 19.0, 1e-12);
    EXPECT_NEAR(ffa->getFieldIndex(), 4, 1e-12);
    EXPECT_NEAR(ffa->getTanDelta(), 5, 1e-12);
    EXPECT_EQ(ffa->getMaxOrder(), 6u);
    EXPECT_NEAR(ffa->getEndField()->getEndLength(), 8 / ffa->getR0(), 1e-12);
    EXPECT_NEAR(ffa->getRMin(), ffa->getR0() - 10, 1e-12);
    EXPECT_NEAR(ffa->getRMax(), ffa->getR0() + 11, 1e-12);
    EXPECT_NEAR(ffa->getVerticalExtent() * 2.0, 12, 1e-12);
    EXPECT_NEAR(ffa->getPhiStart() * ffa->getR0(), 0.5, 1e-12);
    EXPECT_NEAR(ffa->getAzimuthalExtent() * ffa->getR0(), 14, 1e-12);
}

// The default end field is a tanh with x0 = L / 2 and lambda = FRINGE_LENGTH, rescaled by
// 1 / |R0|. A negative R0 uses its size for the radii and the end field.
TEST_F(OpalScalingFFAMagnetTest, DefaultEndFieldIsATanhFromLAndFringeLength) {
    auto ffa = build(*makeMagnet([](OpalScalingFFAMagnet& magnet) {
        Attributes::setReal(*magnet.findAttribute("L"), 1);
        Attributes::setReal(*magnet.findAttribute("R0"), -19);
        Attributes::setReal(*magnet.findAttribute("FRINGE_LENGTH"), 8);
    }));
    ASSERT_TRUE(ffa);
    const auto tanh = std::dynamic_pointer_cast<endfieldmodel::Tanh>(ffa->getEndField());
    ASSERT_TRUE(tanh);
    EXPECT_NEAR(tanh->getX0() * 19, 0.5, 1e-12);
    EXPECT_NEAR(tanh->getLambda() * 19, 8, 1e-12);
    EXPECT_EQ(ffa->getR0(), -19);
    EXPECT_EQ(ffa->getRMin(), 18);
    EXPECT_EQ(ffa->getRMax(), 20);
    EXPECT_EQ(ffa->getMaxOrder(), 3u);
    EXPECT_NEAR(ffa->getGeometry().getArcLength(), 1, 1e-12);
}

// Master's EndFieldModel test.
TEST_F(OpalScalingFFAMagnetTest, NamedEndFieldModelIsUsed) {
    endfieldmodel::EndFieldModelManager::getEFMManager()->setEndFieldModel(
            "TestEndField", std::make_shared<endfieldmodel::Tanh>(22.0, 3.0, 5));
    auto ffa = build(*makeMagnet([](OpalScalingFFAMagnet& magnet) {
        Attributes::setString(*magnet.findAttribute("END_FIELD_MODEL"), "TestEndField");
        Attributes::setReal(*magnet.findAttribute("R0"), 5.0);
    }));
    ASSERT_TRUE(ffa);
    EXPECT_NEAR(ffa->getEndField()->getCentreLength() / 2, 22.0 / ffa->getR0(), 1e-12);
}

// Master's AzimuthalExtentDefault test.
TEST_F(OpalScalingFFAMagnetTest, AzimuthalExtentDefault) {
    auto ffa = build(*makeMagnet([](OpalScalingFFAMagnet& magnet) {
        Attributes::setReal(*magnet.findAttribute("L"), 1);
        Attributes::setReal(*magnet.findAttribute("R0"), 19);
        Attributes::setReal(*magnet.findAttribute("FRINGE_LENGTH"), 8);
    }));
    ASSERT_TRUE(ffa);
    // default azimuthal extent is (endlength*5 + centrelength*0.5)/r0
    EXPECT_NEAR(ffa->getAzimuthalExtent(), (5 * 8 + 0.5) / ffa->getR0(), 1e-12);
}

// The parser stores the ENGE name in upper case; END_FIELD_MODEL may be given in any case.
TEST_F(OpalScalingFFAMagnetTest, NamedEngeIsFoundWithoutRegardToCase) {
    registerEnge("FRINGE");
    auto ffa = build(*makeMagnet(setString("END_FIELD_MODEL", "Fringe")));
    ASSERT_TRUE(ffa);
    const auto enge = std::dynamic_pointer_cast<endfieldmodel::Enge>(ffa->getEndField());
    ASSERT_TRUE(enge);
    EXPECT_NEAR(enge->getCentreLength() * 19, 4.0, 1e-12);
    EXPECT_NEAR(enge->getEndLength() * 19, 2.0, 1e-12);
}

// An Enge end field gives derivatives up to order 12 only.
TEST_F(OpalScalingFFAMagnetTest, EngeAboveOrder12FailsAtBuild) {
    registerEnge("FRINGE");
    const auto withOrder = [](double order) {
        return makeMagnet([order](OpalScalingFFAMagnet& magnet) {
            Attributes::setString(*magnet.findAttribute("END_FIELD_MODEL"), "FRINGE");
            Attributes::setReal(*magnet.findAttribute("MAX_Y_POWER"), order);
        });
    };
    EXPECT_EQ(buildError(*withOrder(12)), "");
    EXPECT_NE(buildError(*withOrder(13)), "");
}
