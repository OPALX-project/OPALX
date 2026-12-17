//
// Tests for buildElement() and buildElements(): runtime elements built from a run description.
//
// Copyright (c) 2026, Paul Scherrer Institute, Villigen PSI, Switzerland
// All rights reserved
//
#include <gtest/gtest.h>

#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "AbsBeamline/ElementBase.h"
#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbsBeamline/EndFieldModel/Tanh.h"
#include "AbsBeamline/Multipole.h"
#include "AbsBeamline/ScalingFFAMagnet.h"
#include "AbstractObjects/Element.h"
#include "AbstractObjects/OpalData.h"
#include "Algorithms/AbstractTimeDependence.h"
#include "Algorithms/PolynomialTimeDependence.h"
#include "Attributes/Attributes.h"
#include "Elements/OpalTrimCoil.h"
#include "Ippl.h"
#include "OpalConfigure/Configure.h"
#include "Physics/Physics.h"
#include "Track/BuildElements.h"
#include "Track/BuildRunDescription.h"
#include "Utilities/GeneralOpalException.h"
#include "Utilities/OpalException.h"
#include "Utility/Inform.h"

extern Inform* gmsg;

using namespace opalx::run;

namespace {

    /// A QUADRUPOLE input object, the way the parser makes it, with L, ELEMEDGE and maybe K1.
    std::unique_ptr<Object> quadrupoleObject(const std::string& name, bool withK1 = true) {
        std::unique_ptr<Object> input(OpalData::getInstance()->makeObject("QUADRUPOLE", name));
        Attributes::setReal(*input->findAttribute("L"), 0.1);
        if (withK1) Attributes::setReal(*input->findAttribute("K1"), 2.5);
        Attributes::setReal(*input->findAttribute("ELEMEDGE"), 0.3);
        return input;
    }

    ElementDescription quadrupole(const std::string& name, bool withK1 = true) {
        ElementDescription element;
        element.object      = describeObject(*quadrupoleObject(name, withK1));
        element.elementType = "Multipole";
        return element;
    }

    class BuildElementsTest : public ::testing::Test {
    protected:
        void SetUp() override {
            gmsg = new Inform("", output_m, INFORM_ALL_NODES);
            Configure::configure();
        }

        void TearDown() override {
            OpalData::deleteInstance();
            delete gmsg;
            gmsg = nullptr;
        }

        std::ostringstream output_m;
    };

}  // namespace

/// The input variable P0 (eV/c) the tests build with.
constexpr double kP0 = 2.0e8;

TEST_F(BuildElementsTest, ElementHasTheValuesOfTheInputObject) {
    const auto built = buildElement(quadrupole("Q1"), kP0);
    const auto* got  = dynamic_cast<const Multipole*>(built.get());
    ASSERT_NE(got, nullptr);
    EXPECT_EQ(got->getName(), "Q1");
    EXPECT_EQ(got->getGeometry().getElementLength(), 0.1);
    EXPECT_EQ(got->getElementPosition(), 0.3);
    // K1 is a normalised strength; the element stores K1 * P0 / c.
    EXPECT_DOUBLE_EQ(got->getNormalComponent(1), 2.5 * kP0 / Physics::c);
}

TEST_F(BuildElementsTest, AttributesTheInputDidNotSetKeepTheKeywordDefault) {
    const auto built = buildElement(quadrupole("Q2", false), kP0);
    const auto* got  = dynamic_cast<const Multipole*>(built.get());
    ASSERT_NE(got, nullptr);
    EXPECT_EQ(got->getNormalComponent(1), 0.0);         // K1 has no default
    EXPECT_TRUE(got->getFlagDeleteOnTransverseExit());  // DELETEONTRANSVERSEEXIT defaults to true
}

TEST_F(BuildElementsTest, UnknownKeywordOrFailedAttributeThrows) {
    ElementDescription unknown = quadrupole("Q3");
    unknown.object.keyword     = "NOT_A_KEYWORD";
    EXPECT_THROW(buildElement(unknown, kP0), OpalException);

    ElementDescription failed = quadrupole("Q4");
    for (AttributeEntry& entry : failed.object.attributes) {
        if (entry.name == "K1") entry.error = "Can't find variable 'X'";
    }
    EXPECT_THROW(buildElement(failed, kP0), OpalException);
}

// Proves that the PROBE keyword builds an element of type MONITOR, the type a RUN records for it.
TEST_F(BuildElementsTest, ProbeBuildsAMonitor) {
    std::unique_ptr<Object> input(OpalData::getInstance()->makeObject("PROBE", "P1"));
    Attributes::setReal(*input->findAttribute("RMIN"), 1.9);
    Attributes::setReal(*input->findAttribute("RMAX"), 4.5);
    Attributes::setReal(*input->findAttribute("ELEMEDGE"), 0.3);
    ElementDescription element;
    element.object = describeObject(*input);

    EXPECT_EQ(buildElement(element, kP0)->getType(), ElementType::MONITOR);
    EXPECT_EQ(elementTypeOf("PROBE"), ElementBase::getTypeString(ElementType::MONITOR));
}

// The BEAMBEAM keyword builds a BeamBeam element; buildElements() reports a negative COPY_TIME
// and a malformed WITNESS_CONTAINERS with the other element errors.
TEST_F(BuildElementsTest, BeamBeamBuildsAndReportsItsOwnErrors) {
    const auto collision = [](const std::string& name, double copyTime,
                              const std::string& witnesses) {
        std::unique_ptr<Object> input(OpalData::getInstance()->makeObject("BEAMBEAM", name));
        Attributes::setReal(*input->findAttribute("L"), 0.016);
        Attributes::setReal(*input->findAttribute("ELEMEDGE"), 0.0);
        Attributes::setReal(*input->findAttribute("COPY_TIME"), copyTime);
        Attributes::setString(*input->findAttribute("WITNESS_CONTAINERS"), witnesses);
        ElementDescription element;
        element.object = describeObject(*input);
        return element;
    };
    LineDescription line;
    line.elements = {
            collision("IP1", 1e-12, "1,2"), collision("IP2", -1e-12, "1"),
            collision("IP3", 0.0, "0")};
    std::vector<std::string> errors;
    const auto built = buildElements(line, kP0, errors);
    ASSERT_EQ(errors.size(), 2u);
    EXPECT_EQ(errors[0].rfind("Element \"IP2\"", 0), 0u);
    EXPECT_NE(errors[0].find("COPY_TIME must be a finite time of 0 s or more"), std::string::npos);
    EXPECT_EQ(errors[1].rfind("Element \"IP3\"", 0), 0u);
    EXPECT_NE(errors[1].find("WITNESS_CONTAINERS = \"0\""), std::string::npos);
    ASSERT_EQ(built.size(), 1u);
    EXPECT_EQ(built[0]->getType(), ElementType::BEAMBEAM);
    EXPECT_EQ(elementTypeOf("BEAMBEAM"), ElementBase::getTypeString(ElementType::BEAMBEAM));
}

TEST_F(BuildElementsTest, BuildElementsReportsEveryBadElement) {
    LineDescription line;
    line.elements                   = {quadrupole("Q5"), quadrupole("Q6"), quadrupole("Q7")};
    line.elements[0].object.keyword = "NOT_A_KEYWORD";
    for (AttributeEntry& entry : line.elements[2].object.attributes) {
        if (entry.name == "K1") entry.error = "Can't find variable 'X'";
    }
    std::vector<std::string> errors;
    const auto built = buildElements(line, kP0, errors);
    ASSERT_EQ(errors.size(), 2u);
    EXPECT_EQ(errors[0].rfind("Element \"Q5\"", 0), 0u);
    EXPECT_EQ(errors[1].rfind("Element \"Q7\"", 0), 0u);
    ASSERT_EQ(built.size(), 1u);
    EXPECT_EQ(built[0]->getName(), "Q6");
}

TEST_F(BuildElementsTest, TimeDependencesOfAnEarlierRunAreGone) {
    AbstractTimeDependence::setTimeDependence(
            "EARLIER", std::make_shared<PolynomialTimeDependence>(std::vector<double>{1.0}));
    const std::unique_ptr<Object> current(
            OpalData::getInstance()->makeObject("POLYNOMIAL_TIME_DEPENDENCE", "CURRENT"));
    LineDescription line;
    line.models = {describeObject(*current)};
    std::vector<std::string> errors;
    buildElements(line, kP0, errors);
    EXPECT_TRUE(errors.empty());
    EXPECT_NO_THROW(AbstractTimeDependence::getTimeDependence("CURRENT"));
    EXPECT_THROW(AbstractTimeDependence::getTimeDependence("EARLIER"), GeneralOpalException);
}

TEST_F(BuildElementsTest, TrimCoilsOfAnEarlierRunAreGone) {
    const auto coil = [](const std::string& name) {
        std::unique_ptr<Object> input(OpalData::getInstance()->makeObject("TRIMCOIL", name));
        Attributes::setReal(*input->findAttribute("RMIN"), 4.35);
        Attributes::setReal(*input->findAttribute("RMAX"), 4.47);
        Attributes::setReal(*input->findAttribute("SLPTC"), 600);
        LineDescription line;
        line.models = {describeObject(*input)};
        return line;
    };
    std::vector<std::string> errors;
    buildElements(coil("EARLIER"), kP0, errors);
    buildElements(coil("CURRENT"), kP0, errors);
    EXPECT_TRUE(errors.empty());
    EXPECT_TRUE(OpalTrimCoil::getCoil("CURRENT"));
    EXPECT_FALSE(OpalTrimCoil::getCoil("EARLIER"));
}

// An ENGE definition and a SCALINGFFAMAGNET that names it build a ScalingFFAMagnet with that end
// field. The end field models of an earlier RUN are gone.
TEST_F(BuildElementsTest, EngeAndScalingFFAMagnetBuildAScalingFFAMagnet) {
    endfieldmodel::EndFieldModelManager::getEFMManager()->setEndFieldModel(
            "EARLIER", std::make_shared<endfieldmodel::Tanh>(0.2, 0.02, 4));
    std::unique_ptr<Object> enge(OpalData::getInstance()->makeObject("ENGE", "FRINGE"));
    Attributes::setReal(*enge->findAttribute("LENGTH"), 0.4);
    Attributes::setReal(*enge->findAttribute("FRINGE_LENGTH"), 0.05);
    Attributes::setRealArray(*enge->findAttribute("COEFFICIENTS"), {0.0, 4.0});
    std::unique_ptr<Object> magnet(OpalData::getInstance()->makeObject("SCALINGFFAMAGNET", "FFA"));
    Attributes::setReal(*magnet->findAttribute("R0"), 4.0);
    Attributes::setReal(*magnet->findAttribute("B0"), 0.5);
    Attributes::setString(*magnet->findAttribute("END_FIELD_MODEL"), "FRINGE");
    Attributes::setReal(*magnet->findAttribute("ELEMEDGE"), 0.3);
    LineDescription line;
    line.models = {describeObject(*enge)};
    line.elements.emplace_back();
    line.elements[0].object = describeObject(*magnet);

    std::vector<std::string> errors;
    const auto built = buildElements(line, kP0, errors);
    EXPECT_TRUE(errors.empty());
    ASSERT_EQ(built.size(), 1u);
    EXPECT_EQ(built[0]->getType(), ElementType::SCALINGFFAMAGNET);
    const auto* got = dynamic_cast<const ScalingFFAMagnet*>(built[0].get());
    ASSERT_NE(got, nullptr);
    EXPECT_EQ(got->getName(), "FFA");
    EXPECT_NEAR(got->getEndField()->getCentreLength() * 4.0, 0.4, 1e-15);
    EXPECT_THROW(
            endfieldmodel::EndFieldModelManager::getEFMManager()->getEndFieldModel("EARLIER"),
            OpalException);
    endfieldmodel::EndFieldModelManager::clearEFMManager();
}

int main(int argc, char** argv) {
    ::testing::InitGoogleTest(&argc, argv);
    ippl::initialize(argc, argv);
    const int result = RUN_ALL_TESTS();
    ippl::finalize();
    return result;
}
