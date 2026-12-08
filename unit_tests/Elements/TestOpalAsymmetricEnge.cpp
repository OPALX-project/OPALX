/**
 * \file TestOpalAsymmetricEnge.cpp
 * \brief Unit tests for the ASYMMETRIC_ENGE definition: registerModel() stores master's
 *        asymmetric Enge model under the definition's name.
 */

#include "AbsBeamline/EndFieldModel/AsymmetricEnge.h"
#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbsBeamline/EndFieldModel/Enge.h"
#include "Attributes/Attributes.h"
#include "Elements/OpalAsymmetricEnge.h"
#include "Ippl.h"

#include "gtest/gtest.h"

#include "../KeywordObjects.h"

#include <memory>
#include <vector>

extern Inform* gmsg;

class OpalAsymmetricEngeTest : public ::testing::Test {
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
};

// Master's TestSetup: the half lengths, fringe lengths and coefficients are used as given.
TEST_F(OpalAsymmetricEngeTest, RegisteredModelHasTheValuesGiven) {
    auto input = opalx::test::makeKeywordObject<OpalAsymmetricEnge>("ASYMMETRIC_ENGE", "MYENGE");
    Attributes::setReal(*input->findAttribute("START_HALF_LENGTH"), 7);
    Attributes::setReal(*input->findAttribute("START_FRINGE_LENGTH"), 8);
    Attributes::setRealArray(*input->findAttribute("START_COEFFICIENTS"), {101.0, 3.0, 4.0});
    Attributes::setReal(*input->findAttribute("END_HALF_LENGTH"), 9);
    Attributes::setReal(*input->findAttribute("END_FRINGE_LENGTH"), 11);
    Attributes::setRealArray(*input->findAttribute("END_COEFFICIENTS"), {12.0, 17.0, 21.0});
    opalx::test::registerModel(*input);

    auto efmMan = endfieldmodel::EndFieldModelManager::getEFMManager();
    ASSERT_NO_THROW(efmMan->getEndFieldModel("MYENGE"));
    auto efm  = efmMan->getEndFieldModel("MYENGE");
    auto enge = std::dynamic_pointer_cast<endfieldmodel::AsymmetricEnge>(efm);
    ASSERT_TRUE(enge);
    endfieldmodel::AsymmetricEngeConfig config = enge->getConfig();
    EXPECT_EQ(config.engeStart_m.x0_m, 7.0);
    EXPECT_EQ(config.engeStart_m.lambda_m, 8.0);
    EXPECT_EQ(
            endfieldmodel::Enge::makeVector(config.engeStart_m.a_m),
            std::vector<double>({101.0, 3.0, 4.0}));

    EXPECT_EQ(config.engeEnd_m.x0_m, 9.0);
    EXPECT_EQ(config.engeEnd_m.lambda_m, 11.0);
    EXPECT_EQ(
            endfieldmodel::Enge::makeVector(config.engeEnd_m.a_m),
            std::vector<double>({12.0, 17.0, 21.0}));
}
