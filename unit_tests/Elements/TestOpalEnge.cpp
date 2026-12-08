/**
 * \file TestOpalEnge.cpp
 * \brief Unit tests for the ENGE definition: registerModel() stores master's Enge model under
 *        the definition's name.
 */

#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbsBeamline/EndFieldModel/Enge.h"
#include "Attributes/Attributes.h"
#include "Elements/OpalEnge.h"
#include "Ippl.h"

#include "gtest/gtest.h"

#include "../KeywordObjects.h"

#include <memory>
#include <vector>

extern Inform* gmsg;

class OpalEngeTest : public ::testing::Test {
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

// Master's TestSetup: the model has x0 = LENGTH / 2, lambda = FRINGE_LENGTH and the
// coefficients given.
TEST_F(OpalEngeTest, RegisteredModelHasTheValuesGiven) {
    auto input = opalx::test::makeKeywordObject<OpalEnge>("ENGE", "MYENGE");
    Attributes::setReal(*input->findAttribute("LENGTH"), 4);
    Attributes::setReal(*input->findAttribute("FRINGE_LENGTH"), 2);
    Attributes::setRealArray(*input->findAttribute("COEFFICIENTS"), {0.0, 1.0, 2.0});
    opalx::test::registerModel(*input);

    auto efmMan = endfieldmodel::EndFieldModelManager::getEFMManager();
    ASSERT_NO_THROW(efmMan->getEndFieldModel("MYENGE"));
    auto efm  = efmMan->getEndFieldModel("MYENGE");
    auto enge = std::dynamic_pointer_cast<endfieldmodel::Enge>(efm);
    ASSERT_TRUE(enge);
    EXPECT_EQ(efm->getCentreLength(), 4.0);
    EXPECT_EQ(efm->getEndLength(), 2.0);
    EXPECT_EQ(enge->getCoefficients(), std::vector<double>({0.0, 1.0, 2.0}));
}
