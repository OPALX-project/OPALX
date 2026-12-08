/**
 * \file TestOpalTanh.cpp
 * \brief Unit tests for the TANH definition: registerModel() stores master's tanh model under
 *        the definition's name.
 */

#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbsBeamline/EndFieldModel/Tanh.h"
#include "Attributes/Attributes.h"
#include "Elements/OpalTanh.h"
#include "Ippl.h"

#include "gtest/gtest.h"

#include "../KeywordObjects.h"

#include <memory>

extern Inform* gmsg;

class OpalTanhTest : public ::testing::Test {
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

// Master's TestSetup: the model has x0 = LENGTH / 2 and lambda = FRINGE_LENGTH.
TEST_F(OpalTanhTest, RegisteredModelHasTheValuesGiven) {
    auto input = opalx::test::makeKeywordObject<OpalTanh>("TANH", "MYTANH");
    Attributes::setReal(*input->findAttribute("LENGTH"), 4);
    Attributes::setReal(*input->findAttribute("FRINGE_LENGTH"), 2);
    opalx::test::registerModel(*input);

    auto efmMan = endfieldmodel::EndFieldModelManager::getEFMManager();
    ASSERT_NO_THROW(efmMan->getEndFieldModel("MYTANH"));
    auto efm = efmMan->getEndFieldModel("MYTANH");
    EXPECT_TRUE(std::dynamic_pointer_cast<endfieldmodel::Tanh>(efm));
    EXPECT_EQ(efm->getCentreLength(), 4.0);
    EXPECT_EQ(efm->getEndLength(), 2.0);
}
