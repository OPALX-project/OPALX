#include "Elements/OpalEnge.h"

#include <memory>
#include <vector>

#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbsBeamline/EndFieldModel/Enge.h"
#include "Attributes/Attributes.h"
#include "Track/ObjectValues.h"

OpalEnge::OpalEnge()
    : Definition(
              SIZE, "ENGE",
              "The \"ENGE\" element defines an enge field fall off for plugging "
              "into analytical field models.") {
    itsAttr[LENGTH] =
            Attributes::makeReal("LENGTH", "Length of the central region of the enge element [m].");
    itsAttr[FRINGE_LENGTH] =
            Attributes::makeReal("FRINGE_LENGTH", "E-fold length of the fringe field [m].");
    itsAttr[COEFFICIENTS] = Attributes::makeRealArray(
            "COEFFICIENTS", "Polynomial coefficients for the Enge function.");

    registerOwnership(AttributeHandler::STATEMENT);
}

OpalEnge::~OpalEnge() {}

void OpalEnge::registerModel(const ObjectValues& values) {
    double x0                = values.getReal("LENGTH") / 2.0;
    double lambda            = values.getReal("FRINGE_LENGTH");
    std::vector<double> aVec = values.getRealArray("COEFFICIENTS");

    auto efm = std::make_shared<endfieldmodel::Enge>(aVec, x0, lambda);
    endfieldmodel::EndFieldModelManager::getEFMManager()->setEndFieldModel(values.getName(), efm);
}
