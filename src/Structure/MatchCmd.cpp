//
// Class MatchCmd
//   The MATCH definition: the emittances and the current for which a BEAM on a RING gets the sizes
//   that one turn leaves unchanged.
//
#include "Structure/MatchCmd.h"

#include "Attributes/Attributes.h"
#include "Track/BuildRunDescription.h"
#include "Utilities/OpalException.h"

#include <cmath>
#include <vector>

namespace {
    enum {
        EMITTANCES_N,  // Normalised rms emittances
        CURRENT,       // Beam current
        SIZE
    };
}  // namespace

MatchCmd::MatchCmd()
    : Definition(
              SIZE, "MATCH",
              "The \"MATCH\" statement defines a matched beam: BEAM MATCH gives the particles the "
              "x, px, y and py sizes that repeat after each turn of the RING.") {
    itsAttr[EMITTANCES_N] = Attributes::makeRealArray(
            "EMITTANCES_N",
            "Normalised rms emittances {x, y} [m rad]. On a RING that couples x and y, those of "
            "its two modes, the x-like one first.");
    itsAttr[CURRENT] = Attributes::makeReal(
            "CURRENT",
            "Beam current [A]. The matched sizes include the defocusing by the field of a long, "
            "evenly filled beam of this current. Default: 0, no self field.",
            0.0);

    registerOwnership(AttributeHandler::STATEMENT);
}

matched_beam::Request MatchCmd::getRequest(const ObjectValues& values) {
    const std::vector<double> emittances = values.getRealArray("EMITTANCES_N");
    const auto positive                  = [](double value) {
        return std::isfinite(value) && value > 0.0;
    };
    if (emittances.size() != 2 || !positive(emittances[0]) || !positive(emittances[1])) {
        throw OpalException(
                "MatchCmd::getRequest", "MATCH \"" + values.getName()
                                                + "\" needs EMITTANCES_N = {x, y}, two numbers "
                                                  "above 0 (m rad).");
    }
    const double current = values.getReal("CURRENT");
    if (!(std::isfinite(current) && current >= 0.0)) {
        throw OpalException(
                "MatchCmd::getRequest",
                "The CURRENT of MATCH \"" + values.getName() + "\" must not be below 0.");
    }
    return {{emittances[0], emittances[1]}, current};
}

void MatchCmd::execute() { getRequest(ObjectValues(opalx::run::describeObject(*this))); }
