#include "Elements/OpalProbe.h"

#include <cmath>
#include <memory>
#include <sstream>
#include <string>

#include "AbsBeamline/Monitor.h"
#include "Attributes/Attributes.h"
#include "Utilities/OpalException.h"

OpalProbe::OpalProbe()
    : OpalElement(
              SIZE, "PROBE",
              "The \"PROBE\" element records the particles that pass the plane z = 0 of the "
              "element's frame toward +z at RMIN <= x <= RMAX, as a MONITOR does. x runs along "
              "the probe and y is vertical and not limited. OUTFN names the output file.") {
    itsAttr[RMIN] = Attributes::makeReal("RMIN", "Start of the probe along x in m.");
    itsAttr[RMAX] = Attributes::makeReal("RMAX", "End of the probe along x in m.");

    registerOwnership();
}

OpalProbe::~OpalProbe() {}

std::shared_ptr<ElementBase> OpalProbe::build(const ObjectValues& values, double /*p0*/) {
    auto element = std::make_shared<Monitor>(values.getName());
    fill(*element, values);
    return element;
}

void OpalProbe::fill(Monitor& element, const ObjectValues& values) {
    const std::string name = values.getName();
    const auto reject      = [&name](const std::string& message) {
        throw OpalException("OpalProbe::build", name + ": " + message);
    };

    if (values.hasValue("TYPE")) {
        reject("a PROBE takes no TYPE. It records single particles, as a MONITOR of TYPE "
               "SPATIAL.");
    }
    if (values.hasValue("L")) {
        reject("a PROBE takes no L. It is a plane.");
    }
    if (values.hasValue("APERTURE") && !values.getString("APERTURE").empty()) {
        reject("a PROBE does not delete particles; it records from RMIN to RMAX. Remove "
               "APERTURE.");
    }
    if (!values.hasValue("RMIN") || !values.hasValue("RMAX")) {
        reject("a PROBE requires RMIN and RMAX.");
    }

    const double rmin = values.getReal("RMIN");
    const double rmax = values.getReal("RMAX");
    if (!std::isfinite(rmin) || !std::isfinite(rmax) || rmin >= rmax) {
        std::ostringstream numbers;
        numbers.precision(15);
        numbers << "RMIN = " << rmin << " m, RMAX = " << rmax << " m";
        reject("RMIN and RMAX must be finite with RMIN < RMAX, not " + numbers.str() + ".");
    }

    setCommonFields(element, values);

    element.setCollectionType(CollectionType::SPATIAL);
    element.setRange(rmin, rmax);
    element.setOutputFN(values.getString("OUTFN"));
}
