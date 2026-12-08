#include "Elements/OpalSingleGap.h"

#include <cmath>
#include <memory>
#include <sstream>
#include <string>

#include "AbsBeamline/SingleGap.h"
#include "Attributes/Attributes.h"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "Utilities/OpalException.h"

OpalSingleGap::OpalSingleGap()
    : OpalElement(
              SIZE, "SINGLEGAP",
              "The \"SINGLEGAP\" element is the accelerating slit of a cyclotron cavity: the "
              "plane z = 0 of the element's frame, passed toward +z. Each particle that passes "
              "it gets one change of energy and direction. x runs along the gap and y is "
              "vertical. The voltage along the gap is VOLT times the profile f(u) of FMAPFN, "
              "with u = (x - RMIN)/(RMAX - RMIN); outside RMIN..RMAX the gap does nothing.") {
    itsAttr[FMAPFN] = Attributes::makeString(
            "FMAPFN",
            "Profile file: the number of points, then one line u, f, df/du per point, with u "
            "increasing from 0 to 1.");
    itsAttr[VOLT] = Attributes::makeReal("VOLT", "Peak voltage of the gap in MV.", 0.0);
    itsAttr[FREQ] = Attributes::makeReal("FREQ", "Frequency of the voltage in MHz.");
    itsAttr[PHI0] = Attributes::makeReal(
            "PHI0", "Phase phi0 in deg; the voltage goes with cos(2 pi FREQ t - phi0).", 0.0);
    itsAttr[GAPWIDTH] = Attributes::makeReal(
            "GAPWIDTH", "Width of the gap along z in m, for the transit time factor.", 0.0);
    itsAttr[RMIN] = Attributes::makeReal("RMIN", "Start of the profile along x in m.");
    itsAttr[RMAX] = Attributes::makeReal("RMAX", "End of the profile along x in m.");

    registerOwnership();
}

OpalSingleGap::~OpalSingleGap() {}

std::shared_ptr<ElementBase> OpalSingleGap::build(const ObjectValues& values, double /*p0*/) {
    auto element = std::make_shared<SingleGap>(values.getName());
    fill(*element, values);
    return element;
}

void OpalSingleGap::fill(SingleGap& element, const ObjectValues& values) {
    const std::string name = values.getName();
    const auto reject      = [&name](const std::string& message) {
        throw OpalException("OpalSingleGap::build", name + ": " + message);
    };

    if (values.hasValue("L")) {
        reject("a SINGLEGAP takes no L. It is a plane; GAPWIDTH gives the width of the gap.");
    }
    if (values.hasValue("APERTURE") && !values.getString("APERTURE").empty()) {
        reject("a SINGLEGAP does not delete particles; it acts from RMIN to RMAX. Remove "
               "APERTURE.");
    }
    if (!values.hasValue("FMAPFN") || values.getString("FMAPFN").empty()) {
        reject("a SINGLEGAP requires FMAPFN.");
    }
    if (!values.hasValue("RMIN") || !values.hasValue("RMAX")) {
        reject("a SINGLEGAP requires RMIN and RMAX.");
    }

    const double volt  = values.getReal("VOLT");
    const double freq  = values.getReal("FREQ");
    const double phi0  = values.getReal("PHI0");
    const double width = values.getReal("GAPWIDTH");
    const double rmin  = values.getReal("RMIN");
    const double rmax  = values.getReal("RMAX");
    std::ostringstream numbers;
    numbers.precision(15);
    if (!std::isfinite(volt) || !std::isfinite(phi0)) {
        reject("VOLT and PHI0 must be finite.");
    }
    if (!(freq > 0.0) || !std::isfinite(freq)) {
        numbers << freq;
        reject("FREQ must be a finite frequency above 0 MHz, not " + numbers.str() + ".");
    }
    if (!(width >= 0.0) || !std::isfinite(width)) {
        numbers << width;
        reject("GAPWIDTH must be finite and not negative, not " + numbers.str() + " m.");
    }
    if (!std::isfinite(rmin) || !std::isfinite(rmax) || rmin >= rmax) {
        numbers << "RMIN = " << rmin << " m, RMAX = " << rmax << " m";
        reject("RMIN and RMAX must be finite with RMIN < RMAX, not " + numbers.str() + ".");
    }

    setCommonFields(element, values);

    element.setProfileFile(values.getString("FMAPFN"));
    element.setVoltage(volt * 1e6);  // MV to V
    element.setAngularFrequency(Physics::two_pi * freq * Units::MHz2Hz);
    element.setPhase(phi0 * Units::deg2rad);
    element.setGapWidth(width);
    element.setRange(rmin, rmax);
}
