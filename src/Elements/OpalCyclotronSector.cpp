#include "Elements/OpalCyclotronSector.h"

#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include "AbsBeamline/CyclotronSector.h"
#include "Attributes/Attributes.h"
#include "Elements/OpalTrimCoil.h"
#include "Utilities/OpalException.h"

OpalCyclotronSector::OpalCyclotronSector()
    : OpalElement(
              SIZE, "CYCLOTRONSECTOR",
              "The \"CYCLOTRONSECTOR\" element is one magnet sector of a cyclotron, given by a "
              "PSI sector map of the vertical field in the median plane. The origin of the "
              "element is the machine centre and its y axis points up. The sector covers the "
              "angles the map file covers, from 0 up to at most 360 deg, measured from the "
              "element's x axis towards its z axis. All sectors of a machine have the same X and "
              "Z and differ in THETA.") {
    itsAttr[FMAPFN] = Attributes::makeString(
            "FMAPFN",
            "PSI sector map file: the vertical field in the median plane on a polar grid, radii "
            "in mm, angles in degrees from 0 up to at most 360, field in kG.");
    itsAttr[SYM] = Attributes::makeReal(
            "SYM",
            "Number of equal sectors in the full circle, a whole number of at least 1. "
            "Optional; it is only checked against the angle the map file covers, which must be "
            "360 deg/SYM. Leave it out to take the angle from the file.");
    itsAttr[RMIN] = Attributes::makeReal(
            "RMIN",
            "First radius of the field map in m. Optional; if given, the map must have it.");
    itsAttr[RMAX] = Attributes::makeReal(
            "RMAX", "Last radius of the field map in m. Optional; if given, the map must have it.");
    itsAttr[VMIN] = Attributes::makeReal(
            "VMIN", "Lower end of the vertical range of the field in m. The field acts above it.",
            -0.05);
    itsAttr[VMAX] = Attributes::makeReal(
            "VMAX", "Upper end of the vertical range of the field in m. The field acts below it.",
            0.05);
    itsAttr[BSCALE]   = Attributes::makeReal("BSCALE", "Multiplier on the field of the map.", 1.0);
    itsAttr[TRIMCOIL] = Attributes::makeUpperCaseStringArray(
            "TRIMCOIL",
            "Names of the TRIMCOIL definitions that act on this sector. BSCALE does not scale "
            "them.");

    registerOwnership();
}

OpalCyclotronSector::~OpalCyclotronSector() {}

std::shared_ptr<ElementBase> OpalCyclotronSector::build(const ObjectValues& values, double /*p0*/) {
    auto element = std::make_shared<CyclotronSector>(values.getName());
    fill(*element, values);
    return element;
}

void OpalCyclotronSector::fill(CyclotronSector& element, const ObjectValues& values) {
    const std::string name = values.getName();
    const auto reject      = [&name](const std::string& message) {
        throw OpalException("OpalCyclotronSector::build", name + ": " + message);
    };

    // Checked before setCommonFields(), so that the specific message wins over the generic
    // "placement is over-specified" one.
    if (values.hasValue("ELEMEDGE")) {
        reject("a CYCLOTRONSECTOR cannot be placed with ELEMEDGE. ELEMEDGE positions an element "
               "by path length s along the reference orbit; the origin of a CYCLOTRONSECTOR is "
               "the machine centre, which is not on that orbit. Use an absolute 6D lab pose (X, "
               "Y, Z, THETA, PHI, PSI) instead. OPALX requires one placement convention for the "
               "whole beamline, so every other element in the line must use a 6D pose too.");
    }
    if (values.hasValue("L")) {
        reject("a CYCLOTRONSECTOR takes no L. Its extent is read from the field map named by "
               "FMAPFN.");
    }
    if (values.hasValue("APERTURE") && !values.getString("APERTURE").empty()) {
        reject("a CYCLOTRONSECTOR does not delete particles; its field ends at VMIN, VMAX and at "
               "the radial range of the map. Remove APERTURE.");
    }
    if (!values.hasValue("FMAPFN") || values.getString("FMAPFN").empty()) {
        reject("a CYCLOTRONSECTOR requires FMAPFN.");
    }

    std::ostringstream numbers;
    numbers.precision(15);
    std::optional<int> symmetry;
    if (values.hasValue("SYM")) {
        const double sym = values.getReal("SYM");
        if (!(sym >= 1) || sym > std::numeric_limits<int>::max() || sym != std::round(sym)) {
            numbers << sym;
            reject("SYM must be a whole number of at least 1, not " + numbers.str() + ".");
        }
        symmetry = static_cast<int>(sym);
    }
    const double vmin = values.getReal("VMIN");
    const double vmax = values.getReal("VMAX");
    if (!std::isfinite(vmin) || !std::isfinite(vmax) || vmin >= vmax) {
        numbers << "VMIN = " << vmin << " m, VMAX = " << vmax << " m";
        reject("VMIN and VMAX must be finite with VMIN < VMAX, not " + numbers.str() + ".");
    }
    const double bscale = values.getReal("BSCALE");
    if (!std::isfinite(bscale)) {
        numbers << bscale;
        reject("BSCALE must be finite, not " + numbers.str() + ".");
    }

    std::vector<TrimCoil> coils;
    for (const std::string& coil : values.getStringArray("TRIMCOIL")) {
        const auto found = OpalTrimCoil::getCoil(coil);
        if (!found) {
            reject("TRIMCOIL \"" + coil + "\" is not defined, or its definition has an error.");
        }
        coils.push_back(*found);
    }

    setCommonFields(element, values);

    const auto optional = [&values](const std::string& attribute) {
        return values.hasValue(attribute) ? std::optional(values.getReal(attribute)) : std::nullopt;
    };
    element.setFieldMapFN(values.getString("FMAPFN"));
    element.setSymmetry(symmetry);
    element.setRadii(optional("RMIN"), optional("RMAX"));
    element.setVerticalRange(vmin, vmax);
    element.setBScale(bscale);
    element.setTrimCoils(coils);
}
