#include "Elements/OpalTrimCoil.h"

#include <cmath>
#include <sstream>
#include <utility>

#include "Attributes/Attributes.h"
#include "Track/ObjectValues.h"
#include "Utilities/OpalException.h"

std::map<std::string, TrimCoil> OpalTrimCoil::coils_m;

OpalTrimCoil::OpalTrimCoil()
    : Definition(
              SIZE, "TRIMCOIL",
              "The \"TRIMCOIL\" definition is a correction coil of a cyclotron. Inside the field "
              "region of every CYCLOTRONSECTOR that lists it, it adds a fixed radial profile to "
              "the field. BSCALE of the sector does not scale it.") {
    itsAttr[TYPE] = Attributes::makeUpperCaseString(
            "TYPE", "The coil type. Only \"PSI-BFIELD-MIRRORED\" is known.", "PSI-BFIELD-MIRRORED");
    itsAttr[RMIN] = Attributes::makeReal(
            "RMIN",
            "Inner radius of the profile in m, above 0. It shapes the profile; the field does not "
            "end there.");
    itsAttr[RMAX] = Attributes::makeReal(
            "RMAX",
            "Outer radius of the profile in m, above RMIN. It shapes the profile; the field does "
            "not end there.");
    itsAttr[BMAX]  = Attributes::makeReal("BMAX", "Strength of the coil in T. 0 adds nothing.");
    itsAttr[SLPTC] = Attributes::makeReal("SLPTC", "Slope of the profile in 1/m, above 0.");

    registerOwnership(AttributeHandler::STATEMENT);
}

OpalTrimCoil::~OpalTrimCoil() {}

void OpalTrimCoil::registerModel(const ObjectValues& values) {
    std::ostringstream error;
    error.precision(15);
    error << "TRIMCOIL \"" << values.getName() << "\": ";
    const auto reject = [&error]() {
        throw OpalException("OpalTrimCoil::registerModel", error.str());
    };

    const std::string type = values.getString("TYPE");
    if (type != "PSI-BFIELD-MIRRORED") {
        error << "TYPE must be \"PSI-BFIELD-MIRRORED\", not \"" << type << "\".";
        reject();
    }

    const TrimCoil coil{
            values.getReal("RMIN"), values.getReal("RMAX"), values.getReal("BMAX"),
            values.getReal("SLPTC")};
    const std::pair<const char*, double> named[] = {
            {"RMIN", coil.rmin}, {"RMAX", coil.rmax}, {"BMAX", coil.bmax}, {"SLPTC", coil.slope}};
    for (const auto& [name, value] : named) {
        if (!std::isfinite(value)) {
            error << name << " must be finite, not " << value << ".";
            reject();
        }
    }
    if (coil.rmin <= 0) {
        error << "RMIN must be above 0, not " << coil.rmin << " m.";
        reject();
    }
    if (coil.rmax <= coil.rmin) {
        error << "RMAX must be above RMIN = " << coil.rmin << " m, not " << coil.rmax << " m.";
        reject();
    }
    if (coil.slope <= 0) {
        error << "SLPTC must be above 0, not " << coil.slope << " 1/m.";
        reject();
    }
    coils_m[values.getName()] = coil;
}

std::optional<TrimCoil> OpalTrimCoil::getCoil(const std::string& name) {
    const auto found = coils_m.find(name);
    if (found == coils_m.end()) return std::nullopt;
    return found->second;
}

void OpalTrimCoil::clearCoils() { coils_m.clear(); }
