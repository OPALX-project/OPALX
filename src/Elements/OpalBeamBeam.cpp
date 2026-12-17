/**
 * @file OpalBeamBeam.cpp
 * @brief The BEAMBEAM input element.
 */
#include "Elements/OpalBeamBeam.h"

#include "AbsBeamline/BeamBeam.h"
#include "Attributes/Attributes.h"
#include "Utilities/OpalException.h"

#include <cmath>
#include <memory>
#include <sstream>
#include <string>
#include <utility>

OpalBeamBeam::OpalBeamBeam()
    : OpalElement(
              SIZE, "BEAMBEAM",
              "The \"BEAMBEAM\" element is a symmetric head-on collision of the first beam of the "
              "TRACK with an oncoming copy of itself, the mirror, at the interaction point in the "
              "middle of the element. While the first beam is in the element, the space-charge "
              "solve adds the field of the mirror and gives the field to the witness beams. It "
              "needs FIELDSOLVER TYPE=OPEN with a BINNING.") {
    itsAttr[COPY_TIME] = Attributes::makeReal(
            "COPY_TIME",
            "Time in s from which the mirror is on: from the first step that starts at or after "
            "it. 0: the mirror is never on. Default: 0.",
            0.0);
    itsAttr[BBRIGID] = Attributes::makeBool(
            "BBRIGID",
            "TRUE: the first beam deposits its charge but receives no field from the space-charge "
            "solve while it is in the element; external fields still act. Default: FALSE.",
            false);
    itsAttr[WITNESS_CONTAINERS] = Attributes::makeString(
            "WITNESS_CONTAINERS",
            "Beams that receive the field of the first beam and its mirror inside the element "
            "without depositing charge: NONE, or a comma-separated list of their indices in TRACK "
            "BEAMS, counted from 0 for the first beam, such as \"1,2\". Default: NONE.",
            "NONE");
    itsAttr[VISUALIZE] = Attributes::makeBool(
            "VISUALIZE",
            "TRUE: while the first beam is in the element, draw its position and that of the "
            "mirror along the element as a text animation in the terminal and in "
            "data/collision_ascii_frames.txt; costs one reduction over the first beam per step. "
            "Default: FALSE.",
            false);

    registerOwnership();
}

OpalBeamBeam::~OpalBeamBeam() {}

std::shared_ptr<ElementBase> OpalBeamBeam::build(const ObjectValues& values, double /*p0*/) {
    const std::string name = values.getName();
    const auto reject      = [&name](const std::string& message) {
        throw OpalException("OpalBeamBeam::build", name + ": " + message);
    };

    const double length = values.getReal("L");
    if (!(length > 0.0) || !std::isfinite(length)) {
        std::ostringstream value;
        value << length;
        reject("a BEAMBEAM needs a finite length L above 0 m, not " + value.str()
               + " m; its middle is the interaction point.");
    }

    BeamBeam::Settings settings;
    settings.copyTime = values.getReal("COPY_TIME");
    if (!(settings.copyTime >= 0.0) || !std::isfinite(settings.copyTime)) {
        std::ostringstream value;
        value << settings.copyTime;
        reject("COPY_TIME must be a finite time of 0 s or more, not " + value.str()
               + " s. 0 keeps the mirror off.");
    }
    settings.rigidSource = values.getBool("BBRIGID");
    try {
        settings.witnesses = BeamBeam::parseWitnesses(values.getString("WITNESS_CONTAINERS"));
    } catch (const OpalException& error) {
        reject(error.what());
    }
    settings.visualize = values.getBool("VISUALIZE");

    auto element = std::make_shared<BeamBeam>(name, std::move(settings));
    setCommonFields(*element, values);
    element->getGeometry().setElementLength(length);
    return element;
}
