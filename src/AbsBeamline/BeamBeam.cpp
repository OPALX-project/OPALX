/**
 * @file BeamBeam.cpp
 * @brief The BEAMBEAM element: a symmetric head-on collision of the first beam with its mirror.
 */
#include "AbsBeamline/BeamBeam.h"

#include "SpaceCharge/SelfFieldRequest.h"
#include "Utilities/OpalException.h"

#include <algorithm>
#include <cctype>
#include <stdexcept>
#include <utility>

BeamBeam::BeamBeam(const std::string& name, Settings settings)
    : FramelessElement(name), settings_m(std::move(settings)) {}

ElementType BeamBeam::getType() const { return ElementType::BEAMBEAM; }

void BeamBeam::initialise(PartBunch_t* bunch) { report_m.start(bunch, settings_m.visualize); }

void BeamBeam::goOffline() {
    report_m.finish();
    ElementBase::goOffline();
}

void BeamBeam::getFieldExtent(double& zBegin, double& zEnd) const {
    zBegin = 0.0;
    zEnd   = getGeometry().getElementLength();
}

std::optional<opalx::spacecharge::SelfFieldRequest> BeamBeam::selfFieldRequest(
        const SelfFieldQuery& query) {
    using Vector            = Vector_t<double, 3>;
    const double halfLength = 0.5 * getGeometry().getElementLength();

    opalx::spacecharge::SelfFieldRequest request;
    if (settings_m.copyTime > 0.0 && query.time.t >= settings_m.copyTime) {
        request.mirror = opalx::spacecharge::MirrorSource{
                .pointLab   = query.labToElement.transformFrom(Vector(0.0, 0.0, halfLength)),
                .chargeSign = 1};
    }
    request.sourceReceives = !settings_m.rigidSource;
    request.witnesses      = settings_m.witnesses;

    // The element has no field map and no field range, so the aperture of its regions is the
    // APERTURE, or without one the reach box, which is also the transverse extent of
    // getLocalSupportBox().
    const ApertureShape transverse = getRegions().aperture;
    opalx::spacecharge::OrientedBox region;
    region.centre = query.labToElement.transformFrom(
            Vector(transverse.centreX, transverse.centreY, halfLength));
    for (unsigned k = 0; k < 3; ++k) {
        Vector axis(0.0);
        axis(k)        = 1.0;
        region.axes[k] = query.labToElement.rotateFrom(axis);
    }
    region.half           = Vector(transverse.halfX, transverse.halfY, halfLength);
    request.witnessRegion = region;

    if (request.mirror && report_m.askSnapshot()) request.snapshotLabel = "interaction_start";
    report_m.record(query, getGeometry().getElementLength(), request);
    return request;
}

std::vector<std::size_t> BeamBeam::parseWitnesses(const std::string& value) {
    const auto reject = [&value](const std::string& reason) {
        throw OpalException(
                "BeamBeam::parseWitnesses", "WITNESS_CONTAINERS = \"" + value + "\": " + reason);
    };
    const auto trim = [](const std::string& text) {
        const auto blank = [](unsigned char c) {
            return std::isspace(c) != 0;
        };
        const auto first = std::find_if_not(text.begin(), text.end(), blank);
        const auto last  = std::find_if_not(text.rbegin(), text.rend(), blank).base();
        return first < last ? std::string(first, last) : std::string();
    };

    std::string whole = trim(value);
    std::transform(whole.begin(), whole.end(), whole.begin(), [](unsigned char c) {
        return static_cast<char>(std::toupper(c));
    });
    if (whole == "NONE") return {};
    if (whole.empty()) {
        reject("give NONE or a comma-separated list of beam indices, such as \"1,2\".");
    }

    std::vector<std::size_t> witnesses;
    std::size_t begin = 0;
    while (true) {
        const std::size_t comma = value.find(',', begin);
        const std::string entry =
                trim(value.substr(begin, comma == std::string::npos ? comma : comma - begin));
        if (entry.empty()) reject("an entry is empty.");
        if (!std::all_of(entry.begin(), entry.end(), [](unsigned char c) {
                return std::isdigit(c) != 0;
            })) {
            reject("\"" + entry + "\" is not a beam index (a whole number).");
        }
        std::size_t index = 0;
        try {
            index = std::stoull(entry);
        } catch (const std::out_of_range&) {
            reject("\"" + entry + "\" is too large for a beam index.");
        }
        if (index == 0) {
            reject("beam 0 is the source of the collision; witnesses are beams 1 and higher in "
                   "the order of TRACK BEAMS.");
        }
        if (std::find(witnesses.begin(), witnesses.end(), index) != witnesses.end()) {
            reject("beam " + entry + " is named twice.");
        }
        witnesses.push_back(index);
        if (comma == std::string::npos) break;
        begin = comma + 1;
    }
    return witnesses;
}
