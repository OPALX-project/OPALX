/**
 * @file OpalBeamline.cpp
 * @brief Method definitions for OpalBeamline.
 */

#include "Elements/OpalBeamline.h"

#include "Elements/PlacementResolver.h"

#include "Moments/BeamMoments.h"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "Steppers/TrackReferenceStep.h"
#include "Structure/MeshGenerator.h"
#include "Utilities/LogicalError.h"
#include "Utilities/OpalException.h"
#include "Utilities/Util.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <regex>
#include <utility>

namespace {
    /**
     * @brief Where the field of @p e starts along the reference path: its ELEMEDGE, or 0 for an
     *        element placed by X, Y, Z, THETA, PHI, PSI (getElementPosition() throws without
     *        ELEMEDGE).
     */
    double fieldStart(const std::shared_ptr<ElementBase>& e) {
        return e->isElementPositionSet() ? e->getElementPosition() : 0.0;
    }

    /// @brief Order by fieldStart(), ties by name.
    bool byFieldStart(
            const std::shared_ptr<ElementBase>& a, const std::shared_ptr<ElementBase>& b) {
        return fieldStart(a) < fieldStart(b)
               || (fieldStart(a) == fieldStart(b) && a->getName() < b->getName());
    }
}  // namespace

OpalBeamline::OpalBeamline() : elements_m(), placed_m(false) {}

OpalBeamline::OpalBeamline(const Vector_t<double, 3>& origin, const Quaternion& rotation)
    : elements_m(), placed_m(false), coordTransformationTo_m(origin, rotation) {}

ElementSet OpalBeamline::getElements(const Vector_t<double, 3>& x) const {
    ElementSet elementSet;
    const auto selectIfInside = [&](const std::shared_ptr<ElementBase>& element) {
        if (element->isInside(transformToLocalCS(element, x))) elementSet.insert(element);
    };
    // Before placement is final the grid cannot be built; test every element then.
    if (!elementMapping_m && !placed_m) {
        for (const auto& element : elements_m)
            selectIfInside(element);
        return elementSet;
    }
    for (const auto& element : getElementMapping().elementsAt(x))
        selectIfInside(element);
    return elementSet;
}

void OpalBeamline::buildElementMapping(const std::array<unsigned, 3>& grid, double reach) {
    // The grid places each element by its reach, so every aperture must lie inside it.
    for (const auto& element : elements_m) {
        element->checkRegions();
    }
    elementMapping_m = std::make_unique<const GeneralElementMapping>(elements_m, grid, reach);
    anyRequestsSelfField_m =
            std::any_of(elements_m.begin(), elements_m.end(), [](const auto& element) {
                return element->requestsSelfField();
            });
}

const GeneralElementMapping& OpalBeamline::getElementMapping() const {
    if (!elementMapping_m) {
        throw LogicalError(
                "OpalBeamline::getElementMapping",
                "buildElementMapping() was not called after the last change of the elements.");
    }
    return *elementMapping_m;
}

ElementSet OpalBeamline::getElements() const {
    ElementSet elementSet;
    for (auto& item : elements_m) {
        elementSet.insert(item);
    }
    return elementSet;
}

bool OpalBeamline::applyOnHost(
        const ElementSet& elements, const Vector_t<double, 3>& r, const double t,
        Vector_t<double, 3>& E, Vector_t<double, 3>& B) {
    bool lost = false;
    for (const auto& element : elements) {
        const Vector_t<double, 3> localR = transformToLocalCS(element, r);
        Vector_t<double, 3> localE(0.0), localB(0.0);
        element->applyOnHost(localR, t, localE, localB);
        E += rotateFromLocalCS(element, localE);
        B += rotateFromLocalCS(element, localB);
        lost = lost
               || (element->getFlagDeleteOnTransverseExit()
                   && element->getRegions().inLossRegion(localR));
    }
    return lost;
}

bool OpalBeamline::applyOnHost(
        const Vector_t<double, 3>& r, const double t, Vector_t<double, 3>& E,
        Vector_t<double, 3>& B) const {
    return applyOnHost(getElements(r), r, t, E, B);
}

bool OpalBeamline::hasPlanes() const {
    return std::any_of(elements_m.begin(), elements_m.end(), [](const auto& element) {
        return element->hasPlanes();
    });
}

bool OpalBeamline::applyPlanesOnHost(
        const PartData& particle, const track_reference::Segment& segment,
        track_reference::State& end, const bool record) const {
    if (!hasPlanes()) return false;

    const track_reference::State& start = segment.start;
    const auto [lower, upper] =
            BoundingBox::getBoundingBox({start.position, end.position}).getCorners();
    std::vector<std::shared_ptr<ElementBase>> planeElements;
    for (const auto& element : getElementMapping().query(lower, upper, CoordinateSystemTrafo())) {
        if (element->hasPlanes()) planeElements.push_back(element);
    }
    sortByPassing(planeElements, start.position, end.position - start.position);

    // The start each element gets: start, until an element changes end.
    track_reference::State segmentStart = start;
    bool changed                        = false;
    for (const auto& element : planeElements) {
        const CoordinateSystemTrafo toElement = getCSTrafoLab2Element(element);
        track_reference::Segment local        = segment;
        local.start.position                  = toElement.transformTo(segmentStart.position);
        local.start.momentum                  = toElement.rotateTo(segmentStart.momentum);
        local.start.hitMaterial               = segmentStart.hitMaterial;
        local.electricField                   = toElement.rotateTo(segment.electricField);
        local.magneticField                   = toElement.rotateTo(segment.magneticField);
        track_reference::State localEnd{
                toElement.transformTo(end.position), toElement.rotateTo(end.momentum),
                end.hitMaterial};
        if (!element->applyPlanesOnHost(particle, local, localEnd, record)) {
            continue;
        }
        end = {toElement.transformFrom(localEnd.position), toElement.rotateFrom(localEnd.momentum),
               localEnd.hitMaterial};
        changed = true;
        // The straight line back from the new end, as StraightPath::start() for a drift.
        const double gamma = std::sqrt(1.0 + dot(end.momentum, end.momentum));
        segmentStart.position =
                end.position
                - (Physics::c * (segment.endTime - segment.startTime) / gamma) * end.momentum;
        segmentStart.momentum = end.momentum;
    }
    return changed;
}

void OpalBeamline::sortByPassing(
        std::vector<std::shared_ptr<ElementBase>>& elements, const Vector_t<double, 3>& point,
        const Vector_t<double, 3>& direction) {
    if (elements.size() < 2) return;
    std::vector<std::pair<double, std::shared_ptr<ElementBase>>> passing;
    passing.reserve(elements.size());
    for (const auto& element : elements) {
        const CoordinateSystemTrafo toElement = getCSTrafoLab2Element(element);
        const double along                    = toElement.rotateTo(direction)(2);
        const double lambda = along != 0.0 ? -toElement.transformTo(point)(2) / along
                                           : std::numeric_limits<double>::infinity();
        passing.emplace_back(lambda, element);
    }
    std::stable_sort(passing.begin(), passing.end(), [](const auto& a, const auto& b) {
        return a.first < b.first
               || (a.first == b.first && a.second->getLineIndex() < b.second->getLineIndex());
    });
    for (size_t i = 0; i < elements.size(); ++i) {
        elements[i] = std::move(passing[i].second);
    }
}

std::vector<ReferenceField> OpalBeamline::getReferenceFields(const PartBunch_t& bunch) const {
    Inform m("OpalBeamline::getReferenceFields");
    // The reference position is the one at the end of the step, and so is the time.
    const double t = bunch.getT();
    std::vector<ReferenceField> fields(bunch.getNumParticleContainers());
    for (size_t i = 0; i < fields.size(); ++i) {
        const auto pc = bunch.getParticleContainer(i);
        if (!pc || pc->getTotalNum() == 0) {
            continue;
        }
        applyOnHost(pc->getRefPartR(), t, fields[i].E, fields[i].B);
        m << level5 << "External fields (container " << i << "): externalE = " << fields[i].E
          << ", externalB = " << fields[i].B << endl;
    }
    return fields;
}

void OpalBeamline::switchElementsOff() {
    for (ElementList::iterator flit = elements_m.begin(); flit != elements_m.end(); ++flit)
        (*flit)->goOffline();
}

void OpalBeamline::applyExternalFields(PartBunch_t& bunch, double fieldFraction) {
    const StepTime time{
            bunch.getT(), bunch.getdT(), static_cast<long long>(bunch.getGlobalTrackStep()),
            fieldFraction};
    forEachElementInBunchFrame(
            bunch,
            [](const ElementBase& element) {
                return element.fieldFrame() == ElementFrame::Local;
            },
            [&time](const std::shared_ptr<ElementBase>& element,
                    const std::shared_ptr<ParticleContainer_t>& pc) {
                element->apply(pc, time);
            });
}

std::optional<opalx::spacecharge::SelfFieldRequest> OpalBeamline::selfFieldRequest(
        const PartBunch_t& bunch, const StepTime& time) {
    if (!anyRequestsSelfField_m) return std::nullopt;
    std::optional<opalx::spacecharge::SelfFieldRequest> request;
    std::string requester;
    for (const auto& element : candidateElements(bunch, 0)) {
        if (!element->requestsSelfField()) continue;
        auto answer = element->selfFieldRequest({time, getCSTrafoLab2Element(element)});
        if (!answer) continue;
        if (request) {
            throw OpalException(
                    "OpalBeamline::selfFieldRequest",
                    "The elements \"" + requester + "\" and \"" + element->getName()
                            + "\" both request a self field in the same step; at most one may.");
        }
        request   = std::move(answer);
        requester = element->getName();
    }
    return request;
}

void OpalBeamline::forEachElementInBunchFrame(
        PartBunch_t& bunch, const std::function<bool(const ElementBase&)>& selects,
        const std::function<void(
                const std::shared_ptr<ElementBase>&, const std::shared_ptr<ParticleContainer_t>&)>&
                func) {
    for (size_t ci = 0; ci < bunch.getNumParticleContainers(); ++ci) {
        const auto pc = bunch.getParticleContainer(ci);
        if (!pc) continue;
        const ParticleContainer_t::FrameScope scope(*pc, pc->frame());
        for (const auto& element : candidateElements(bunch, ci)) {
            if (!selects(*element)) continue;
            pc->enterFrame(elementFrame(element, *pc));
            func(element, pc);
        }
    }
}

std::vector<std::shared_ptr<ElementBase>> OpalBeamline::candidateElements(
        const PartBunch_t& bunch, size_t ci, const double margin) const {
    const auto pc = bunch.getParticleContainer(ci);
    if (!bunch.isPcActive(ci) || !pc) {
        return {};
    }
    // A container without its own or its root's reference particle has no bunch frame.
    const auto root = bunch.getParticleContainer(bunch.isFollower(ci) ? bunch.getPcRoot(ci) : ci);
    if (!root || !root->getReference()) {
        return {};
    }
    pc->requireReferenceFrame("OpalBeamline::candidateElements");

    // Bunch bounds for this container; an empty container queries the point at the reference
    // particle.
    Vector_t<double, 3> rmin(0.0), rmax(0.0);
    if (pc->getTotalNum() > 0) {
        const auto bounds = opalx::moments::compute(*pc, opalx::moments::Moment::Bounds);
        rmin              = bounds.minR();
        rmax              = bounds.maxR();
    }

    // The bunch box, extended forward by c dt, the distance one step can cover. The extension
    // is kept because an element found one step earlier moves the bunch into its frame and back,
    // which rounds the positions: without it the last digits of the results change. Elements
    // come in lattice order.
    Vector_t<double, 3> upper = rmax;
    upper(2) += Physics::c * bunch.getdT();
    rmin -= margin;
    upper += margin;
    return getElementMapping().query(rmin, upper, pc->getToLabTrafo());
}

ParticleFrame OpalBeamline::beamlineFrame(const ParticleContainer_t& pc) const {
    return ParticleFrame(ParticleFrame::Kind::Beamline, getCSTrafoLab2Local() * pc.getToLabTrafo());
}

ParticleFrame OpalBeamline::elementFrame(
        const std::shared_ptr<ElementBase>& element, const ParticleContainer_t& pc) const {
    return ParticleFrame(
            ParticleFrame::Kind::Element,
            getMisalignment(element) * (getCSTrafoLab2Local(element) * pc.getToLabTrafo()),
            element.get());
}

size_t OpalBeamline::markBackwardParticlesAtSourcePlane(
        PartBunch_t& bunch, const opalx::spacecharge::DirichletPlaneConfig& plane) const {
    // TODO: make this a SOURCE element, as in OPAL.
    using namespace opalx::spacecharge;
    if (plane.kind == DirichletPlaneType::None) {
        return 0;
    }

    const double sourcePlaneZ = plane.planeZ;
    // Legacy OPAL's SOURCE element is 5 cm long and is shifted upstream from ELEMEDGE.
    // Source::apply deletes only once a particle crosses the element-local entrance plane
    // (Rz <= 0), not when it crosses the cathode/image plane at ELEMEDGE.
    constexpr double legacySourceLength = 0.05;
    const double sourceLossPlaneZ       = sourcePlaneZ - legacySourceLength;

    size_type localTotalMarked = 0;
    const size_t nContainers   = bunch.getNumParticleContainers();
    for (size_t ci = 0; ci < nContainers; ++ci) {
        if (!bunch.isPcActive(ci)) {
            continue;
        }

        auto pc = bunch.getParticleContainer(ci);
        if (!pc || pc->getLocalNum() == 0) {
            continue;
        }

        // Read source-frame coordinates in the kernel; the particles stay where they are.
        const auto toSource = pc->frame().to(beamlineFrame(*pc)).rigid();
        localTotalMarked += pc->markBackwardParticles(toSource, sourceLossPlaneZ);
    }

    size_type globalTotalMarked = 0;
    ippl::Comm->allreduce(localTotalMarked, globalTotalMarked, 1, std::plus<size_type>());
    return static_cast<size_t>(globalTotalMarked);
}

size_t OpalBeamline::applyElementApertures(PartBunch_t& bunch) {
    size_t localMarked = 0;
    for (size_t ci = 0; ci < bunch.getNumParticleContainers(); ++ci) {
        const auto pc = bunch.getParticleContainer(ci);
        for (const auto& element : candidateElements(bunch, ci)) {
            // The check reads local positions in its kernel; the particles stay where they are.
            // Marks are flushed by the single deletion at the end of the step.
            const auto toLocal = pc->frame().to(elementFrame(element, *pc)).rigid();
            localMarked += element->markOutsideAperture(pc, toLocal);
        }
    }

    size_t globalMarked = 0;
    ippl::Comm->allreduce(localMarked, globalMarked, 1, std::plus<size_t>());
    return globalMarked;
}

size_t OpalBeamline::applyPlanes(
        PartBunch_t& bunch, const size_t container, const StraightPath& path) {
    if (!hasPlanes()) return 0;

    const auto pc = bunch.getParticleContainer(container);
    std::vector<std::shared_ptr<ElementBase>> planeElements;
    for (const auto& element :
         candidateElements(bunch, container, Physics::c * path.duration * bunch.getdT())) {
        if (element->hasPlanes()) planeElements.push_back(element);
    }
    // The reference of the container or of its root, in the lab. The tracker moves it after the
    // particles' step, so it is still the one at the start of the step.
    const auto root = bunch.getParticleContainer(
            bunch.isFollower(container) ? bunch.getPcRoot(container) : container);
    if (root && root->getReference()) {
        sortByPassing(planeElements, root->getRefPartR(), root->getRefPartP());
    }

    size_t localMarked = 0;
    for (const auto& element : planeElements) {
        localMarked +=
                element->applyPlanes(pc, pc->frame().to(elementFrame(element, *pc)).rigid(), path);
    }
    return localMarked;
}

void OpalBeamline::placeElements() {
    if (elements_m.empty()) {
        return;
    }
    elements_m.sort(byFieldStart);
    if (!placed_m) {
        // Resolve every element's lab-to-entrance transform (6D pose and ELEMEDGE) at once.
        PlacementResolver::resolve(elements_m, coordTransformationTo_m);
        placed_m = true;
    }
    elementMapping_m.reset();
}

ElementList OpalBeamline::getElementByType(ElementType type) const {
    ElementList elements_of_requested_type;
    for (const auto& element : elements_m) {
        if (element->getType() == type) {
            elements_of_requested_type.push_back(element);
        }
    }
    return elements_of_requested_type;
}

void OpalBeamline::save3DLattice(const std::string& inputBasename) {
    if (ippl::Comm->rank() != 0) return;

    ElementList::iterator it  = elements_m.begin();
    ElementList::iterator end = elements_m.end();

    std::ofstream pos;
    std::string fileName = Util::combineFilePath(
            {Util::auxiliaryOutputDirectory, inputBasename + "_ElementPositions.txt"});
    pos.open(fileName);

    MeshGenerator mesh;
    for (auto scan = it; scan != end; ++scan) {
        const std::shared_ptr<ElementBase> scanElement = (*scan);
        if (scanElement->getType() == ElementType::DRIFT) {
            continue;
        }

        double minor = 0.0;
        double major = 0.0;
        if (MeshGenerator::getTransverseSupport(*scanElement, minor, major)) {
            mesh.setDriftReference(0.5 * minor, 0.5 * major);
            break;
        }
    }

    for (; it != end; ++it) {
        std::shared_ptr<ElementBase> element = (*it);
        CoordinateSystemTrafo nominalBody    = getCSTrafoLab2Local(element);
        CoordinateSystemTrafo toBegin        = getNominalEntryTransform(element);
        CoordinateSystemTrafo toEnd          = getNominalExitTransform(element);
        Vector_t<double, 3> entry3D          = toBegin.getOrigin();
        Vector_t<double, 3> exit3D           = toEnd.getOrigin();

        mesh.add(*(element.get()));

        if (element->getGeometry().isBend()) {
            std::vector<Vector_t<double, 3>> designPath = element->getGeometry().getDesignPath();
            unsigned int size                           = designPath.size();

            unsigned int minNumSteps = std::max(
                    20u,
                    static_cast<unsigned int>(std::ceil(
                            std::abs(element->getGeometry().getBendAngle() * Units::rad2deg))));

            unsigned int frequency =
                    std::max(1u, static_cast<unsigned int>(std::floor((double)size / minNumSteps)));

            pos << std::setw(30) << std::left
                << std::string("\"ENTRY EDGE: ") + element->getName() + std::string("\"")
                << std::setw(18) << std::setprecision(10) << entry3D(2) << std::setw(18)
                << std::setprecision(10) << entry3D(0) << std::setw(18) << std::setprecision(10)
                << entry3D(1) << "\n";

            Vector_t<double, 3> position = nominalBody.transformFrom(designPath.front());
            pos << std::setw(30) << std::left
                << std::string("\"BEGIN: ") + element->getName() + std::string("\"")
                << std::setw(18) << std::setprecision(10) << position(2) << std::setw(18)
                << std::setprecision(10) << position(0) << std::setw(18) << std::setprecision(10)
                << position(1) << std::endl;

            for (unsigned int i = frequency; i + 1 < size; i += frequency) {
                position = nominalBody.transformFrom(designPath[i]);
                pos << std::setw(30) << std::left
                    << std::string("\"MID: ") + element->getName() + std::string("\"")
                    << std::setw(18) << std::setprecision(10) << position(2) << std::setw(18)
                    << std::setprecision(10) << position(0) << std::setw(18)
                    << std::setprecision(10) << position(1) << std::endl;
            }

            position = nominalBody.transformFrom(designPath.back());
            pos << std::setw(30) << std::left
                << std::string("\"END: ") + element->getName() + std::string("\"") << std::setw(18)
                << std::setprecision(10) << position(2) << std::setw(18) << std::setprecision(10)
                << position(0) << std::setw(18) << std::setprecision(10) << position(1)
                << std::endl;

            pos << std::setw(30) << std::left
                << std::string("\"EXIT EDGE: ") + element->getName() + std::string("\"")
                << std::setw(18) << std::setprecision(10) << exit3D(2) << std::setw(18)
                << std::setprecision(10) << exit3D(0) << std::setw(18) << std::setprecision(10)
                << exit3D(1) << std::endl;
        } else {
            pos << std::setw(30) << std::left
                << std::string("\"BEGIN: ") + element->getName() + std::string("\"")
                << std::setw(18) << std::setprecision(10) << entry3D(2) << std::setw(18)
                << std::setprecision(10) << entry3D(0) << std::setw(18) << std::setprecision(10)
                << entry3D(1) << "\n";

            pos << std::setw(30) << std::left
                << std::string("\"END: ") + element->getName() + std::string("\"") << std::setw(18)
                << std::setprecision(10) << exit3D(2) << std::setw(18) << std::setprecision(10)
                << exit3D(0) << std::setw(18) << std::setprecision(10) << exit3D(1) << std::endl;
        }
    }
    mesh.write(inputBasename);
}

namespace {
    std::string parseInput(const std::string& inputFileName) {
        std::ifstream in(inputFileName);
        std::string source("");
        std::string str;
        char testBit;
        const std::string commentFormat("");
        const std::regex empty("^[ \t]*$");
        const std::regex lineEnd(";");
        const std::string lineEndFormat(";\n");
        // A quoted string is matched first and kept ($1), so a "//" inside it is not a comment.
        const std::regex cppCommentExpr("(\"[^\"]*\"|'[^']*')|//.*");
        const std::string cppCommentFormat("$1");
        const std::regex cCommentExpr("/\\*.*?\\*/");
        bool priorEmpty = true;

        in.get(testBit);
        // good() also ends the loop if the input file could not be opened.
        while (in.good()) {
            in.putback(testBit);

            std::getline(in, str);
            str = std::regex_replace(
                    str, cppCommentExpr, cppCommentFormat, std::regex_constants::format_default);
            str = std::regex_replace(
                    str, empty, commentFormat, std::regex_constants::format_default);
            if (!str.empty()) {
                source += str;  // + '\n';
                priorEmpty = false;
            } else if (!priorEmpty) {
                source += "##EMPTY_LINE##";
                priorEmpty = true;
            }

            in.get(testBit);
        }

        source = std::regex_replace(source, cCommentExpr, commentFormat);
        source = std::regex_replace(
                source, lineEnd, lineEndFormat,
                std::regex_constants::match_default | std::regex_constants::format_default);

        return source;
    }

    unsigned int getMinimalSignificantDigits(double num, const unsigned int maxDigits) {
        char buf[32];
        snprintf(buf, 32, "%.*f", maxDigits + 1, num);
        std::string numStr(buf);
        unsigned int length = numStr.length();

        unsigned int numDigits = maxDigits;
        unsigned int i         = 2;
        while (i < maxDigits + 1 && numStr[length - i] == '0') {
            --numDigits;
            ++i;
        }

        return numDigits;
    }

    std::string round2string(double num, const unsigned int maxDigits) {
        char buf[64];

        snprintf(buf, 64, "%.*f", getMinimalSignificantDigits(num, maxDigits), num);

        return std::string(buf);
    }
}  // namespace

void OpalBeamline::save3DInput(const std::string& inputFileName, const std::string& inputBasename) {
    if (ippl::Comm->rank() != 0) return;

    ElementList::iterator it  = elements_m.begin();
    ElementList::iterator end = elements_m.end();

    std::string input = parseInput(inputFileName);
    std::string fname =
            Util::combineFilePath({Util::auxiliaryOutputDirectory, inputBasename + "_3D.opal"});
    std::ofstream pos(fname);

    for (; it != end; ++it) {
        std::shared_ptr<ElementBase> element = (*it);
        std::string elementName              = element->getName();
        // Group 1 is the definition up to the attribute. It must start the statement, so that
        // FOCUS does not match inside DEFOCUS; the name's '.' must not match any character.
        const std::string definition =
                "((?:^|[^A-Za-z0-9_.'])"
                + std::regex_replace(elementName, std::regex("[.^$|()\\[\\]{}*+?\\\\]"), "\\$&")
                + "\\s*:[^\\n]*)";
        const std::regex replacePSI(definition + "\\bPSI\\s*=[^,;]*,?", std::regex::icase);
        input = std::regex_replace(input, replacePSI, "$1");

        const std::regex replaceELEMEDGE(definition + "ELEMEDGE\\s*=[^,;]*(.)", std::regex::icase);

        // X, Y, Z, THETA, PHI, PSI are relative to the LINE start, which stays in the file.
        CoordinateSystemTrafo cst =
                getCSTrafoLab2Local(element) * coordTransformationTo_m.inverted();
        Vector_t<double, 3> origin = cst.getOrigin();
        Vector_t<double, 3> orient =
                Util::getTaitBryantAngles(cst.getRotation().conjugate(), elementName);
        for (unsigned int d = 0; d < 3; ++d)
            orient(d) *= Units::rad2deg;

        std::string x =
                (std::abs(origin(0)) > 1e-10 ? "X = " + round2string(origin(0), 10) + ", " : "");
        std::string y =
                (std::abs(origin(1)) > 1e-10 ? "Y = " + round2string(origin(1), 10) + ", " : "");
        // Always written, so that the replacement of ELEMEDGE is never empty.
        std::string z = "Z = " + round2string(origin(2), 10) + ", ";

        std::string theta =
                (orient(0) > 1e-10 ? "THETA = " + round2string(orient(0), 6) + " * PI / 180, "
                                   : "");
        std::string phi =
                (orient(1) > 1e-10 ? "PHI = " + round2string(orient(1), 6) + " * PI / 180, " : "");
        std::string psi =
                (orient(2) > 1e-10 ? "PSI = " + round2string(orient(2), 6) + " * PI / 180, " : "");
        std::string coordTrafo = x + y + z + theta + phi + psi;
        coordTrafo             = coordTrafo.substr(0, coordTrafo.length() - 2);  // remove last ', '

        std::string position = ("$1" + coordTrafo + "$2");

        input = std::regex_replace(input, replaceELEMEDGE, position);
    }

    const std::regex empty("##EMPTY_LINE##");
    const std::string emptyFormat("\n");
    input = std::regex_replace(input, empty, emptyFormat);

    pos << input << std::endl;
}
