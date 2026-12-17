/**
 * @file OpalBeamline.h
 * @brief The elements of one RUN, their placement, and the fields and losses they apply.
 */

#ifndef OPAL_BEAMLINE_H
#define OPAL_BEAMLINE_H

#include <array>
#include <functional>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "AbsBeamline/ElementBase.h"
#include "PartBunch/PartBunch.h"

#include "Utilities/ElementList.h"

#include "Algorithms/CoordinateSystemTrafo.h"
#include "Algorithms/GeneralElementMapping.h"
#include "SpaceCharge/SelfFieldRequest.h"
#include "SpaceCharge/SpaceChargeConfig.h"
#include "Structure/ReferenceField.h"

#include "OPALTypes.h"

/**
 * @brief The elements of one RUN in one list, placed in the lab. addElement() adds an element,
 *        placeElements() places them all, and buildElementMapping() builds the element grid
 *        (GeneralElementMapping) through which elements are found by position.
 */
class OpalBeamline {
public:
    /// @brief Empty beamline whose LINE starts at the lab origin.
    OpalBeamline();

    /**
     * @brief Empty beamline.
     *
     * @param origin    Position of the LINE start in the lab (m), from LINE ORIGIN.
     * @param rotation  Rotation from the lab to the LINE start frame, from LINE ORIENTATION.
     */
    OpalBeamline(const Vector_t<double, 3>& origin, const Quaternion& rotation);

    /**
     * @brief The elements whose isInside() holds at lab position @p x (m), each tested in its
     *        own frame with misalignment (transformToLocalCS()). Being selected does not mean
     *        the element has a field at @p x. The candidates come from the element grid; before
     *        placeElements() every element is tested, and between placeElements() and
     *        buildElementMapping() the call throws.
     */
    ElementSet getElements(const Vector_t<double, 3>& x) const;

    /**
     * @brief Build the element grid from the placed elements, with @p grid cells along x, y and
     *        z (OPTION ELEMENTMAPPINGGRID) and @p reach (m) for the elements without REACH
     *        (OPTION ELEMENTMAPPINGREACH). First checks that each element's aperture lies inside
     *        its reach (ElementBase::checkRegions()) and throws if not. Call once placement,
     *        misalignment and field-map extents are final; a later addElement() drops the grid.
     *        Also notes whether some element requestsSelfField() (selfFieldRequest()).
     */
    void buildElementMapping(const std::array<unsigned, 3>& grid, double reach);

    /// @brief The element grid. Throws if buildElementMapping() has not built it.
    const GeneralElementMapping& getElementMapping() const;

    /// @brief All elements, in the order they were added (ElementSet orders by line index).
    ElementSet getElements() const;

    /**
     * @brief Lab position @p r in the frame of @p comp, misalignment included
     *        (getCSTrafoLab2Element()). The bunch and the reference see the element there.
     */
    static Vector_t<double, 3> transformToLocalCS(
            const std::shared_ptr<ElementBase>& comp, const Vector_t<double, 3>& r);

    /// @brief Position @p r in the frame of @p comp, misalignment included, in the lab.
    static Vector_t<double, 3> transformFromLocalCS(
            const std::shared_ptr<ElementBase>& comp, const Vector_t<double, 3>& r);

    /// @brief Lab vector @p r rotated into the frame of @p comp, misalignment included.
    static Vector_t<double, 3> rotateToLocalCS(
            const std::shared_ptr<ElementBase>& comp, const Vector_t<double, 3>& r);

    /// @brief Vector @p r in the frame of @p comp, misalignment included, rotated into the lab.
    static Vector_t<double, 3> rotateFromLocalCS(
            const std::shared_ptr<ElementBase>& comp, const Vector_t<double, 3>& r);

    /// @brief Lab -> frame of @p comp, without misalignment: its placement.
    static CoordinateSystemTrafo getCSTrafoLab2Local(const std::shared_ptr<ElementBase>& comp);

    /// @brief Lab -> frame of @p comp, with misalignment: getMisalignment() * placement.
    static CoordinateSystemTrafo getCSTrafoLab2Element(const std::shared_ptr<ElementBase>& comp);

    /// @brief Lab -> LINE start (LINE ORIGIN and ORIENTATION).
    CoordinateSystemTrafo getCSTrafoLab2Local() const;

    /// @brief Misalignment of @p comp (DX, DY, DZ, DTHETA, DPHI, DPSI), in its own frame.
    static CoordinateSystemTrafo getMisalignment(const std::shared_ptr<ElementBase>& comp);

    /// @brief Lab -> entrance edge of @p comp, without misalignment.
    CoordinateSystemTrafo getNominalEntryTransform(const std::shared_ptr<ElementBase>& comp) const;

    /// @brief Lab -> exit edge of @p comp, without misalignment.
    CoordinateSystemTrafo getNominalExitTransform(const std::shared_ptr<ElementBase>& comp) const;

    /// @brief Switch every element off (ElementBase::goOffline()).
    void switchElementsOff();

    /**
     * @brief Apply the field of every element near each active container of @p bunch whose
     *        fieldFrame() is ElementFrame::Local, with the container in that element's frame.
     *        Elements get the bunch time, time step and step number (ElementBase::apply()) and
     *        sample their fields at t + @p fieldFraction dt. Each container goes from one
     *        element's frame directly to the next and returns to its reference frame after its
     *        last element, also when an element throws. Collective.
     */
    void applyExternalFields(PartBunch_t& bunch, double fieldFraction = 0.5);

    /**
     * @brief The self-field request of the element near the first container of @p bunch, the
     *        source, if that element returns one (ElementBase::selfFieldRequest()).
     *
     * Returns std::nullopt at once, without a reduction or a grid query, if no element of the
     * line requestsSelfField() (noted by buildElementMapping()). Otherwise it asks every
     * requesting element among the elements near the source, the elements applyExternalFields()
     * selects for it, with @p time and the element's getCSTrafoLab2Element(). Collective then.
     * @param time The step; t is the bunch time at the start of the step.
     * @throws OpalException if two elements return a request in the same step.
     */
    std::optional<opalx::spacecharge::SelfFieldRequest> selfFieldRequest(
            const PartBunch_t& bunch, const StepTime& time);

    /**
     * @brief Mark the particles of @p bunch outside the transverse aperture of each element near
     *        their container. The particles stay where they are; the marks wait for the next
     *        deletion. Returns the global number of newly marked particles. Collective.
     */
    size_t applyElementApertures(PartBunch_t& bunch);

    /**
     * @brief Let the elements with planes (ElementBase::hasPlanes()) near container
     *        @p container of @p bunch act on its particles, which have just taken the straight
     *        segment @p path (ElementBase::applyPlanes()). Collective.
     *
     * Returns instantly if no element of the line has planes. 
     * The bunch box is extended by c * duration * dt to find the planes. 
     * The elements are called in the order in which the reference particle of the container
     * passes their planes. 
     * @return The local number of particles the elements newly marked as lost.
     */
    size_t applyPlanes(PartBunch_t& bunch, size_t container, const StraightPath& path);

    /// @brief Whether any element of the line has planes (ElementBase::hasPlanes()).
    bool hasPlanes() const;

    /// @brief The LINE start frame, in which particles are emitted, for the particles of @p pc.
    ParticleFrame beamlineFrame(const ParticleContainer_t& pc) const;

    /**
     * @brief Mark the particles of the active containers of @p bunch that move backwards at or
     *        behind the source plane, read in the LINE start frame; the particles stay where
     *        they are. The source plane is the Dirichlet plane @p plane of the space-charge
     *        solver, at z = R0Z of the emitting EMISSIONSOURCE; particles are lost 5 cm upstream
     *        of it, at the entrance of the old OPAL SOURCE element. Returns the global number of
     *        newly marked particles, 0 without a Dirichlet plane. Collective.
     */
    size_t markBackwardParticlesAtSourcePlane(
            PartBunch_t& bunch, const opalx::spacecharge::DirichletPlaneConfig& plane) const;

    /**
     * @brief Add the fields of @p elements at lab position @p r (m) and time @p t (s) to @p E
     *        (V/m) and @p B (T), in lab coordinates. Each element gets @p r in its frame
     *        (transformToLocalCS()) and adds its field with ElementBase::applyOnHost(); the field
     *        is rotated back to the lab. Elements are summed in line order. Returns whether @p r
     *        is in the loss region of one of the elements, by the test of
     *        ElementBase::markOutsideAperture().
     */
    static bool applyOnHost(
            const ElementSet& elements, const Vector_t<double, 3>& r, double t,
            Vector_t<double, 3>& E, Vector_t<double, 3>& B);

    /// @brief The static applyOnHost() over getElements(@p r).
    bool applyOnHost(
            const Vector_t<double, 3>& r, double t, Vector_t<double, 3>& E,
            Vector_t<double, 3>& B) const;

    /**
     * @brief Let the elements with planes (ElementBase::hasPlanes()) act on one particle that
     *        took the straight segment @p segment, from its lab start state to the lab
     *        state @p end.
     *
     * Returns at once if no element of the line has planes. Otherwise it takes every element
     * with planes whose box in the element grid touches the box around the start and @p end, so
     * that a segment longer than an element still finds it, in the order in which the segment
     * passes their planes (sortByPassing()). Each gets both states and the two fields in its
     * frame, misalignment included (getCSTrafoLab2Element()), the times and momentumAt as they
     * are, and calls ElementBase::applyPlanesOnHost(); @p end is moved back to the lab only if
     * the element changed it, so an unchanged @p end keeps every bit. Once an element changed
     * @p end, the elements after it get as start the straight line back from the new end over
     * the duration of the segment with the new momentum, as StraightPath::start() does for a
     * drift.
     * @param particle Mass and charge of the particle.
     * @param record Whether the elements may record.
     * @return Whether an element changed @p end.
     */
    bool applyPlanesOnHost(
            const PartData& particle, const track_reference::Segment& segment,
            track_reference::State& end, bool record) const;

    /**
     * @brief The external field at the reference particle of each container of @p bunch, at the
     *        end of the last time step; zero for an empty container.
     */
    std::vector<ReferenceField> getReferenceFields(const PartBunch_t& bunch) const;

    /**
     * @brief Add @p element itself (no copy) to the elements and call its initialise() with
     *        @p bunch. For elements built for one RUN only (opalx::run::buildElements()).
     */
    void addElement(std::shared_ptr<ElementBase> element, PartBunch_t& bunch);

    /**
     * @brief Sort the elements by ELEMEDGE (ties by name), give each its lab placement once
     *        (PlacementResolver::resolve()) and drop the element grid. A 6D pose (X, Y, Z,
     *        THETA, PHI, PSI) is composed with the LINE start; an ELEMEDGE element is placed by
     *        walking the reference path through the sorted elements, turning at each bend.
     */
    void placeElements();

    /**
     * @brief Write the element positions to data/<@p inputBasename>_ElementPositions.txt and
     *        the element meshes to data/<@p inputBasename>_ElementPositions.py, on rank 0 only.
     */
    void save3DLattice(const std::string& inputBasename);

    /**
     * @brief Write data/<@p inputBasename>_3D.opal: the input file @p inputFileName with each
     *        ELEMEDGE replaced by X, Y, Z, THETA, PHI, PSI relative to the LINE start, on rank 0
     *        only.
     */
    void save3DInput(const std::string& inputFileName, const std::string& inputBasename);

    /// @brief The elements of type @p type, in the order of the element list.
    ElementList getElementByType(ElementType type) const;

private:
    /**
     * @brief Call @p func for each element near each active container of @p bunch for which
     *        @p selects is true, with the container in that element's frame. The container
     *        goes from one selected element's frame directly to the next and returns to its
     *        reference frame after its last element, so no frame outlives the call. Unselected
     *        elements cost no transform.
     */
    void forEachElementInBunchFrame(
            PartBunch_t& bunch, const std::function<bool(const ElementBase&)>& selects,
            const std::function<
                    void(const std::shared_ptr<ElementBase>&,
                         const std::shared_ptr<ParticleContainer_t>&)>& func);

    /**
     * @brief The elements near container @p ci of @p bunch, in the order of the element grid;
     *        empty for an inactive container or one without its own or its root's reference
     *        particle. Collective.
     * @param margin Grows the bunch box on every side (m).
     */
    std::vector<std::shared_ptr<ElementBase>> candidateElements(
            const PartBunch_t& bunch, size_t ci, double margin = 0.0) const;

    /**
     * @brief Sort @p elements by the order in which the straight line from lab point @p point
     *        along lab vector @p direction passes their planes (ElementBase::hasPlanes()).
     *
     * With point and direction in the frame of the element (getCSTrafoLab2Element()), the line
     * passes the plane z = 0 at lambda = -z(point) / z(direction); smaller lambda comes first.
     * An element whose z(direction) is 0 comes last. Equal lambda keeps the order of the line
     * (ElementBase::getLineIndex()), then the given order. Fewer than two elements stay as
     * they are.
     */
    static void sortByPassing(
            std::vector<std::shared_ptr<ElementBase>>& elements, const Vector_t<double, 3>& point,
            const Vector_t<double, 3>& direction);

    /// @brief The frame of @p element, misalignment included, for the particles of @p pc.
    ParticleFrame elementFrame(
            const std::shared_ptr<ElementBase>& element, const ParticleContainer_t& pc) const;

    /// The elements, sorted by ELEMEDGE once placeElements() has run.
    ElementList elements_m;

    /// placeElements() has placed the elements; placing twice would apply the LINE start twice.
    bool placed_m;

    /// Element grid for lookups by position; empty until buildElementMapping().
    std::unique_ptr<const GeneralElementMapping> elementMapping_m;

    /// Some element requestsSelfField(); set by buildElementMapping().
    bool anyRequestsSelfField_m = false;

    /// Lab -> LINE start (LINE ORIGIN and ORIENTATION).
    CoordinateSystemTrafo coordTransformationTo_m;
};

inline void OpalBeamline::addElement(std::shared_ptr<ElementBase> elptr, PartBunch_t& bunch) {
    // Placement (both 6D-pose and ELEMEDGE) is resolved later, in one pass, by placeElements().
    elptr->initialise(&bunch);
    elptr->setLineIndex(elements_m.size() + 1);
    elements_m.push_back(std::move(elptr));
    placed_m = false;
    elementMapping_m.reset();
}

inline CoordinateSystemTrafo OpalBeamline::getCSTrafoLab2Local(
        const std::shared_ptr<ElementBase>& comp) {
    return comp->getCSTrafoGlobal2Local();
}

inline Vector_t<double, 3> OpalBeamline::transformToLocalCS(
        const std::shared_ptr<ElementBase>& comp, const Vector_t<double, 3>& r) {
    return getCSTrafoLab2Element(comp).transformTo(r);
}

inline Vector_t<double, 3> OpalBeamline::transformFromLocalCS(
        const std::shared_ptr<ElementBase>& comp, const Vector_t<double, 3>& r) {
    return getCSTrafoLab2Element(comp).transformFrom(r);
}

inline Vector_t<double, 3> OpalBeamline::rotateToLocalCS(
        const std::shared_ptr<ElementBase>& comp, const Vector_t<double, 3>& r) {
    return getCSTrafoLab2Element(comp).rotateTo(r);
}

inline Vector_t<double, 3> OpalBeamline::rotateFromLocalCS(
        const std::shared_ptr<ElementBase>& comp, const Vector_t<double, 3>& r) {
    return getCSTrafoLab2Element(comp).rotateFrom(r);
}

inline CoordinateSystemTrafo OpalBeamline::getCSTrafoLab2Element(
        const std::shared_ptr<ElementBase>& comp) {
    return comp->getMisalignment() * comp->getCSTrafoGlobal2Local();
}

inline CoordinateSystemTrafo OpalBeamline::getCSTrafoLab2Local() const {
    return coordTransformationTo_m;
}

inline CoordinateSystemTrafo OpalBeamline::getMisalignment(
        const std::shared_ptr<ElementBase>& comp) {
    return comp->getMisalignment();
}

inline CoordinateSystemTrafo OpalBeamline::getNominalEntryTransform(
        const std::shared_ptr<ElementBase>& comp) const {
    return comp->getGeometry().getEdgeToBegin() * getCSTrafoLab2Local(comp);
}

inline CoordinateSystemTrafo OpalBeamline::getNominalExitTransform(
        const std::shared_ptr<ElementBase>& comp) const {
    return comp->getGeometry().getEdgeToEnd() * getCSTrafoLab2Local(comp);
}

#endif  // OPAL_BEAMLINE_H
