//
// Copyright (c) 200x - 2021, Paul Scherrer Institut, Villigen PSI, Switzerland
// All rights reserved
//
// This file is part of OPAL.
//
// OPAL is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// You should have received a copy of the GNU General Public License
// along with OPAL. If not, see <https://www.gnu.org/licenses/>.
//
#ifndef OPALX_ElementBase_HH
#define OPALX_ElementBase_HH

#include "AbsBeamline/ElementRegions.h"
#include "Algorithms/CoordinateSystemTrafo.h"
#include "Algorithms/Quaternion.hpp"
#include "BeamlineGeometry/Geometry.h"
#include "OPALTypes.h"
#include "Physics/Physics.h"
#include "Structure/BoundingBox.h"
#include "Utilities/GeneralOpalException.h"
#include "VectorMath.h"

#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace opalx::run {
    struct OptionValues;
    struct RunContext;
}  // namespace opalx::run

namespace opalx::spacecharge {
    struct SelfFieldRequest;
}  // namespace opalx::spacecharge

namespace track_reference {
    struct State;
    struct Segment;
}  // namespace track_reference

class PartData;

/// Kind of a beam line element, as returned by ElementBase::getType().
enum class ElementType : unsigned short {
    ANY,
    BOX,
    COLLIMATOR,
    DRIFT,
    FIELDMAP,
    LASER,
    MARKER,
    MONITOR,
    MULTIPOLE,
    MULTIPOLET,
    RFCAVITY,
    TRAVELINGWAVE,
    SBEND,
    RBEND,
    SOLENOID,
    CONSTANTEFIELDCAVITY,
    CONSTANTFOCUSING,
    CYCLOTRONSECTOR,
    SINGLEGAP,
    SCALINGFFAMAGNET,
    BEAMBEAM
};

/// Oriented box: centre, orthonormal axes and half-extents along those axes [m].
struct SupportBox {
    /// Centre of the box [m].
    Vector_t<double, 3> centre;

    /// Orthonormal axes of the box.
    std::array<Vector_t<double, 3>, 3> axes;

    /// Half-extents along the three axes [m].
    Vector_t<double, 3> half;

    /// @brief Whether @p point lies in the box, enlarged by @p tolerance [m] on every side.
    bool contains(const Vector_t<double, 3>& point, double tolerance = 0.0) const {
        const Vector_t<double, 3> d = point - centre;
        for (unsigned i = 0; i < 3; ++i) {
            if (std::abs(dot(d, axes[i])) > half(i) + tolerance) return false;
        }
        return true;
    }
};

/// Frame in which an element callback needs the particle data.
enum class ElementFrame : unsigned char {
    None,  ///< The callback leaves the particles untouched; the tracker neither calls nor moves.
    Local  ///< Element-local coordinates, misalignment included.
};

/**
 * @brief Time of the current tracking step, passed to ElementBase::apply().
 *
 * Elements used to read these values from the bunch (RefPartBunch_m).
 */
struct StepTime {
    /// Bunch time at the start of the step [s].
    double t = 0.0;

    /// Time step [s].
    double dt = 0.0;

    /// Global step number.
    long long step = 0;

    /// Fraction of the step at which the fields are sampled: 1/2 for the Boris kick, the stage
    /// fraction c_i for a Runge-Kutta stage.
    double fieldFraction = 0.5;

    /// @brief Time at which the fields are sampled [s].
    double fieldTime() const { return t + fieldFraction * dt; }
};

/**
 * @brief What an element is told when OpalBeamline asks it for a self-field request
 *        (ElementBase::selfFieldRequest()).
 */
struct SelfFieldQuery {
    /// The step; t is the bunch time at the start of the step.
    StepTime time;

    /// Lab -> frame of the element, misalignment included: the map with which OpalBeamline puts
    /// a bunch into that frame (OpalBeamline::getCSTrafoLab2Element()).
    CoordinateSystemTrafo labToElement;
};

/**
 * @brief The straight segment of path the particles of a container took last, passed to
 *        ElementBase::applyPlanes().
 */
struct StraightPath {
    /// Time at the end of the step, the same for every particle [s].
    double stepEnd = 0.0;

    /// The part of the step that follows the segment, in units of each particle's own dt: 1/2
    /// for the half drift before the kick, 0 for the half drift after it and for an RK4 step.
    double remaining = 0.0;

    /// Length of the segment in units of each particle's own dt: 1/2 for a Boris half drift, 1
    /// for an RK4 step.
    double duration = 0.0;

    /// 0 if the particles' momentum is the one they really have at the start of the segment (the
    /// half drift before the kick: it is the momentum of the start of the step), 1 if at its end
    /// (the half drift after the kick, and RK4).
    double momentumAt = 0.0;

    /// Particle starting positions and momenta relative to current R.
    Kokkos::View<Vector_t<double, 3>*> startR, startP;

    /**
     * @brief Where particle @p i was (@p r0) and what momentum it had (@p p0) at the start of
     *        the segment.
     *
     * If startR and startP are filled, the answer is read from them. Otherwise the segment was a
     * drift: the particle moved in a straight line with the constant velocity v = c p / gamma
     * for the time duration * dt. So it started at r - v * duration * dt, with the same
     * momentum. gamma is sqrt(1 + p.p), because p is beta gamma.
     *
     * @param i Index of the particle.
     * @param r Position of the particle now, at the end of the segment [m].
     * @param p Momentum of the particle now [beta gamma].
     * @param dt Time step of the particle [s].
     * @param r0 Set to the position at the start of the segment [m].
     * @param p0 Set to the momentum at the start of the segment [beta gamma].
     */
    KOKKOS_INLINE_FUNCTION void start(
            size_t i, const Vector_t<double, 3>& r, const Vector_t<double, 3>& p, double dt,
            Vector_t<double, 3>& r0, Vector_t<double, 3>& p0) const {
        // RK4
        if (startR.is_allocated()) {
            r0 = startR(i);
            p0 = startP(i);
            return;
        }
        // Boris
        r0 = r - (Physics::c * duration * dt / Kokkos::sqrt(1.0 + dot(p))) * p;
        p0 = p;
    }

    /**
     * @brief Time at the fraction @p f of the segment for a particle with the time step @p dt [s].
     *
     * A particle emitted in this step at t_b has dt = stepEnd - t_b, so its first half drift
     * starts at its birth.
     */
    KOKKOS_INLINE_FUNCTION double timeAt(double f, double dt) const {
        return stepEnd - (remaining + (1.0 - f) * duration) * dt;
    }
};

/// How ParallelTracker uses an element of the tracked line.
enum class TrackedAs {
    FieldElement,  ///< Added to OpalBeamline: applies its field or aperture, or records.
    Ignored,       ///< Left out of tracking (MARKER).
    Unsupported    ///< Tracking it is an error (LASER).
};

/**
 * @class ElementBase
 * @brief Base class for all beam line elements.
 *
 * An element owns its identity (name, type), its placement (global-to-local coordinate
 * transform, ELEMEDGE position, misalignment), its transverse aperture, and its field model
 * (apply(pc), called by the tracker every time step for the bunch, applyOnHost() for one point,
 * and getFieldExtent(), the field-support interval used for element selection). All geometric
 * state (lengths, bend angle, pole-face rotations, edge transforms) lives in the element's
 * Geometry, accessed through getGeometry().
 */
class ElementBase : public std::enable_shared_from_this<ElementBase> {
public:
    /// @brief Constructor with the element name @p name.
    explicit ElementBase(const std::string& name);

    /// @brief Default constructor.
    ElementBase();

    /// @brief Copy constructor.
    ElementBase(const ElementBase&);

    /// @brief Destructor.
    virtual ~ElementBase();

    /// @brief The element name.
    virtual const std::string& getName() const;

    /// @brief Set the element name to @p name.
    virtual void setName(const std::string& name);

    /// @brief The element type; ElementType::ANY unless a concrete element overrides it.
    virtual ElementType getType() const;

    /// @brief The element type as a string.
    std::string getTypeString() const;

    /// @brief The string for the element type @p type.
    static std::string getTypeString(ElementType type);

    /// @brief The element's body geometry: lengths, bend, pole faces and edge transforms.
    Geometry& getGeometry();
    const Geometry& getGeometry() const;

    /// @brief Whether the element's field applies at @p r, a position in the local frame [m]:
    ///        getRegions().inFieldRegion(r).
    virtual bool isInside(const Vector_t<double, 3>& r) const;

    /**
     * @brief Transverse limit of the element's field, if its field formula has one: outside it
     *        the element adds no field.
     * @return Range in the local frame (arc coordinates for a sector bend); empty if unlimited.
     */
    virtual std::optional<ApertureShape> getFieldRange() const;

    /**
     * @brief Transverse range of the element's field map, if it has one with a transverse extent.
     * @return Range in the local frame; empty without a field map or for an on-axis (1D) map.
     */
    virtual std::optional<ApertureShape> getFieldMapRange() const;

    /**
     * @brief Where the element applies its field and where it deletes particles.
     *
     * Field window: getFieldExtent(). Body window: [startZ, startZ + L), from 0 in the arc
     * coordinates of a sector bend. Reach: getReach(), else defaultElementReach, across both
     * axes. buildTracking() sets OPTION ELEMENTMAPPINGREACH on every tracked element without
     * REACH.
     *
     * Aperture, in this order:
     * - the APERTURE (values of 1e5 m or more count as none); particles outside it are lost;
     * - getFieldMapRange(); nothing is lost;
     * - getFieldRange(); nothing is lost;
     * - the reach box; nothing is lost.
     *
     * So only an APERTURE deletes particles.
     */
    ElementRegions getRegions() const;

    /// @brief Check that the APERTURE lies inside the reach. Throws an OpalException naming the
    ///        element if it is wider than the reach.
    void checkRegions() const;

    /// @brief The bounding box in lab coordinates.
    virtual BoundingBox getBoundingBoxInLabCoords() const;

    /**
     * @brief Local bounding box of the region where this element is taken to act.
     *
     * Each transverse half-width is max(aperture, @p reach), where an aperture of 1e5 m or
     * more counts as none, and z joins getFieldExtent() with the body [startZ, startZ + L].
     * A field map without APERTURE is its map instead: getFieldMapRange() across and
     * getFieldExtent() along z. Overrides add their own support where it differs (the
     * HAPERT/VAPERT limit of the MULTIPOLET field, the cavity WIDTH and HEIGHT). The box
     * contains getRegions(): the field region and the loss region. A sector-bend geometry uses
     * the arc chart of GeometryHelper::toBendArcCoords(). Valid after placement and
     * initialise().
     * @param reach Minimum transverse half-width [m]: the element's REACH or the global default.
     * @return Box [m] in the local frame used by isInside() and apply().
     */
    virtual BoundingBox getLocalSupportBox(double reach) const;

    /**
     * @brief The same region as getLocalSupportBox() as one or more oriented boxes.
     *
     * GeneralElementMapping activates the element for a bunch whose box intersects one of
     * them. SBEND and a curved MULTIPOLET split their arc into chord-aligned segments, so a
     * straight line along the entrance tangent stays outside; SCALINGFFAMAGNET covers its
     * annular sector the same way. Every other element returns getLocalSupportBox().
     * @param reach Minimum transverse half-width [m], as for getLocalSupportBox().
     * @return Boxes [m] in the local frame used by isInside() and apply().
     */
    virtual std::vector<SupportBox> getLocalSupportBoxes(double reach) const;

    /// @brief Set the reach to @p reach [m]: the element's REACH, or OPTION ELEMENTMAPPINGREACH.
    void setReach(double reach);

    /// @brief The reach [m]; empty if setReach() was not called.
    std::optional<double> getReach() const;

    /// @brief Set the lab -> element entrance frame trafo to @p trafo.
    void setCSTrafoGlobal2Local(const CoordinateSystemTrafo& trafo);

    /// @brief The lab -> element entrance frame trafo.
    CoordinateSystemTrafo getCSTrafoGlobal2Local() const;

    /// @brief Set the misalignment to @p cst.
    void setMisalignment(const CoordinateSystemTrafo& cst);

    /// @brief The misalignment.
    CoordinateSystemTrafo getMisalignment() const;

    /// @brief Lock the position so the global -> local transform cannot change.
    void fixPosition();

    /// @brief Whether the position is locked.
    bool isPositioned() const;

    /// @brief Set the rotation about the z axis in the bend frame to @p rotation.
    void setRotationAboutZ(double rotation);

    /// @brief The rotation about the z axis in the bend frame.
    double getRotationAboutZ() const;

    /// @brief Set the ELEMEDGE position of the element to @p elemedge.
    void setElementPosition(double elemedge);

    /// @brief The ELEMEDGE position of the element; throws if it was not set.
    double getElementPosition() const;

    /// @brief Whether ELEMEDGE has been set.
    bool isElementPositionSet() const;

    /// @brief Path length this element adds to the reference path when placing the elements
    ///        after it by ELEMEDGE. Default: the arc length of its geometry.
    virtual double getPlacementPathLength() const { return getGeometry().getArcLength(); }

    /// @brief Position in the tracked line, counted from 1; 0 outside a tracked line.
    std::size_t getLineIndex() const { return lineIndex_m; }

    /// @brief Set the position in the tracked line to @p index; called by OpalBeamline.
    void setLineIndex(std::size_t index) { lineIndex_m = index; }

    /// @brief How ParallelTracker uses this element; most elements are field elements.
    virtual TrackedAs trackedAs() const { return TrackedAs::FieldElement; }

    /// @brief Set the aperture shape @p type and its half-widths in x and y @p args [m].
    void setAperture(const ApertureType& type, const std::vector<double>& args);

    /// @brief The aperture shape and its half-widths in x and y [m].
    std::pair<ApertureType, std::vector<double>> getAperture() const;

    /**
     * @brief Apply the element to all particles.
     *
     * The element's field has one formula. apply(pc) adds it to every particle of the bunch in a
     * kernel (called by OpalBeamline::applyExternalFields()); applyOnHost() adds it at one point
     * (called by OpalBeamline::applyOnHost()). Both call the same inline formula.
     *
     * @param pc   The particles, in the frame fieldFrame() requests.
     * @param time Bunch time, time step and step number of the current step. A field is
     *             evaluated at time.fieldTime().
     */
    virtual void apply(const std::shared_ptr<ParticleContainer_t>& pc, const StepTime& time);

    /**
     * @brief Frame that apply(pc) needs; the tracker moves the particles there before the call.
     *
     * Only FramelessElement returns ElementFrame::None; the tracker then skips both the call and
     * the transform. The default keeps a new element correct.
     */
    virtual ElementFrame fieldFrame() const { return ElementFrame::Local; }

    /**
     * @brief Add the element's field at one point to E and B. Host only; not callable in a kernel.
     *
     * Same formula, transverse limits, errors and time dependence as apply(pc). Adds nothing
     * outside the field region. Whether the point is lost is not decided here: callers use
     * getRegions().inLossRegion(), the test of markOutsideAperture().
     *
     * @param R Position [m] in the element's local frame, misalignment included.
     * @param t Time at which the field is evaluated [s].
     * @param E Electric field [V/m], added to.
     * @param B Magnetic field [T], added to.
     * @note The default adds nothing: the element has no field.
     */
    virtual void applyOnHost(
            const Vector_t<double, 3>& R, double t, Vector_t<double, 3>& E, Vector_t<double, 3>& B);

    /**
     * @brief Mark local particles inside the element's longitudinal window but outside its
     *        transverse aperture in pc->InvalidMask.
     *
     * Called by OpalBeamline::applyElementApertures. The kernel reads the element-local
     * position through @p toLocal; the stored particles do not change frame. ORs into
     * InvalidMask and never clears existing marks; the tracker's end-of-step deletion flushes
     * all marks. A particle is marked where getRegions().inLossRegion() holds: inside the body
     * window and the reach, outside the aperture. No-op when getFlagDeleteOnTransverseExit() is
     * false.
     *
     * @param toLocal Transform from the particles' current frame to the element-local frame.
     * @return Local number of newly marked particles.
     */
    virtual size_t markOutsideAperture(
            const std::shared_ptr<ParticleContainer_t>& pc, const RigidTransform& toLocal);

    /**
     * @brief Whether the element acts when a particle passes a plane; OpalBeamline calls
     *        applyPlanes() and applyPlanesOnHost() only then.
     *
     * The plane is z = 0 of the element's own frame, and a particle passes it toward +z, from
     * z < 0 to z >= 0 (passedFraction()). OpalBeamline calls the elements in the order in which
     * the reference particle passes their planes.
     */
    virtual bool hasPlanes() const { return false; }

    /**
     * @brief Act on the particles of @p pc that passed a plane of this element on @p path.
     *
     * Called by OpalBeamline::applyPlanes() only if hasPlanes(). The element may record these
     * particles, may change their R and P, and may mark them as lost in pc->InvalidMask. The
     * default does nothing. The Boris schemes call it after each half drift, once the external
     * fields are added: pc->E and pc->B then hold the fields at the particles in the middle of
     * the step. RK4 calls it once after the step.
     * @param toLocal Transform from the frame of the particles of @p pc to the element's frame,
     *        for positions and momenta (as in markOutsideAperture()).
     * @return The local number of particles it newly marked as lost (as in
     *         markOutsideAperture()).
     */
    virtual size_t applyPlanes(
            const std::shared_ptr<ParticleContainer_t>& pc, const RigidTransform& toLocal,
            const StraightPath& path);

    /**
     * @brief Act on one particle, on the host, on the straight segment of path @p segment it
     *        took to @p end, both in the element's own frame (positions in m, momenta in beta
     *        gamma).
     *
     * The element may record, only if @p record, and may change @p end. What it does to @p end
     * must not depend on @p record. The default does nothing.
     * @param particle Mass and charge of the particle.
     * @return Whether it changed @p end.
     */
    virtual bool applyPlanesOnHost(
            const PartData& particle, const track_reference::Segment& segment,
            track_reference::State& end, bool record);

    /**
     * @brief Whether the element may add to the space-charge solve of a step through
     *        selfFieldRequest(). OpalBeamline decides once, when it builds the element grid,
     *        whether it asks at all; a line without such an element pays nothing per step.
     */
    virtual bool requestsSelfField() const { return false; }

    /**
     * @brief What this element adds to the space-charge solve of the step @p query describes.
     *
     * Called only if requestsSelfField(), by OpalBeamline::selfFieldRequest() in a step in which
     * the first particle container, the source, is near the element by the rule that selects
     * the elements of apply(). Called on every rank with the same @p query; the request must be
     * the same on every rank. Lab positions and directions of the request are
     * @p query.labToElement.transformFrom() and rotateFrom() of the element's own.
     * @return std::nullopt (the default): nothing in this step.
     */
    virtual std::optional<opalx::spacecharge::SelfFieldRequest> selfFieldRequest(
            const SelfFieldQuery& query);

    /// @brief Design energy of elements such as RF cavities and bends; -1 if the element has none.
    virtual double getDesignEnergy() const;

    /// @brief Set the design energy to @p energy; elements without one ignore it.
    virtual void setDesignEnergy(const double& energy, bool changeable = true);

    /**
     * @brief Take the OPTION values and the run context of the RUN that tracks this element.
     * @note buildBeamline() calls it for every element before initialise(). Elements that read
     *       run values in initialise() or later override it; the default ignores them.
     */
    virtual void setRunValues(
            const opalx::run::OptionValues& /*options*/,
            const opalx::run::RunContext& /*context*/) {}

    /// @brief Prepare the element for tracking @p bunch: field maps, output files. Sets online_m
    ///        where it is read.
    virtual void initialise(PartBunch_t* bunch) = 0;

    /// @brief Release what initialise() prepared and write the element output (for example loss
    ///        data); clears online_m.
    virtual void goOffline();

    /**
     * @brief Return the field-support extent of the element.
     *
     * This is the longitudinal interval
     * \f$[z_\mathrm{field}^{\mathrm{begin}}, z_\mathrm{field}^{\mathrm{end}}]\f$
     * on which the external field model is evaluated in the element-local chart. It may extend
     * past the body interval [0, L] of the geometry, for example when fringe fields extend
     * beyond the hardware body or when a field map occupies only part of the body.
     * @param zBegin Set to the start of the interval [m].
     * @param zEnd Set to the end of the interval [m].
     */
    virtual void getFieldExtent(double& zBegin, double& zEnd) const = 0;

    /// @brief Fewest time steps the reference particle must take within getFieldExtent();
    ///        BunchReference reports an error if the time step is longer.
    virtual int getRequiredNumberOfTimeSteps() const;

    /// @brief Set OUTFN, the name of the element's output file, to @p fn.
    void setOutputFN(std::string fn);

    /// @brief The output file name, without extension; see outputFileName().
    std::string getOutputFN() const;

    /// @brief The output file name, without extension, of element @p name with OUTFN
    ///        @p outputFN: the element name if OUTFN is empty.
    static std::string outputFileName(const std::string& name, const std::string& outputFN);

    /// @brief Set DELETEONTRANSVERSEEXIT to @p flag: whether markOutsideAperture() marks
    ///        particles.
    void setFlagDeleteOnTransverseExit(bool flag = true);

    /// @brief Whether markOutsideAperture() marks particles (DELETEONTRANSVERSEEXIT).
    bool getFlagDeleteOnTransverseExit() const;

protected:
    /// @brief The fraction of the straight segment from @p a to @p b (element frame, m) at which
    ///        it passes the plane z = 0 forward, from a_z < 0 to b_z >= 0; -1 if it does not.
    KOKKOS_INLINE_FUNCTION static double passedFraction(
            const Vector_t<double, 3>& a, const Vector_t<double, 3>& b) {
        return a(2) < 0.0 && b(2) >= 0.0 ? -a(2) / (b(2) - a(2)) : -1.0;
    }

    /// @brief Transverse half-widths max(aperture, @p reach) [m]; an aperture of 1e5 m or more
    ///        counts as none.
    std::pair<double, double> getSupportHalfWidths(double reach) const;

    /// @brief Whether an APERTURE was given: a half-width below 1e5 m.
    bool hasApertureSet() const;

    /**
     * @brief Box enclosing a band around a sector arc in the chart of toBendArcCoords().
     *
     * The band is |x| <= halfX, |y| <= halfY in arc coordinates for arc length s in
     * [sBegin, sEnd]: straight along the entrance tangent for s < 0, curved with
     * @p curvature on [0, bodyLength], and straight along the exit tangent beyond.
     */
    static BoundingBox getArcSupportBox(
            double curvature, double bodyLength, double sBegin, double sEnd, double halfX,
            double halfY);

    /// @brief The band of getArcSupportBox() as oriented boxes: one box for each straight part
    ///        before and after the body, and the body as getAnnularSupportBoxes().
    static std::vector<SupportBox> getArcSupportBoxes(
            double curvature, double bodyLength, double sBegin, double sEnd, double halfX,
            double halfY);

    /**
     * @brief Oriented boxes that together contain a band around a circle.
     *
     * The circle has the signed @p curvature h and passes through the origin with tangent +z,
     * as in GeometryHelper::toBendArcCoords(). The band is xLow <= x <= xHigh, |y| <= halfY in
     * those arc coordinates, for arc length s in [sFirst, sLast]; s may be negative or beyond
     * any body length. The band is cut into segments of at most 0.1 rad (at most 256), one box
     * per segment.
     * @param curvature Signed curvature h [1/m], not zero.
     * @param sFirst Start of the band in arc length [m].
     * @param sLast End of the band in arc length [m].
     * @param xLow Lowest radial offset from the circle [m].
     * @param xHigh Highest radial offset from the circle [m].
     * @param halfY Vertical half-width [m].
     * @return The boxes, in order of increasing s; none if sLast <= sFirst.
     */
    static std::vector<SupportBox> getAnnularSupportBoxes(
            double curvature, double sFirst, double sLast, double xLow, double xHigh, double halfY);

    /// @brief The axis-aligned box @p box as a SupportBox.
    static SupportBox toSupportBox(const BoundingBox& box);

    /// @brief Store the mass and charge of the first beam of @p bunch (a charge of zero keeps 1).
    void takeDesignParticle(const PartBunch_t* bunch);

    /// Transform from the lab frame to the element's entrance frame.
    CoordinateSystemTrafo csTrafoGlobal2Local_m;

    /// Misalignment of the element.
    CoordinateSystemTrafo misalignment_m;

    /// Rotation about the z axis in the bend frame.
    double rotationZAxis_m;

    /// Aperture shape and its half-widths in x and y [m]; 1e5 m or more counts as none.
    std::pair<ApertureType, std::vector<double>> aperture_m;

    /// Aperture of an element without APERTURE: 1e6 m in x and y.
    static const std::vector<double> defaultAperture_m;

    /// The reference bunch (not owned). Only Monitor still reads it, to save the bunch when the
    /// reference particle crosses a TEMPORAL monitor.
    PartBunch_t* RefPartBunch_m;

    /// Set by initialise() where it is read, cleared by goOffline().
    bool online_m;

    /// Rest mass of the first beam [eV], stored by takeDesignParticle().
    double designMass_m = 0.0;

    /// Charge of the first beam [elementary charges]; stays 1 for an element without a bunch.
    double designCharge_m = 1.0;

private:
    ElementBase& operator=(const ElementBase&) = delete;

    /// The element's name.
    std::string elementID;

    /// Name of each ElementType, returned by getTypeString().
    static const std::map<ElementType, std::string> elementTypeToString_s;

    /// Lengths, bend, pole faces and edge transforms of the body.
    Geometry geometry_m;

    /// Set by fixPosition(): setCSTrafoGlobal2Local() then does nothing.
    bool positionIsFixed;

    /// ELEMEDGE: path length at the element entrance [m].
    double elementPosition_m;

    /// Whether ELEMEDGE was set.
    bool elemedgeSet_m;

    /// OUTFN, the name of the output file.
    std::string outputfn_m;

    /// DELETEONTRANSVERSEEXIT.
    bool deleteOnTransverseExit_m = true;

    /// REACH or OPTION ELEMENTMAPPINGREACH [m]; empty until setReach().
    std::optional<double> reach_m;

    /// Position in the tracked line, counted from 1 by OpalBeamline; 0 if not in a line.
    std::size_t lineIndex_m = 0;
};

/**
 * @brief Element without a bunch field: apply(pc) stays the no-op, so the tracker skips the call
 *        and the transform.
 */
class FramelessElement : public ElementBase {
public:
    using ElementBase::ElementBase;
    ElementFrame fieldFrame() const final { return ElementFrame::None; }
    void apply(const std::shared_ptr<ParticleContainer_t>&, const StepTime&) final {}
};

/**
 * @brief Orders elements by their position in the tracked line.
 *
 * Loops over the elements at one point sum their fields; with this order the sum is the same in
 * every run. Ordering by address made the last digits of the results change from run to run.
 * Elements outside a tracked line (index 0) fall back to their addresses.
 */
struct ByLinePosition {
    bool operator()(
            const std::shared_ptr<ElementBase>& a, const std::shared_ptr<ElementBase>& b) const {
        // A null pointer sorts first, by address like before.
        if (a && b && a->getLineIndex() != b->getLineIndex())
            return a->getLineIndex() < b->getLineIndex();
        return std::less<std::shared_ptr<ElementBase>>()(a, b);
    }
};

/// A set of elements in line order; see ByLinePosition.
using ElementSet = std::set<std::shared_ptr<ElementBase>, ByLinePosition>;

inline std::string ElementBase::getTypeString() const { return getTypeString(getType()); }

inline Geometry& ElementBase::getGeometry() { return geometry_m; }

inline const Geometry& ElementBase::getGeometry() const { return geometry_m; }

inline bool ElementBase::isInside(const Vector_t<double, 3>& r) const {
    return getRegions().inFieldRegion(r);
}

inline void ElementBase::setReach(double reach) { reach_m = reach; }

inline std::optional<double> ElementBase::getReach() const { return reach_m; }

inline void ElementBase::setCSTrafoGlobal2Local(const CoordinateSystemTrafo& trafo) {
    if (positionIsFixed) return;
    csTrafoGlobal2Local_m = trafo;
}

inline CoordinateSystemTrafo ElementBase::getCSTrafoGlobal2Local() const {
    return csTrafoGlobal2Local_m;
}

inline void ElementBase::setMisalignment(const CoordinateSystemTrafo& cst) { misalignment_m = cst; }

inline CoordinateSystemTrafo ElementBase::getMisalignment() const { return misalignment_m; }

inline void ElementBase::fixPosition() { positionIsFixed = true; }

inline bool ElementBase::isPositioned() const { return positionIsFixed; }

inline void ElementBase::setRotationAboutZ(double rotation) { rotationZAxis_m = rotation; }

inline double ElementBase::getRotationAboutZ() const { return rotationZAxis_m; }

inline void ElementBase::setElementPosition(double elemedge) {
    elementPosition_m = elemedge;
    elemedgeSet_m     = true;
}

inline double ElementBase::getElementPosition() const {
    if (elemedgeSet_m) return elementPosition_m;
    throw GeneralOpalException(
            "ElementBase::getElementPosition()",
            std::string("ELEMEDGE for \"") + getName() + "\" not set");
}

inline bool ElementBase::isElementPositionSet() const { return elemedgeSet_m; }

inline void ElementBase::setAperture(const ApertureType& type, const std::vector<double>& args) {
    aperture_m.first  = type;
    aperture_m.second = args;
}

inline std::pair<ApertureType, std::vector<double>> ElementBase::getAperture() const {
    return aperture_m;
}

inline double ElementBase::getDesignEnergy() const { return -1.0; }

inline void ElementBase::setDesignEnergy(const double& /*energy*/, bool /*changeable*/) {}

inline int ElementBase::getRequiredNumberOfTimeSteps() const { return 10; }

inline void ElementBase::setFlagDeleteOnTransverseExit(bool flag) {
    deleteOnTransverseExit_m = flag;
}

inline bool ElementBase::getFlagDeleteOnTransverseExit() const { return deleteOnTransverseExit_m; }

#endif  // OPALX_ElementBase_HH
