//
// Class BunchReference
//   The reference particles of the containers of a bunch: their start, the reference pass of the
//   primary beam and their advance in each step.
//
#ifndef OPALX_BUNCH_REFERENCE_H
#define OPALX_BUNCH_REFERENCE_H

#include "AbsBeamline/ElementBase.h"
#include "Algorithms/ClosedOrbitFinder.h"
#include "Algorithms/MatchedBeam.h"
#include "OPALTypes.h"
#include "Steppers/TrackReferenceStep.h"
#include "Utility/IpplTimings.h"

#include <functional>
#include <optional>
#include <vector>

class EmittingSamplers;
class Inform;
class NumericalIntegrator;
class OpalBeamline;
class PartData;
class StepSizeConfig;

namespace track_reference {
    /**
     * @brief The field callback of a reference step in the elements of @p beamline at a lab
     *        position (OpalBeamline::applyOnHost()). It has no side effects.
     */
    FieldEvaluator beamlineFields(OpalBeamline& beamline);

    /**
     * @brief The plane callback of a reference step: lets the elements of @p beamline with
     *        planes act on each straight segment (OpalBeamline::applyPlanesOnHost()).
     * @param particle Mass and charge of the particle, handed to the elements; the callback
     *        keeps a copy.
     * @param record Let the elements record (committed steps only); what they do to the state
     *        does not depend on it.
     */
    PlaneEvaluator beamlinePlanes(OpalBeamline& beamline, const PartData& particle, bool record);
}  // namespace track_reference

namespace closed_orbit {
    /// One turn of a particle in the closed orbit search; defined in BunchReference.cpp.
    struct ParticleTurn;
    /// The self field of the matched beam in every step of a turn; defined in BunchReference.cpp.
    struct SelfField;
}  // namespace closed_orbit

/**
 * @brief The reference particles of the containers of a bunch.
 *
 * Every container that is not a decay daughter has a reference particle: a lab-frame position
 * and momentum, a path length and the reference-to-lab transform of its particles, all stored in
 * the container. A decay daughter container copies those of its root. This class sets them for a
 * fresh run, moves them to the start position, traces the primary reference once through the
 * lattice and advances them in every step with the single-particle step of the integration
 * scheme, so that a particle on the reference stays on it.
 *
 * Borrows the bunch, the beamline and the scheme of the tracker; owns whether a reference
 * particle hit an element.
 */
class BunchReference {
public:
    /**
     * @param scheme Its NumericalIntegrator::advanceReference() advances the references.
     * @param beamReferenceMomenta Per container, the reference momentum [beta*gamma] set on BEAM;
     *        an empty entry uses the bunch mean.
     * @param autoPhase Value of OPTION AUTOPHASE.
     * @param closedLine The tracked line is a RING: setLaunchPlanes() makes the planes through
     *        which the references count their turns.
     */
    BunchReference(
            PartBunch_t& bunch, OpalBeamline& beamline, const NumericalIntegrator& scheme,
            std::vector<std::optional<Vector_t<double, 3>>> beamReferenceMomenta, int autoPhase,
            bool closedLine = false);

    /**
     * @brief Set the lab-frame pose of each beam's reference particle and its reference-to-lab
     *        transform for a fresh run; decay daughter containers are skipped. Collective.
     *
     * Position and momentum come from the bunch mean, else from the emission offsets (R0, P0)
     * of the sampler, else from the design pose; PC, ENERGY or GAMMA on BEAM sets the momentum.
     * @param emittingSamplers The samplers that emit during tracking, for the emission offsets.
     */
    void setInitialPoses(const EmittingSamplers& emittingSamplers);

    /**
     * @brief Integrate the references in time from t = 0 until the primary reaches path length
     *        @p sStart, autophasing the cavities on the way; the last step is fractional.
     * @param stepSizes Tracking schedule; the search walks a copy of it from its first segment.
     * @param selectTimeStep Sets the bunch time step for the DT of a segment; the search calls it
     *        when it enters a segment.
     * @return False if the primary is already at or past @p sStart and nothing moved.
     */
    bool findStartPositions(
            double sStart, const StepSizeConfig& stepSizes,
            const std::function<void(double)>& selectTimeStep);

    /**
     * @brief On a closed line, set the launch plane of each container that is not a decay
     *        daughter: through its reference position, normal to its reference momentum. From
     *        then on advance() counts each forward pass of the reference through the plane
     *        (ParticleContainer::incrementTurns()). On an open line there are no planes.
     * @note Call after the start search (findStartPositions()). The reference is assumed to be
     *       the same on all ranks, as for the ZSTOP plane.
     */
    void setLaunchPlanes();

    /**
     * @brief Trace the reference particle of the primary beam once through the lattice before
     *        tracking, on a copy of its state. Collective.
     *
     * The primary beam is the first container with a reference that is not a decay daughter
     * container. The pass takes steps of @p minTimeStep with the reference step of the scheme,
     * the one advance() takes, but without monitor records. It first steps back by the length
     * of the bunch tail (minus the smallest lab z of all particles, if positive), but not before
     * path length 0, then forward. In each step it selects the elements at the point half a
     * drift ahead (OpalBeamline::getElements()) and
     * - when that set changes in a forward step, checks that the DT of the current segment
     *   resolves each element (ElementBase::getRequiredNumberOfTimeSteps()) and, unless
     *   AUTOPHASE is 0, autophases each RFCAVITY and TRAVELINGWAVE the reference reaches for the
     *   first time,
     * - checks that no element would delete the reference at that point
     *   (GeneralElementMapping::checkReferencePoint()).
     *
     * The pass ends when the reference hits an element, after the steps of the schedule at the
     * finest DT (StepSizeConfig::getNumStepsFinestResolution()), or when the reference is
     * outside every element and either has left the lab box of all elements and moves away
     * from it, or is twice the bunch tail past the last ZSTOP. On a closed line it also ends at
     * the first return of the reference through its launch plane (setLaunchPlanes()) and logs
     * how far from its start it came back.
     *
     * The stored reference position, momentum, path length and turn count and hitElement() do
     * not change.
     * @param stepSizes Tracking schedule: DT, ZSTOP and MAXSTEPS per segment.
     * @param minTimeStep Time step of the pass (s), the smallest DT of @p stepSizes.
     * @throws OpalException If @p minTimeStep is not positive, if the DT of a segment does not
     *         resolve an element or if an element would delete the reference.
     */
    void referencePass(const StepSizeConfig& stepSizes, double minTimeStep);

    /**
     * @brief On a RING, move each beam with its reference particle onto the closed orbit
     *        through its launch plane (setLaunchPlanes()), at the momentum of the reference, and
     *        find the transfer matrices and optics along it. Every rank computes the same.
     *
     * One turn: the particle takes the reference step of the scheme with the bunch time step,
     * all fields at the bunch time, elements with planes not called. A step over a hard field
     * edge (ElementBase::hasHardEdges()) is divided at the edge; tracking does not do that, so
     * with hard edges its orbit and tunes agree with the search only as DT gets small. The turn
     * ends where the particle passes the launch plane forward again; the last step is shortened
     * to end within 1e-12 m of the plane (closed_orbit::findPlaneCrossing()). Coordinates on the
     * plane: x along the x axis of the LINE made normal to the plane, y along the normal crossed
     * with x, and a, b the momenta along x, y over the reference momentum.
     *
     * Steps, for each container except decay daughters (copyFollowers() copies those):
     *  1. closed_orbit::findFixedPoint() finds the closed orbit, starting at the reference.
     *  2. The closed orbit and 10 particles 1e-6 off it in x, a, y, b and delta = dp/p take one
     *     more turn. Each records where it passes an element entrance plane forward, in the
     *     frame of the element with misalignment.
     *  3. Central differences give the matrix to each plane, closed_orbit::computeOptics() the
     *     optics.
     *  4. The whole beam moves rigidly, in one change of its reference-to-lab transform: onto
     *     the closed orbit, turned by the smallest rotation from the reference momentum to the
     *     closed orbit momentum. The reference takes the closed orbit position and momentum;
     *     path length, time and turn count stay.
     *  5. The launch plane keeps its normal and moves within itself to the closed orbit point,
     *     so the reference starts exactly on it.
     *  6. The closed orbit is logged.
     *  7. With an entry in @p matches (BEAM MATCH), the particles get the sizes that repeat after
     *     each turn (matched_beam::matchParticles()). With a current, steps 2 and 3 are repeated
     *     with the self field of a KV beam of these sizes (opalx::spacecharge::kvGradient()),
     *     until the sizes that repeat and the sizes the field is from agree to
     *     matched_beam::sizeTolerance. The returned matrices and optics are then those with the
     *     self field. It is 0 on the closed orbit, which does not change.
     * @param stepSizes A particle that does not return in
     *        StepSizeConfig::getNumStepsFinestResolution() steps fails.
     * @param matches Per container, what its BEAM MATCH asks for; may be shorter.
     * @return Per container, its closed orbit, rows and optics; empty for a decay daughter.
     * @throws OpalException On an open line, if the bunch time step is not positive, if a
     *         particle hits an element, does not return, or changes its momentum by more than
     *         1e-6 relative in one turn, if closed_orbit::findFixedPoint() fails, or if a particle
     *         1e-6 off the closed orbit passes the entrance planes differently from it. With a
     *         match also if no beam is matched to the ring (matched_beam::periodicCovariance())
     *         or if the particles have no spread in x, px, y or py; with a current also if the
     *         ring couples x and y, if the self field moves a tune onto an integer or half
     *         integer, or if the sizes do not agree after matched_beam::maxRounds rounds.
     */
    std::vector<std::optional<closed_orbit::Result>> findClosedOrbits(
            const StepSizeConfig& stepSizes,
            const std::vector<std::optional<matched_beam::Request>>& matches = {});

    /**
     * @brief Advance the reference particles of the tracked containers over the bunch time step
     *        and move their reference-to-lab transforms onto them; decay daughter containers
     *        take their root's frame change. The references move only once the bunch time is
     *        positive.
     */
    void advance();

    /**
     * @brief The time step of the next step, shortened so that the step that completes the last
     *        turn ends with the primary reference on its launch plane.
     *
     * Returns @p dt at once unless @p turns is set, container 0 has a launch plane, @p dt > 0 and
     * the reference of container 0 has made @p turns - 1 turns. Otherwise, if the next step of
     * @p dt would pass the plane forward and end more than 1e-12 m ahead of it, the step is
     * halved up to 64 times on trial steps of the reference (the same arguments advance() will
     * use, so the real step repeats the last trial exactly) until it ends between 0 and 1e-12 m
     * ahead of the plane. The trials change nothing: no monitor records, no autophase, and a
     * hit of an element is ignored. Collective in that case: one minimum over the ranks, so all
     * ranks return the same step.
     * @param dt The time step the next step would take (s).
     * @param turns The TURNS of the first beam, if it has any.
     * @return The time step to take (s), at most @p dt.
     */
    [[nodiscard]] double stepToLaunchPlane(
            double dt, std::optional<unsigned long long> turns) const;

    /**
     * @brief The time step of the next step, shortened so that the step in which the kinetic
     *        energy of the primary reference reaches @p kineticEnergy ends just after it does.
     *
     * Returns @p dt at once without @p kineticEnergy, if @p dt is not > 0, or if the reference
     * of container 0 does not move in this step. Otherwise it takes a trial step of @p dt
     * (trialStep()). If the kinetic energy after it is still below @p kineticEnergy, it returns
     * @p dt. If not, it halves the bracket between a step length after which the energy is
     * below the value and one after which it is at or above it, until the bracket is shorter than
     * the time light needs for 1e-12 m, the middle equals one end, or after 64 halvings, and
     * returns the upper end. An element that changes the momentum at a plane makes the energy
     * jump there, so the step then ends just behind the plane. Collective: one minimum over the
     * ranks, so all ranks return the same step.
     * @param dt The time step the next step would take (s).
     * @param kineticEnergy The EKINSTOP of the first beam (eV), if it has one.
     * @return The time step to take (s), at most @p dt.
     * @throws OpalException If the kinetic energy of the reference is already at or above
     *         @p kineticEnergy before the step.
     */
    [[nodiscard]] double stepToKineticEnergy(double dt, std::optional<double> kineticEnergy) const;

    /**
     * @brief Copy each decay daughter container's root reference particle, frame and path
     *   length into it, without moving particles.
     * @note Used after the reference particles are set up; during tracking the daughter
     *   containers follow their root in advance().
     */
    void copyFollowers();

    /// Whether a reference particle hit an element in advance() on this rank; not reduced over
    /// the ranks.
    [[nodiscard]] bool hitElement() const { return hitElement_m; }

private:
    /// The reference particle in the reference pass; defined in BunchReference.cpp.
    struct ReferenceParticle;
    /// What the reference pass keeps from step to step; defined in BunchReference.cpp.
    struct ReferencePass;
    /// findClosedOrbits() for container @p container, whose launch plane is @p plane.
    closed_orbit::Result findClosedOrbit(
            size_t container, const track_reference::LaunchPlane& plane, double dt,
            unsigned long long stepLimit, const std::optional<matched_beam::Request>& request);

    /**
     * @brief Give the particles of @p pc, already moved onto the closed orbit, the matched sizes.
     * @param xAxis, yAxis The axes of the launch plane.
     * @param periodic matched_beam::periodicCovariance() along these axes.
     * @param d The dispersion of (x, a, y, b) along these axes.
     */
    void setMatchedSizes(
            ParticleContainer_t& pc, const Vector_t<double, 3>& xAxis,
            const Vector_t<double, 3>& yAxis, const closed_orbit::Matrix4& periodic,
            const closed_orbit::Vector4& d) const;

    /**
     * @brief One turn of a particle of @p particle from @p start on @p plane, in steps of @p dt
     *        with the fields at @p startTime and without the elements with planes, until it
     *        passes @p plane forward again, landed within 1e-12 m of it.
     * @param recordPasses Record each forward pass through the entrance plane z = 0 of an
     *        element, except one within 1e-9 m of the start or the end of the turn, which is
     *        the launch plane itself.
     * @param selfField Self field to add in each step; the turn then also has its starts.
     * @return The failure, if the particle hit an element, took @p stepLimit steps or changed
     *         its momentum by more than 1e-6 relative; else the end and the passes.
     */
    closed_orbit::ParticleTurn trackOneTurn(
            const PartData& particle, const track_reference::LaunchPlane& plane,
            const track_reference::State& start, double startTime, double dt,
            unsigned long long stepLimit, bool recordPasses,
            const closed_orbit::SelfField* selfField = nullptr) const;

    /// Advance reference positions and momenta through the beamline for one step and count the
    /// forward passes through the launch planes. @p record goes to referenceStep(): true in the
    /// tracking steps, false in the start search.
    void updateReferenceParticles(bool record);

    /**
     * @brief One step of a reference particle from @p start with the scheme's reference step in
     *        the fields of the beamline.
     * @param particle Mass and charge of the reference particle.
     * @param dt Duration of the step (s); negative for a step back in time.
     * @param endTime Time at the end of the step (s).
     * @param record Let the elements with planes record (track_reference::beamlinePlanes()).
     */
    track_reference::State referenceStep(
            const PartData& particle, const track_reference::State& start, double dt,
            double endTime, bool record) const;

    /**
     * @brief The reference of container 0 after a step of length @p h from the bunch time, with
     *        the arguments updateReferenceParticles() uses once the time step is @p h and
     *        PartBunch::incrementT() has added it to the time. The elements do not record.
     *        Container 0 must exist.
     */
    track_reference::State trialStep(double h) const;

    /// Move each container's reference-to-lab transform onto its advanced reference particle.
    void updateRefToLabCSTrafo();

    /**
     * @brief Autophase the RFCAVITY and TRAVELINGWAVE elements of @p elements for a reference
     *        particle at lab @p position with @p momentum at @p time
     *        (CavityAutophaser::getPhaseAtMaxEnergy()).
     *
     * The autophaser sets the phase of a cavity and then its autophase veto; a cavity whose veto
     * is set keeps its phase.
     * @param particle Mass and charge of the reference particle.
     * @param dt Time step of the on-axis tracking in the autophaser (s).
     * @param logVetoed Hand a cavity whose veto is set to the autophaser too, which only logs its
     *        energy gain at the set phase; otherwise skip it.
     */
    void autophaseCavities(
            const ElementSet& elements, const PartData& particle,
            const Vector_t<double, 3>& position, const Vector_t<double, 3>& momentum, double time,
            double dt, bool logVetoed) const;

    /**
     * @brief The lab position after a drift over half of @p dt from @p position with
     *        @p momentum (beta gamma): where the Boris step (track_reference::advance())
     *        evaluates the fields, with the same arithmetic.
     */
    static Vector_t<double, 3> halfDriftPoint(
            const Vector_t<double, 3>& position, const Vector_t<double, 3>& momentum, double dt);

    /**
     * @brief One step of @p dt of the reference pass (referencePass()) with referenceStep(),
     *        with the element checks of the pass at the point half a drift ahead.
     * @param dt Time step (s); negative for a step back over the bunch tail, which runs neither
     *        the element length check nor autophase.
     * @return False if the reference hit an element; the reference then stays where it was.
     */
    bool passStep(ReferencePass& pass, double dt) const;

    /**
     * @brief Throw if the DT of the segment at the reference's path length does not resolve an
     *        element of the last step of @p pass: the element's field extent must be at least
     *        ElementBase::getRequiredNumberOfTimeSteps() drifts of that DT. An element that
     *        needs 0 steps, such as a MONITOR, always passes.
     */
    static void checkElementLengths(ReferencePass& pass);

    /**
     * @brief Whether the reference pass may end: the reference is outside every element and
     *        either past the path length where the pass may end, or outside the lab box of all
     *        elements and moving away from it.
     */
    static bool reachedPassEnd(const ReferencePass& pass);

    /**
     * @brief Log where the reference came back to @p plane in the step from @p before to
     *        @p after: the path length and time since @p start, the distance of the crossing
     *        point from the start position, and the angle between the momentum there and the
     *        start momentum. The crossing is interpolated linearly between the two step ends.
     */
    static void logReturn(
            const track_reference::LaunchPlane& plane, const ReferenceParticle& start,
            const ReferenceParticle& before, const ReferenceParticle& after);

    /// Log the reference state of each container at track start. Collective.
    void printInitialContainerRefs(Inform& m) const;

    /// How far (m) a shortened last step may end past the launch plane (stepToLaunchPlane()).
    /// stepToKineticEnergy() stops halving once the bracket is shorter than the time light needs
    /// to travel it.
    static constexpr double landingTolerance = 1e-12;

    /// The bunch whose containers hold the reference particles. Borrowed.
    PartBunch_t& bunch_m;
    /// The placed elements whose fields act on the reference particles. Borrowed.
    OpalBeamline& beamline_m;
    /// The integration scheme whose advanceReference() moves the reference particles. Borrowed.
    const NumericalIntegrator& scheme_m;
    /// Per container, the reference momentum set on BEAM; an empty entry uses the bunch mean.
    std::vector<std::optional<Vector_t<double, 3>>> beamReferenceMomenta_m;
    /// Value of OPTION AUTOPHASE; 0 leaves the cavity phases alone.
    int autoPhase_m;
    /// The tracked line is a RING.
    bool closedLine_m;
    /// Per container, its launch plane; none on an open line or for a decay daughter container.
    std::vector<std::optional<track_reference::LaunchPlane>> launchPlanes_m;
    /// A reference particle hit an element on this rank.
    bool hitElement_m = false;
    /// Timer of the reference pass before tracking (referencePass()).
    IpplTimings::TimerRef referencePassTimer_m;
};

#endif  // OPALX_BUNCH_REFERENCE_H
