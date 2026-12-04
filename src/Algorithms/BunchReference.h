//
// Class BunchReference
//   The reference particles of the containers of a bunch: their start, the reference pass of the
//   primary beam and their advance in each step.
//
#ifndef OPALX_BUNCH_REFERENCE_H
#define OPALX_BUNCH_REFERENCE_H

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
class StepSizeConfig;

namespace track_reference {
    /**
     * @brief The field callback of a reference step in the elements of @p beamline at a lab
     *        position (OpalBeamline::applyOnHost()).
     * @param diagnostics Let the monitors record the reference (committed steps only, in the call
     *        with record = true); without it the callback has no side effects, for trials.
     */
    FieldEvaluator beamlineFields(OpalBeamline& beamline, bool diagnostics);
}  // namespace track_reference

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
     * @brief Trace the primary beam's reference particle once through the lattice
     *        (ReferenceTracer: autophase, element-length and reach checks), starting a bunch
     *        length behind it. On a closed line the pass ends when the reference returns to
     *        its launch plane. Collective.
     * @param minTimeStep Time step of the pass [s], the smallest DT of @p stepSizes.
     */
    void tracePrimary(const StepSizeConfig& stepSizes, double minTimeStep);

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
    /// Advance reference positions and momenta through the beamline for one step and count the
    /// forward passes through the launch planes.
    void updateReferenceParticles();

    /**
     * @brief One step of the reference particle of @p pc with the scheme's reference step in
     *        the fields of the beamline; @p pc is not changed.
     * @param dt Duration of the step (s).
     * @param endTime Time at the end of the step (s).
     * @param diagnostics Let the monitors record the reference (track_reference::beamlineFields()).
     */
    track_reference::State referenceStep(
            const ParticleContainer_t& pc, double dt, double endTime, bool diagnostics) const;

    /// Move each container's reference-to-lab transform onto its advanced reference particle.
    void updateRefToLabCSTrafo();

    /// Autophase the RFCAVITY and TRAVELINGWAVE elements at the primary reference.
    void autophaseCavities();

    /// Log the reference state of each container at track start. Collective.
    void printInitialContainerRefs(Inform& m) const;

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
    /// Timer of the reference pass before tracking (tracePrimary()).
    IpplTimings::TimerRef referencePassTimer_m;
};

#endif  // OPALX_BUNCH_REFERENCE_H
