//
// Class ReferenceTracer
//   Traces the reference particle of the primary beam once through the lattice before tracking.
//
// Copyright (c) 2026, Paul Scherrer Institut, Villigen PSI, Switzerland
// All rights reserved
//
// This file is part of OPALX.
//
// OPALX is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// You should have received a copy of the GNU General Public License
// along with OPALX. If not, see <https://www.gnu.org/licenses/>.
//
#ifndef OPALX_REFERENCE_TRACER_H
#define OPALX_REFERENCE_TRACER_H

#include "Algorithms/ExternalFieldRayTracker.h"
#include "Algorithms/GeneralElementMapping.h"
#include "Algorithms/StepSizeConfig.h"
#include "Steppers/TrackReferenceStep.h"

#include <cstddef>
#include <memory>
#include <optional>
#include <set>
#include <string>

class OpalBeamline;
class PartData;

/**
 * @brief Traces the reference particle of the primary beam once through the lattice.
 *
 * The pass takes Boris steps of the smallest DT. At each step it applies the elements that
 * OpalBeamline::getElements() selects at the step midpoint. It first steps backwards over the
 * bunch tail, then forwards. On the way it
 * - autophases each RFCAVITY and TRAVELINGWAVE when the reference first reaches it, unless
 *   AUTOPHASE is 0,
 * - checks that the DT of the current segment resolves each element it reaches
 *   (ElementBase::getRequiredNumberOfTimeSteps()),
 * - checks that no element would delete the reference
 *   (GeneralElementMapping::checkReferencePoint()).
 *
 * The pass ends when the reference is outside every element and either has left the lab box
 * of all elements and moves away from it, or is two bunch lengths past the last ZSTOP. It also
 * ends when the step budget of the tracking schedule is used up. Given a launch plane (on a
 * RING), it ends at the first return of the reference through the plane and logs how far from
 * the launch point it came back.
 */
class ReferenceTracer {
public:
    using RayState = ExternalFieldRayTracker::State;

    /**
     * @param reference Particle data of the primary beam.
     * @param beamline Placed lattice whose element grid is built.
     * @param stepSizes Tracking schedule: DT, ZSTOP and MAXSTEPS per segment.
     * @param dt Time step of the pass [s], normally the smallest DT of the schedule.
     * @param autoPhase Value of OPTION AUTOPHASE: 0 leaves the cavity phases alone, else the
     *        number of refinements of the phase search.
     */
    ReferenceTracer(
            const PartData& reference, OpalBeamline& beamline, const StepSizeConfig& stepSizes,
            double dt, int autoPhase);

    /**
     * @brief Trace the reference particle.
     * @param start Lab position [m], momentum (beta gamma), time [s] and path length [m].
     * @param bunchTail Distance [m] the bunch extends behind the reference. The pass first steps
     *                  back over it, but not before path length 0.
     * @param launchPlane The plane through @p start on a closed line: the forward pass ends at
     *                    the first step that passes it forward away from the launch point, and
     *                    the crossing point, the momentum angle, path length and time of the turn
     *                    are logged. If the backward steps end behind the plane, the forward pass
     *                    through the launch point itself is skipped.
     * @return The state where the pass ended.
     * @throws OpalException If DT does not resolve an element or the reference would be deleted.
     */
    RayState execute(
            RayState start, double bunchTail,
            const std::optional<track_reference::LaunchPlane>& launchPlane = std::nullopt);

    /// Whether a ray from @p position along @p direction hits @p box, including from inside.
    static bool rayHitsBox(
            const BoundingBox& box, const Vector_t<double, 3>& position,
            const Vector_t<double, 3>& direction);

private:
    using ElementSet = ::ElementSet;

    /// One Boris step with the elements at the step midpoint; returns false on a material hit.
    bool step(double dt, ElementSet& fields);
    void checkElementLengths(const ElementSet& fields);
    void autophaseCavities(const ElementSet& fields);
    bool reachedEnd(const ElementSet& fields) const;

    /**
     * @brief Log where the reference came back to @p plane in the step from @p before to
     *        ray_m: the path length and time since @p start, the distance of the crossing point
     *        from the plane origin, and the angle between the momentum there and the plane
     *        normal. The crossing is interpolated linearly between the two step ends.
     */
    void logReturn(
            const track_reference::LaunchPlane& plane, const RayState& start,
            const RayState& before) const;

    const PartData& reference_m;
    OpalBeamline& beamline_m;
    /// Advanced along the pass to find the DT of the current segment.
    StepSizeConfig stepSizes_m;
    double dt_m;
    int autoPhase_m;
    ExternalFieldRayTracker rayTracker_m;

    RayState ray_m;
    /// Path length [m] at the start of the forward pass.
    double startPathLength_m{0.0};
    /// Path length [m] past which the pass may end: last ZSTOP plus two bunch lengths.
    double endPathLength_m{0.0};
    /// Signed step counter; negative during the forward pass after the backward steps.
    long step_m{0};
    /// Forward steps allowed: the schedule's steps at the finest DT.
    unsigned long long maxForwardSteps_m{0};
    BoundingBox labBounds_m;

    std::set<std::string> visitedElements_m;
    ElementSet previousFields_m;
};

#endif  // OPALX_REFERENCE_TRACER_H
