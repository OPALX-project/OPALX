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
#include "Algorithms/ReferenceTracer.h"

#include "Algorithms/CavityAutophaser.h"
#include "Algorithms/CompensatedSum.h"
#include "Algorithms/PartData.h"
#include "Elements/OpalBeamline.h"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "Utilities/OpalException.h"
#include "Utilities/Util.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

extern Inform* gmsg;

ReferenceTracer::ReferenceTracer(
        const PartData& reference, OpalBeamline& beamline, const StepSizeConfig& stepSizes,
        const double dt, int autoPhase)
    : reference_m(reference),
      beamline_m(beamline),
      stepSizes_m(stepSizes),
      dt_m(dt),
      autoPhase_m(autoPhase),
      rayTracker_m(beamline, reference) {
    if (!(std::isfinite(dt_m) && dt_m > 0.0))
        throw OpalException("ReferenceTracer", "The reference pass needs a positive DT.");
}

ReferenceTracer::RayState ReferenceTracer::execute(
        RayState start, const double bunchTail,
        const std::optional<track_reference::LaunchPlane>& launchPlane) {
    ray_m       = start;
    labBounds_m = beamline_m.getElementMapping().getLabBounds();

    // Step back over the bunch tail so that the checks also cover it.
    const double tail = std::min(start.pathLength, std::max(0.0, bunchTail));
    ElementSet fields;
    while (std::abs(start.pathLength - ray_m.pathLength) < tail && step(-dt_m, fields)) {
        ++step_m;
    }
    step_m *= -1;

    startPathLength_m               = ray_m.pathLength;
    endPathLength_m                 = stepSizes_m.getFinalSStop() + 2.0 * std::max(0.0, bunchTail);
    maxForwardSteps_m               = stepSizes_m.getNumStepsFinestResolution();
    unsigned long long forwardSteps = 0;
    bool hitMaterial                = false;
    // Behind the launch plane after the backward steps, the first forward pass through the plane
    // is the launch point itself.
    bool skipLaunchPoint = launchPlane && launchPlane->distance(ray_m.position) < 0.0;
    bool returned        = false;
    do {
        const RayState before = ray_m;
        hitMaterial           = !step(dt_m, fields);
        ++step_m;
        ++forwardSteps;
        if (!hitMaterial && launchPlane
            && launchPlane->passedForward(before.position, ray_m.position, ray_m.momentum)) {
            if (skipLaunchPoint) {
                skipLaunchPoint = false;
            } else {
                returned = true;
                logReturn(*launchPlane, start, before);
            }
        }
    } while (!hitMaterial && !returned && !reachedEnd(fields) && forwardSteps < maxForwardSteps_m);

    *gmsg << level2 << "* Reference pass: path length " << startPathLength_m << " m to "
          << ray_m.pathLength << " m in " << forwardSteps << " steps of " << dt_m << " s"
          << (hitMaterial ? "; stopped where the reference hit an element." : ".") << endl;
    if (launchPlane && !returned) {
        *gmsg << level1 << "* Reference pass: the reference did not return to its launch plane."
              << endl;
    }
    return ray_m;
}

void ReferenceTracer::logReturn(
        const track_reference::LaunchPlane& plane, const RayState& start,
        const RayState& before) const {
    const double behind   = plane.distance(before.position);
    const double fraction = behind / (behind - plane.distance(ray_m.position));
    const Vector_t<double, 3> crossing =
            before.position + fraction * (ray_m.position - before.position);
    const Vector_t<double, 3> momentum =
            before.momentum + fraction * (ray_m.momentum - before.momentum);
    const Vector_t<double, 3> offset = crossing - plane.origin;
    const double along               = dot(momentum, plane.normal);
    const Vector_t<double, 3> across = momentum - along * plane.normal;
    const double pathLength = before.pathLength + fraction * (ray_m.pathLength - before.pathLength)
                              - start.pathLength;
    const double time = before.time + fraction * (ray_m.time - before.time) - start.time;
    *gmsg << level1 << "* Reference pass: the reference returned to its launch plane after "
          << pathLength << " m and " << time << " s, " << euclidean_norm(offset)
          << " m from the launch point, at " << std::atan2(euclidean_norm(across), along)
          << " rad to the start direction." << endl;
}

bool ReferenceTracer::step(const double dt, ElementSet& fields) {
    // The Boris step samples the fields at the midpoint of its first drift.
    Vector_t<double, 3> midpoint = ray_m.position;
    auto correction              = ray_m.positionCorrection;
    const double factor          = 0.5 * Physics::c * dt / Util::getGamma(ray_m.momentum);
    for (unsigned d = 0; d < 3; ++d)
        compensated::add(factor * ray_m.momentum(d), midpoint(d), correction(d));
    fields = beamline_m.getElements(midpoint);

    if (dt > 0.0 && fields != previousFields_m) {
        checkElementLengths(fields);
        autophaseCavities(fields);
        previousFields_m = fields;
    }

    const auto result =
            rayTracker_m.step(ray_m, dt, [&](const RayState& ray, auto& electric, auto& magnetic) {
                return beamline_m.applyOnHost(fields, ray.position, ray.time, electric, magnetic);
            });
    beamline_m.getElementMapping().checkReferencePoint(
            result.midpoint.position, result.midpoint.pathLength);
    if (result.hitMaterial) return false;

    ray_m = result.end;
    if (dt > 0.0) {
        for (const auto& element : fields)
            visitedElements_m.insert(element->getName());
    }
    return true;
}

void ReferenceTracer::checkElementLengths(const ElementSet& fields) {
    while (!stepSizes_m.reachedEnd() && ray_m.pathLength > stepSizes_m.getSStop()) {
        ++stepSizes_m;
    }
    if (stepSizes_m.reachedEnd()) return;

    const double driftLength = Physics::c * std::abs(stepSizes_m.getdT())
                               * euclidean_norm(ray_m.momentum) / Util::getGamma(ray_m.momentum);
    for (const auto& field : fields) {
        // Markers and monitors need no field integration.
        if (field->getType() == ElementType::MARKER || field->getType() == ElementType::MONITOR) {
            continue;
        }
        double fieldBegin = 0.0;
        double fieldEnd   = 0.0;
        field->getFieldExtent(fieldBegin, fieldEnd);

        const double length = std::abs(fieldEnd - fieldBegin);
        const int numSteps  = field->getRequiredNumberOfTimeSteps();
        if (length < numSteps * driftLength) {
            throw OpalException(
                    "ReferenceTracer::checkElementLengths",
                    "The time step is too long compared to the length of the\n"
                    "element '" + field->getName() + "'\n"
                    "The field-support extent of the element is: " + std::to_string(length)
                            + "\n"
                              "The distance the particles drift in "
                            + std::to_string(numSteps)
                            + " time step(s) is: " + std::to_string(numSteps * driftLength));
        }
    }
}

void ReferenceTracer::autophaseCavities(const ElementSet& fields) {
    if (autoPhase_m == 0) return;
    for (const auto& element : fields) {
        if ((element->getType() == ElementType::TRAVELINGWAVE
             || element->getType() == ElementType::RFCAVITY)
            && visitedElements_m.find(element->getName()) == visitedElements_m.end()) {
            const auto initialR = beamline_m.transformToLocalCS(element, ray_m.position);
            const auto initialP = beamline_m.rotateToLocalCS(element, ray_m.momentum);
            CavityAutophaser autophaser(reference_m, element, autoPhase_m);
            autophaser.getPhaseAtMaxEnergy(initialR, initialP, ray_m.time, dt_m);
        }
    }
}

bool ReferenceTracer::reachedEnd(const ElementSet& fields) const {
    if (!fields.empty()) return false;
    if (ray_m.pathLength >= endPathLength_m) return true;
    return !labBounds_m.isInside(ray_m.position)
           && !rayHitsBox(labBounds_m, ray_m.position, ray_m.momentum);
}

bool ReferenceTracer::rayHitsBox(
        const BoundingBox& box, const Vector_t<double, 3>& position,
        const Vector_t<double, 3>& direction) {
    const auto [lower, upper] = box.getCorners();
    double enter              = 0.0;
    double leave              = std::numeric_limits<double>::infinity();
    for (unsigned d = 0; d < 3; ++d) {
        if (!(lower(d) <= upper(d))) return false;
        if (direction(d) == 0.0) {
            if (position(d) < lower(d) || position(d) > upper(d)) return false;
            continue;
        }
        const double t1 = (lower(d) - position(d)) / direction(d);
        const double t2 = (upper(d) - position(d)) / direction(d);
        enter           = std::max(enter, std::min(t1, t2));
        leave           = std::min(leave, std::max(t1, t2));
        if (enter > leave) return false;
    }
    return true;
}
