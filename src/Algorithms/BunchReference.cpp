//
// Class BunchReference
//   The reference particles of the containers of a bunch: their start, the reference pass of the
//   primary beam and their advance in each step.
//
#include "Algorithms/BunchReference.h"

#include "AbsBeamline/RFCavity.h"
#include "Algorithms/CavityAutophaser.h"
#include "Algorithms/GeneralElementMapping.h"
#include "Algorithms/PartData.h"
#include "Algorithms/StepSizeConfig.h"
#include "Distribution/EmittingSamplers.h"
#include "Elements/OpalBeamline.h"
#include "Moments/BeamMoments.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "Steppers/BorisPusher.h"
#include "Steppers/NumericalIntegrator.h"
#include "Structure/BoundingBox.h"
#include "Utilities/OpalException.h"
#include "Utilities/Util.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <set>
#include <string>
#include <utility>

extern Inform* gmsg;

using opalx::moments::Moment;

/// @brief Momentary reference particle state during reference pass (prev. Orbit Threading)
struct BunchReference::ReferenceParticle {
    /// Lab position (m).
    Vector_t<double, 3> position;

    /// Momentum (beta gamma).
    Vector_t<double, 3> momentum;

    /// Time (s).
    double time;

    /// Path length (m): the signed sum of the distances moved in the steps.
    double pathLength;
};

/// @brief Momentary state of the reference pass
struct BunchReference::ReferencePass {
    /// Mass and charge of the reference particle of the primary beam.
    const PartData& particle;

    /// A copy of the tracking schedule; checkElementLengths() moves it on to the segment of the
    /// reference.
    StepSizeConfig stepSizes;

    /// Lab box of all elements (GeneralElementMapping::getLabBounds()).
    BoundingBox labBounds;

    /// Path length (m) past which the pass may end: the last ZSTOP plus twice the bunch tail.
    double endPathLength;

    /// The copy of the reference particle that the pass moves.
    ReferenceParticle reference;

    /// The elements at the point half a drift ahead in the last step.
    ElementSet elements = {};

    /// The elements of the last forward step that ran the element length check and autophase.
    ElementSet checkedElements = {};

    /// Names of the elements the reference has passed in forward steps.
    std::set<std::string> visited = {};
};

track_reference::FieldEvaluator track_reference::beamlineFields(OpalBeamline& beamline) {
    return [&beamline](
                   const Vector_t<double, 3>& r, const Vector_t<double, 3>&, double t,
                   Vector_t<double, 3>& electric, Vector_t<double, 3>& magnetic) {
        return beamline.applyOnHost(r, t, electric, magnetic);
    };
}

track_reference::PlaneEvaluator track_reference::beamlinePlanes(
        OpalBeamline& beamline, const PartData& particle, bool record) {
    // A copy of the particle, so the callback does not depend on the lifetime of the argument.
    return [&beamline, particle, record](const Segment& segment, State& end) {
        beamline.applyPlanesOnHost(particle, segment, end, record);
    };
}

BunchReference::BunchReference(
        PartBunch_t& bunch, OpalBeamline& beamline, const NumericalIntegrator& scheme,
        std::vector<std::optional<Vector_t<double, 3>>> beamReferenceMomenta, int autoPhase,
        bool closedLine)
    : bunch_m(bunch),
      beamline_m(beamline),
      scheme_m(scheme),
      beamReferenceMomenta_m(std::move(beamReferenceMomenta)),
      autoPhase_m(autoPhase),
      closedLine_m(closedLine),
      referencePassTimer_m(IpplTimings::getTimer("ReferencePass")) {}

void BunchReference::setInitialPoses(const EmittingSamplers& emittingSamplers) {
    Inform m("BunchReference::setInitialPoses");
    const auto& particleContainers      = bunch_m.getParticleContainers();
    CoordinateSystemTrafo beamlineToLab = beamline_m.getCSTrafoLab2Local().inverted();
    for (size_t ci = 0; ci < particleContainers.size(); ++ci) {
        const auto& pc = particleContainers[ci];
        if (!pc || bunch_m.isFollower(ci)) {
            continue;  // a decay daughter container takes its root's reference below
        }
        if (!pc->getReference()) {
            throw OpalException(
                    "BunchReference::setInitialPoses",
                    "Particle container has null PartData reference during lab-frame init.");
        }
        pc->setToLabTrafo(beamlineToLab);

        // Resolve the reference particle's pose in the beamline frame. Position and
        // momentum follow the same 3-tier rule: the bunch mean when particles already
        // exist; otherwise the input-specified emission offsets (R0, P0) reported by
        // the sampler; otherwise the design pose (lattice origin, beta*gamma along +z).
        Vector_t<double, 3> refR = 0.0;
        Vector_t<double, 3> refP = 0.0;
        if (pc->getTotalNum() > 0) {
            const auto moments =
                    opalx::moments::compute(*pc, Moment::MeanPosition | Moment::MeanMomentum);
            refR = moments.meanR();
            refP = moments.meanP();
        } else {
            // Empty container (e.g. an emitted distribution before its first emission):
            // the bunch mean is undefined, so take the emission offsets from the sampler.
            const auto offsets = emittingSamplers.initialReference(ci);

            // Position: emission offset R0, else the lattice origin.
            refR = offsets.position ? *offsets.position : Vector_t<double, 3>(0.0);

            // Momentum: emission offset P0, else the design beta*gamma along +z.
            if (offsets.momentum) {
                if (dot(*offsets.momentum, *offsets.momentum) <= 0.0) {
                    throw OpalException(
                            "BunchReference::setInitialPoses",
                            "Sampler-provided initial reference momentum is zero.");
                }
                refP = *offsets.momentum;
            } else {
                const PartData& pref = *pc->getReference();
                const double P0      = pref.getP() / pref.getM();  // beta*gamma from BEAM pc
                refP                 = Vector_t<double, 3>(0.0, 0.0, P0);
            }
        }

        // A file distribution with PC, ENERGY or GAMMA on BEAM takes that momentum along
        // REFDIRECTION. The mean of a wide angular spread is much shorter than the particle
        // momenta.
        if (ci < beamReferenceMomenta_m.size() && beamReferenceMomenta_m[ci]) {
            refP = *beamReferenceMomenta_m[ci];
        }

        pc->setRefPartR(beamlineToLab.transformTo(refR));
        pc->setRefPartP(beamlineToLab.rotateTo(refP));
    }

    m << level4
      << "Transformed reference particle position and momentum to lab frame (all containers)."
      << endl;
}

bool BunchReference::findStartPositions(
        double sStart, const StepSizeConfig& stepSizes,
        const std::function<void(double)>& selectTimeStep) {
    // Primary container (index 0) drives segment advances.
    auto primary = bunch_m.getParticleContainer(0);

    if (sStart <= primary->get_sPos()) {
        return false;
    }

    StepSizeConfig stepSizesCopy(stepSizes);

    double t = 0.0;
    bunch_m.setT(t);

    selectTimeStep(stepSizesCopy.getdT());

    const auto& containers = bunch_m.getParticleContainers();

    // The last, fractional step takes every reference to sTarget; the bunch time advances by the
    // primary's share.
    const auto applyLastStep = [&](double sTarget, double speed) {
        const double tauPrimary = (sTarget - primary->get_sPos()) / speed;
        bunch_m.setT(bunch_m.getT() + tauPrimary);
        for (size_t i = 0; i < containers.size(); ++i) {
            const auto& pc = containers[i];
            if (!pc || bunch_m.isFollower(i)) {
                continue;
            }
            Vector_t<double, 3> pv =
                    pc->getRefPartP() * Physics::c / Util::getGamma(pc->getRefPartP());
            double speed_i = euclidean_norm(pv);
            double tau_i   = (sTarget - pc->get_sPos()) / speed_i;
            pc->applyFractionalStep(tau_i, sStart);
        }
    };

    const PartData& primaryParticle =
            primary->requireReference("BunchReference::findStartPositions");
    while (true) {
        // The cavities at the point half a drift ahead of the primary reference, except those
        // whose autophase veto is set.
        const Vector_t<double, 3> primaryR = primary->getRefPartR();
        const Vector_t<double, 3> primaryP = primary->getRefPartP();
        autophaseCavities(
                beamline_m.getElements(halfDriftPoint(primaryR, primaryP, bunch_m.getdT())),
                primaryParticle, primaryR, primaryP, bunch_m.getT(), bunch_m.getdT(), false);

        t += bunch_m.getdT();
        bunch_m.setT(t);

        std::vector<Vector_t<double, 3>> oldRs(containers.size());
        for (size_t i = 0; i < containers.size(); ++i) {
            if (containers[i]) {
                oldRs[i] = containers[i]->getRefPartR();
            }
        }

        updateReferenceParticles(false);

        for (size_t i = 0; i < containers.size(); ++i) {
            if (!containers[i] || bunch_m.isFollower(i)) {
                continue;
            }
            Vector_t<double, 3> dR = containers[i]->getRefPartR() - oldRs[i];
            containers[i]->set_sPos(containers[i]->get_sPos() + euclidean_norm(dR));
        }

        Vector_t<double, 3> tmp =
                primary->getRefPartP() * Physics::c / Util::getGamma(primary->getRefPartP());
        double speed = euclidean_norm(tmp);

        if (primary->get_sPos() > stepSizesCopy.getSStop()) {
            ++stepSizesCopy;

            if (stepSizesCopy.reachedEnd()) {
                --stepSizesCopy;
                applyLastStep(stepSizesCopy.getSStop(), speed);
                break;
            }

            selectTimeStep(stepSizesCopy.getdT());
        }

        if (std::abs(primary->get_sPos() - sStart) <= 0.5 * bunch_m.getdT() * speed) {
            applyLastStep(sStart, speed);
            break;
        }
    }

    // An element the reference hits before the start does not end the run.
    hitElement_m = false;
    return true;
}

void BunchReference::setLaunchPlanes() {
    launchPlanes_m.clear();
    if (!closedLine_m) return;
    const size_t n = bunch_m.getNumParticleContainers();
    launchPlanes_m.resize(n);
    for (size_t i = 0; i < n; ++i) {
        const auto pc = bunch_m.getParticleContainer(i);
        if (!pc || bunch_m.isFollower(i)) {
            continue;  // a decay daughter container copies its root's turn count
        }
        launchPlanes_m[i].emplace(pc->getRefPartR(), pc->getRefPartP());
    }
}

void BunchReference::referencePass(const StepSizeConfig& stepSizes, const double minTimeStep) {
    Inform m("BunchReference::referencePass");

    // Global spatial bounds: union over all containers
    Vector_t<double, 3> rmin(0.0), rmax(0.0);
    if (bunch_m.getTotalNumAllContainers() > 0) {
        std::vector<const ParticleContainer_t*> containers;
        for (const auto& pc : bunch_m.getParticleContainers()) {
            if (pc) {
                containers.push_back(pc.get());
            }
        }
        // Empty containers contribute nothing; without any particle the box is a point at the
        // origin.
        const auto bounds = opalx::moments::compute(containers, Moment::Bounds);
        rmin              = bounds.minR();
        rmax              = bounds.maxR();
        m << level4 << "Initial bunch bounds:\n"
          << "  rmin = " << rmin << "\n"
          << "  rmax = " << rmax << endl;
    }

    printInitialContainerRefs(m);

    IpplTimings::startTimer(referencePassTimer_m);

    // The primary beam is the first container with a reference that is not a decay daughter
    // container.
    const auto& containers = bunch_m.getParticleContainers();
    size_t ci              = 0;
    while (ci < containers.size()
           && (!containers[ci] || !containers[ci]->getReference() || bunch_m.isFollower(ci))) {
        ++ci;
    }
    if (ci < containers.size()) {
        if (!(std::isfinite(minTimeStep) && minTimeStep > 0.0)) {
            throw OpalException(
                    "BunchReference::referencePass", "The reference pass needs a positive DT.");
        }
        const ParticleContainer_t& pc = *containers[ci];
        const std::optional<track_reference::LaunchPlane> launchPlane =
                ci < launchPlanes_m.size() ? launchPlanes_m[ci] : std::nullopt;
        const double bunchTail = std::max(0.0, -rmin(2));
        const ReferenceParticle start{
                pc.getRefPartR(), pc.getRefPartP(), bunch_m.getT(), pc.get_sPos()};
        ReferencePass pass{
                *pc.getReference(), stepSizes, beamline_m.getElementMapping().getLabBounds(),
                stepSizes.getFinalSStop() + 2.0 * bunchTail, start};

        // Step back over the bunch tail, so that the checks also cover it.
        const double tail = std::min(start.pathLength, bunchTail);
        while (std::abs(start.pathLength - pass.reference.pathLength) < tail
               && passStep(pass, -minTimeStep)) {
        }

        const double startPathLength       = pass.reference.pathLength;
        const unsigned long long stepLimit = stepSizes.getNumStepsFinestResolution();
        unsigned long long steps           = 0;
        bool hitMaterial                   = false;
        // Behind the launch plane after the backward steps, the first forward pass through the
        // plane is the launch point itself.
        bool skipLaunchPoint = launchPlane && launchPlane->distance(pass.reference.position) < 0.0;
        bool returned        = false;
        do {
            const ReferenceParticle before = pass.reference;
            hitMaterial                    = !passStep(pass, minTimeStep);
            ++steps;
            if (!hitMaterial && launchPlane
                && launchPlane->passedForward(
                        before.position, pass.reference.position, pass.reference.momentum)) {
                if (skipLaunchPoint) {
                    skipLaunchPoint = false;
                } else {
                    returned = true;
                    logReturn(*launchPlane, start, before, pass.reference);
                }
            }
        } while (!hitMaterial && !returned && !reachedPassEnd(pass) && steps < stepLimit);

        *gmsg << level2 << "* Reference pass: path length " << startPathLength << " m to "
              << pass.reference.pathLength << " m in " << steps << " steps of " << minTimeStep
              << " s" << (hitMaterial ? "; stopped where the reference hit an element." : ".")
              << endl;
        if (launchPlane && !returned) {
            *gmsg << level1 << "* Reference pass: the reference did not return to its launch plane."
                  << endl;
        }
    }
    m << level4 << "Reference pass done." << endl;
    IpplTimings::stopTimer(referencePassTimer_m);
}

Vector_t<double, 3> BunchReference::halfDriftPoint(
        const Vector_t<double, 3>& position, const Vector_t<double, 3>& momentum, const double dt) {
    const double scale        = Physics::c * dt;
    Vector_t<double, 3> point = position / scale;
    BorisPusher().push(point, momentum, dt);
    return point * scale;
}

bool BunchReference::passStep(ReferencePass& pass, const double dt) const {
    ReferenceParticle& reference = pass.reference;
    // The Boris step samples the fields half a drift ahead; the checks use the elements there.
    const Vector_t<double, 3> midpoint = halfDriftPoint(reference.position, reference.momentum, dt);
    pass.elements                      = beamline_m.getElements(midpoint);
    if (dt > 0.0 && pass.elements != pass.checkedElements) {
        checkElementLengths(pass);
        if (autoPhase_m != 0) {
            // Each cavity once, when the reference first reaches it.
            ElementSet reached;
            for (const auto& element : pass.elements) {
                if (!pass.visited.contains(element->getName())) reached.insert(element);
            }
            autophaseCavities(
                    reached, pass.particle, reference.position, reference.momentum, reference.time,
                    dt, true);
        }
        pass.checkedElements = pass.elements;
    }

    const double beta = euclidean_norm(reference.momentum) / Util::getGamma(reference.momentum);
    const track_reference::State end = referenceStep(
            pass.particle, {reference.position, reference.momentum}, dt, reference.time + dt,
            false);
    beamline_m.getElementMapping().checkReferencePoint(
            midpoint, reference.pathLength + 0.5 * Physics::c * dt * beta);
    if (end.hitMaterial) return false;

    // The distance moved: half the step at the speed of each end.
    const double betaEnd = euclidean_norm(end.momentum) / Util::getGamma(end.momentum);
    reference.pathLength += 0.5 * Physics::c * dt * (beta + betaEnd);
    reference.position = end.position;
    reference.momentum = end.momentum;
    reference.time += dt;
    if (dt > 0.0) {
        for (const auto& element : pass.elements) {
            pass.visited.insert(element->getName());
        }
    }
    return true;
}

void BunchReference::checkElementLengths(ReferencePass& pass) {
    StepSizeConfig& stepSizes = pass.stepSizes;
    while (!stepSizes.reachedEnd() && pass.reference.pathLength > stepSizes.getSStop()) {
        ++stepSizes;
    }
    if (stepSizes.reachedEnd()) return;

    const Vector_t<double, 3>& momentum = pass.reference.momentum;
    const double driftLength = Physics::c * std::abs(stepSizes.getdT()) * euclidean_norm(momentum)
                               / Util::getGamma(momentum);
    for (const auto& element : pass.elements) {
        double fieldBegin = 0.0;
        double fieldEnd   = 0.0;
        element->getFieldExtent(fieldBegin, fieldEnd);

        const double length = std::abs(fieldEnd - fieldBegin);
        const int numSteps  = element->getRequiredNumberOfTimeSteps();
        if (length < numSteps * driftLength) {
            throw OpalException(
                    "BunchReference::checkElementLengths",
                    "The time step is too long compared to the length of the\n"
                    "element '" + element->getName() + "'\n"
                    "The field-support extent of the element is: " + std::to_string(length)
                            + "\n"
                              "The distance the particles drift in "
                            + std::to_string(numSteps)
                            + " time step(s) is: " + std::to_string(numSteps * driftLength));
        }
    }
}

bool BunchReference::reachedPassEnd(const ReferencePass& pass) {
    if (!pass.elements.empty()) return false;
    if (pass.reference.pathLength >= pass.endPathLength) return true;
    return !pass.labBounds.isInside(pass.reference.position)
           && !pass.labBounds.isHitByRay(pass.reference.position, pass.reference.momentum);
}

void BunchReference::logReturn(
        const track_reference::LaunchPlane& plane, const ReferenceParticle& start,
        const ReferenceParticle& before, const ReferenceParticle& after) {
    const double behind   = plane.distance(before.position);
    const double fraction = behind / (behind - plane.distance(after.position));
    const Vector_t<double, 3> crossing =
            before.position + fraction * (after.position - before.position);
    const Vector_t<double, 3> momentum =
            before.momentum + fraction * (after.momentum - before.momentum);
    const Vector_t<double, 3> offset = crossing - plane.origin;
    const double along               = dot(momentum, plane.normal);
    const Vector_t<double, 3> across = momentum - along * plane.normal;
    const double pathLength = before.pathLength + fraction * (after.pathLength - before.pathLength)
                              - start.pathLength;
    const double time = before.time + fraction * (after.time - before.time) - start.time;
    *gmsg << level1 << "* Reference pass: the reference returned to its launch plane after "
          << pathLength << " m and " << time << " s, " << euclidean_norm(offset)
          << " m from the launch point, at " << std::atan2(euclidean_norm(across), along)
          << " rad to the start direction." << endl;
}

void BunchReference::advance() {
    Inform m("BunchReference::advance");
    if (bunch_m.getT() > 0.0) {
        updateReferenceParticles(true);
        updateRefToLabCSTrafo();
    }

    const auto& particleContainers = bunch_m.getParticleContainers();
    for (size_t i = 0; i < particleContainers.size(); ++i) {
        const auto& pc = particleContainers[i];
        if (!pc || !bunch_m.isPcActive(i)) {
            continue;
        }
        m << level4 << "Current path length (container " << i << ") is " << pc->get_sPos() << "."
          << endl;
    }
}

double BunchReference::stepToLaunchPlane(
        const double dt, const std::optional<unsigned long long> turns) const {
    if (!turns || launchPlanes_m.empty() || !launchPlanes_m[0] || !(dt > 0)) return dt;
    const auto pc = bunch_m.getParticleContainer(0);
    if (!pc || pc->getTurns() + 1 != *turns) return dt;

    // The last turn: from here on every rank ends in the reduction below.
    const track_reference::LaunchPlane& plane = *launchPlanes_m[0];
    const double time                         = bunch_m.getT();
    const double behind                       = plane.distance(pc->getRefPartR());
    double step                               = dt;
    // advance() moves the reference only while referenceMoves(0) and the bunch time after the
    // step is positive; the step can pass the plane only if it starts behind it, within c * dt.
    if (bunch_m.referenceMoves(0) && time + dt > 0 && behind < 0 && -behind <= Physics::c * dt) {
        const track_reference::State full = trialStep(dt);
        double ahead                      = plane.distance(full.position);
        if (plane.passedForward(pc->getRefPartR(), full.position, full.momentum)
            && ahead > landingTolerance) {
            // Halve the bracket (shorter, step]: a step of length shorter ends behind the plane,
            // one of length step on or ahead of it.
            double shorter = 0.0;
            for (int i = 0; i < 64 && ahead > landingTolerance; ++i) {
                const double h        = 0.5 * (shorter + step);
                const double distance = plane.distance(trialStep(h).position);
                if (distance >= 0) {
                    step  = h;
                    ahead = distance;
                } else {
                    shorter = h;
                }
            }
        }
    }
    ippl::Comm->allreduce(step, 1, std::less<double>());
    return step;
}

double BunchReference::stepToKineticEnergy(
        const double dt, const std::optional<double> kineticEnergy) const {
    if (!kineticEnergy || !(dt > 0)) return dt;
    const auto pc = bunch_m.getParticleContainer(0);
    // advance() moves the reference only while referenceMoves(0) and the bunch time after the
    // step is positive.
    if (!pc || !bunch_m.referenceMoves(0) || !(bunch_m.getT() + dt > 0)) return dt;

    const double mass  = pc->requireReference("BunchReference::stepToKineticEnergy").getM();
    const double start = Util::getKineticEnergy(pc->getRefPartP(), mass);
    if (start >= *kineticEnergy) {
        throw OpalException(
                "BunchReference::stepToKineticEnergy",
                "EKINSTOP must be above the kinetic energy of the reference particle at the start, "
                        + std::to_string(start * Units::eV2MeV) + " MeV.");
    }
    // Whether the energy is at or above the value after a step of length h.
    const auto reached = [&](const double h) {
        return Util::getKineticEnergy(trialStep(h).momentum, mass) >= *kineticEnergy;
    };
    double upper = dt;
    if (reached(dt)) {
        // Halve the bracket (lower, upper]: after a step of length lower the energy is below
        // the value, after one of length upper at or above it.
        const double resolution = landingTolerance / Physics::c;
        double lower            = 0.0;
        for (int i = 0; i < 64 && upper - lower >= resolution; ++i) {
            const double h = 0.5 * (lower + upper);
            if (h == lower || h == upper) break;
            if (reached(h)) {
                upper = h;
            } else {
                lower = h;
            }
        }
    }
    ippl::Comm->allreduce(upper, 1, std::less<double>());
    return upper;
}

track_reference::State BunchReference::trialStep(const double h) const {
    const auto pc        = bunch_m.getParticleContainer(0);
    const double endTime = bunch_m.getT() + h;
    // advance() does not move the reference while the bunch time is not positive.
    if (!(endTime > 0)) return {pc->getRefPartR(), pc->getRefPartP()};
    return referenceStep(
            pc->requireReference("BunchReference::trialStep"),
            {pc->getRefPartR(), pc->getRefPartP()}, std::min(endTime, h), endTime, false);
}

void BunchReference::copyFollowers() {
    const size_t n = bunch_m.getNumParticleContainers();
    for (size_t i = 0; i < n; ++i) {
        if (!bunch_m.isFollower(i)) {
            continue;
        }
        auto pc     = bunch_m.getParticleContainer(i);
        auto rootPc = bunch_m.getParticleContainer(bunch_m.getPcRoot(i));
        if (pc && rootPc) {
            pc->copyReferenceOf(*rootPc);
        }
    }
}

void BunchReference::updateReferenceParticles(const bool record) {
    const double dt = std::min(bunch_m.getT(), bunch_m.getdT());

    const size_t n = bunch_m.getNumParticleContainers();
    for (size_t i = 0; i < n; ++i) {
        // A decay daughter container has no reference particle of its own. Its root keeps
        // moving while any of its daughter containers is tracked, even when the root is empty.
        if (bunch_m.isFollower(i) || !bunch_m.referenceMoves(i)) {
            continue;
        }
        auto pcPtr = bunch_m.getParticleContainer(i);
        if (!pcPtr) {
            continue;
        }
        auto& pc                         = *pcPtr;
        const Vector_t<double, 3> before = pc.getRefPartR();
        const auto end                   = referenceStep(
                pc.requireReference("BunchReference::updateReferenceParticles"),
                {pc.getRefPartR(), pc.getRefPartP()}, dt, bunch_m.getT(), record);
        pc.setRefPartR(end.position);
        pc.setRefPartP(end.momentum);
        if (end.hitMaterial) {
            *gmsg << level1 << "The reference particle hit an element" << endl;
            hitElement_m = true;
        }
        if (i < launchPlanes_m.size() && launchPlanes_m[i]
            && launchPlanes_m[i]->passedForward(before, end.position, end.momentum)) {
            pc.incrementTurns();
            *gmsg << level1 << "* Beam " << i << ": reference passed its launch plane, turn "
                  << pc.getTurns() << ", t = " << Util::getTimeString(bunch_m.getT()) << endl;
        }
    }
}

track_reference::State BunchReference::referenceStep(
        const PartData& particle, const track_reference::State& start, double dt, double endTime,
        bool record) const {
    return scheme_m.advanceReference(
            start, dt, endTime, particle.getM(), particle.getQ(),
            track_reference::beamlineFields(beamline_m),
            track_reference::beamlinePlanes(beamline_m, particle, record));
}

void BunchReference::updateRefToLabCSTrafo() {
    // Map the lab-frame reference position and momentum into the current bunch frame, then
    // move and turn the bunch frame onto them. Momentum is only rotated, not translated.
    const double bunchDT = bunch_m.getdT();
    const size_t n       = bunch_m.getNumParticleContainers();
    std::vector<CoordinateSystemTrafo> updates(n);  // identity unless the container moved
    for (size_t i = 0; i < n; ++i) {
        if (bunch_m.isFollower(i) || !bunch_m.referenceMoves(i)) {
            continue;
        }
        auto pc = bunch_m.getParticleContainer(i);
        if (pc) {
            updates[i] = pc->updateRefToLabCSTrafo(bunchDT);
        }
    }
    // Decay daughter containers take the same frame change as their root, active or not, so
    // daughters created in this step end up in the root's new frame too.
    for (size_t i = 0; i < n; ++i) {
        if (!bunch_m.isFollower(i)) {
            continue;
        }
        const size_t root = bunch_m.getPcRoot(i);
        auto pc           = bunch_m.getParticleContainer(i);
        auto rootPc       = bunch_m.getParticleContainer(root);
        if (pc && rootPc) {
            pc->followFrameOf(*rootPc, updates[root]);
        }
    }
}

void BunchReference::autophaseCavities(
        const ElementSet& elements, const PartData& particle, const Vector_t<double, 3>& position,
        const Vector_t<double, 3>& momentum, const double time, const double dt,
        const bool logVetoed) const {
    for (const auto& element : elements) {
        // A TravelingWave is an RFCavity.
        if (element->getType() != ElementType::TRAVELINGWAVE
            && element->getType() != ElementType::RFCAVITY) {
            continue;
        }
        if (!logVetoed && static_cast<const RFCavity*>(element.get())->getAutophaseVeto()) {
            continue;
        }
        CavityAutophaser autophaser(particle, element, autoPhase_m);
        autophaser.getPhaseAtMaxEnergy(
                beamline_m.transformToLocalCS(element, position),
                beamline_m.rotateToLocalCS(element, momentum), time, dt);
    }
}

void BunchReference::printInitialContainerRefs(Inform& m) const {
    const auto& particleContainers = bunch_m.getParticleContainers();
    for (size_t i = 0; i < particleContainers.size(); ++i) {
        const auto& pc = particleContainers[i];
        if (!pc) {
            m << level3 << "ParallelTrack: container " << i << " is null." << endl;
            continue;
        }
        if (pc->getTotalNum() > 0) {
            // Collective; evaluated on every rank before the rank-filtered log line.
            const double meanPz = opalx::moments::compute(*pc, Moment::MeanMomentum).meanP()(2);
            m << level3 << "ParallelTrack (container " << i << "): momentum z = " << meanPz << "\n"
              << "RefPartR (container " << i << ") = " << pc->getRefPartR() << "\n"
              << "RefPartP (container " << i << ") = " << pc->getRefPartP() << endl;
        } else {
            m << level3 << "ParallelTrack: container " << i
              << " empty; total particles = " << bunch_m.getTotalNumAllContainers() << "\n"
              << "RefPartR (container " << i << ") = " << pc->getRefPartR() << "\n"
              << "RefPartP (container " << i << ") = " << pc->getRefPartP() << endl;
        }
    }
}
