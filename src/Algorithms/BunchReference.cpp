//
// Class BunchReference
//   The reference particles of the containers of a bunch: their start, the reference pass of the
//   primary beam and their advance in each step.
//
#include "Algorithms/BunchReference.h"

#include "AbsBeamline/RFCavity.h"
#include "Algorithms/CavityAutophaser.h"
#include "Algorithms/ReferenceTracer.h"
#include "Algorithms/StepSizeConfig.h"
#include "Distribution/EmittingSamplers.h"
#include "Elements/OpalBeamline.h"
#include "Moments/BeamMoments.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "Steppers/BorisPusher.h"
#include "Steppers/NumericalIntegrator.h"
#include "Utilities/OpalException.h"
#include "Utilities/Util.h"

#include <algorithm>
#include <functional>
#include <utility>

extern Inform* gmsg;

using opalx::moments::Moment;

track_reference::FieldEvaluator track_reference::beamlineFields(
        OpalBeamline& beamline, bool diagnostics) {
    return [&beamline, diagnostics](
                   const Vector_t<double, 3>& r, const Vector_t<double, 3>& p, double t,
                   bool record, Vector_t<double, 3>& electric, Vector_t<double, 3>& magnetic) {
        const ElementSet elements = beamline.getElements(r);
        const bool hit            = beamline.applyOnHost(elements, r, t, electric, magnetic);
        if (diagnostics && record) beamline.recordReference(elements, r, p, t);
        return hit;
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

    while (true) {
        autophaseCavities();

        t += bunch_m.getdT();
        bunch_m.setT(t);

        std::vector<Vector_t<double, 3>> oldRs(containers.size());
        for (size_t i = 0; i < containers.size(); ++i) {
            if (containers[i]) {
                oldRs[i] = containers[i]->getRefPartR();
            }
        }

        updateReferenceParticles();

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

void BunchReference::tracePrimary(const StepSizeConfig& stepSizes, double minTimeStep) {
    Inform m("BunchReference::tracePrimary");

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

    // The primary beam (the first container with a reference) traces its reference particle once
    // through the lattice: autophasing, element-length and reach checks.
    const size_t nContainers = bunch_m.getNumParticleContainers();
    for (size_t ci = 0; ci < nContainers; ++ci) {
        const auto& pc = bunch_m.getParticleContainer(ci);
        if (!pc || !pc->getReference() || bunch_m.isFollower(ci)) {
            continue;  // a decay daughter container follows its root's reference
        }
        ReferenceTracer tracer(
                *pc->getReference(), beamline_m, stepSizes, minTimeStep, autoPhase_m);
        ReferenceTracer::RayState start;
        start.position   = pc->getRefPartR();
        start.momentum   = pc->getRefPartP();
        start.time       = bunch_m.getT();
        start.pathLength = pc->get_sPos();
        tracer.execute(
                start, -rmin(2), ci < launchPlanes_m.size() ? launchPlanes_m[ci] : std::nullopt);
        break;  // only the primary beam
    }
    m << level4 << "Reference pass done." << endl;
    IpplTimings::stopTimer(referencePassTimer_m);
}

void BunchReference::advance() {
    Inform m("BunchReference::advance");
    if (bunch_m.getT() > 0.0) {
        updateReferenceParticles();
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
    constexpr double landingTolerance         = 1e-12;  // m
    const track_reference::LaunchPlane& plane = *launchPlanes_m[0];
    const double time                         = bunch_m.getT();
    const double behind                       = plane.distance(pc->getRefPartR());
    double step                               = dt;
    // advance() moves the reference only while referenceMoves(0) and the bunch time after the
    // step is positive; the step can pass the plane only if it starts behind it, within c * dt.
    if (bunch_m.referenceMoves(0) && time + dt > 0 && behind < 0 && -behind <= Physics::c * dt) {
        // The reference after a step of length h, with the arguments updateReferenceParticles()
        // uses once the time step is h and PartBunch::incrementT() has added it to the time.
        const auto trial = [&](const double h) {
            const double endTime = time + h;
            return referenceStep(*pc, std::min(endTime, h), endTime, false);
        };
        const track_reference::State full = trial(dt);
        double ahead                      = plane.distance(full.position);
        if (plane.passedForward(pc->getRefPartR(), full.position, full.momentum)
            && ahead > landingTolerance) {
            // Halve the bracket (shorter, step]: a step of length shorter ends behind the plane,
            // one of length step on or ahead of it.
            double shorter = 0.0;
            for (int i = 0; i < 64 && ahead > landingTolerance; ++i) {
                const double h        = 0.5 * (shorter + step);
                const double distance = time + h > 0 ? plane.distance(trial(h).position) : behind;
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

void BunchReference::updateReferenceParticles() {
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
        const auto end                   = referenceStep(pc, dt, bunch_m.getT(), true);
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
        const ParticleContainer_t& pc, double dt, double endTime, bool diagnostics) const {
    const PartData& refKick = pc.requireReference("BunchReference::referenceStep");
    return scheme_m.advanceReference(
            {pc.getRefPartR(), pc.getRefPartP()}, dt, endTime, refKick.getM(), refKick.getQ(),
            track_reference::beamlineFields(beamline_m, diagnostics));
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

void BunchReference::autophaseCavities() {
    const BorisPusher pusher;
    const PartData& ref =
            bunch_m.getParticleContainer()->requireReference("BunchReference::autophaseCavities");
    double t            = bunch_m.getT();
    Vector_t<double, 3> nextR =
            bunch_m.getParticleContainer()->getRefPartR() / (Physics::c * bunch_m.getdT());
    pusher.push(nextR, bunch_m.getParticleContainer()->getRefPartP(), bunch_m.getdT());
    nextR *= Physics::c * bunch_m.getdT();

    auto elementSet = beamline_m.getElements(nextR);
    for (auto element : elementSet) {
        // A TravelingWave is an RFCavity.
        if (element->getType() != ElementType::TRAVELINGWAVE
            && element->getType() != ElementType::RFCAVITY) {
            continue;
        }
        const RFCavity* cavity = static_cast<const RFCavity*>(element.get());
        if (!cavity->getAutophaseVeto()) {
            CavityAutophaser ap(ref, element, autoPhase_m);
            ap.getPhaseAtMaxEnergy(
                    beamline_m.transformToLocalCS(
                            element, bunch_m.getParticleContainer()->getRefPartR()),
                    beamline_m.rotateToLocalCS(
                            element, bunch_m.getParticleContainer()->getRefPartP()),
                    t, bunch_m.getdT());
        }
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
