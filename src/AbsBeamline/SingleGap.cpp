//
// Class SingleGap
//   The accelerating slit of a cyclotron cavity, modelled as a plane.
//
#include "AbsBeamline/SingleGap.h"

#include "Algorithms/PartData.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Units.h"
#include "Steppers/TrackReferenceStep.h"
#include "Utilities/LogicalError.h"
#include "Utilities/OpalException.h"
#include "Utility/Inform.h"

#include <cmath>
#include <fstream>

extern Inform* gmsg;

SingleGap::SingleGap() : SingleGap("") {}

SingleGap::SingleGap(const std::string& name) : FramelessElement(name) {}

SingleGap::SingleGap(const SingleGap& right)
    : FramelessElement(right),
      profileFile_m(right.profileFile_m),
      profile_m(right.profile_m),
      voltage_m(right.voltage_m),
      omega_m(right.omega_m),
      phase_m(right.phase_m),
      width_m(right.width_m),
      rmin_m(right.rmin_m),
      rmax_m(right.rmax_m) {}

SingleGap::~SingleGap() {}

ElementType SingleGap::getType() const { return ElementType::SINGLEGAP; }

void SingleGap::setRange(double rmin, double rmax) {
    rmin_m = rmin;
    rmax_m = rmax;
}

void SingleGap::requireProfile(const std::string& where) const {
    if (profile_m.extent(0) == 0) {
        throw LogicalError(where, "\"" + getName() + "\": the profile has not been read.");
    }
}

size_t SingleGap::applyPlanes(
        const std::shared_ptr<ParticleContainer_t>& pc, const RigidTransform& toLocal,
        const StraightPath& path) {
    if (path.startR.is_allocated()) {
        throw LogicalError(
                "SingleGap::applyPlanes",
                "\"" + getName()
                        + "\": the RK4 time integrator has no drifts in which the gap could act.");
    }
    requireProfile("SingleGap::applyPlanes");
    const size_t nLocal = pc->getLocalNum();
    if (nLocal == 0) return 0;

    const PartData& reference = pc->requireReference("SingleGap::applyPlanes");
    const double mass         = reference.getM();
    const double charge       = reference.getQ();
    // local copies for kernel
    const auto profile = profile_m.view_device();
    const double volt  = voltage_m;
    const double omega = omega_m;
    const double phase = phase_m;
    const double width = width_m;
    const double rmin  = rmin_m;
    const double rmax  = rmax_m;
    const auto R       = pc->R.getView();
    const auto P       = pc->P.getView();
    const auto E       = pc->E.getView();
    const auto B       = pc->B.getView();
    const auto dt      = pc->dt.getView();
    const auto invalid = pc->InvalidMask.getView();
    size_t localMarked = 0;
    Kokkos::parallel_reduce(
            "SingleGap::applyPlanes", nLocal,
            KOKKOS_LAMBDA(const size_t i, size_t& count) {
                Vector_t<double, 3> r0, p0, end, momentum;
                path.start(i, R(i), P(i), dt(i), r0, p0);
                const Passage passage =
                        passGap(profile, volt, omega, phase, width, rmin, rmax, mass, charge,
                                toLocal.pointTo(r0), toLocal.pointTo(R(i)), toLocal.vectorTo(P(i)),
                                toLocal.vectorTo(E(i)), toLocal.vectorTo(B(i)), path.momentumAt,
                                path.duration * dt(i), path.stepEnd - path.remaining * dt(i), end,
                                momentum);
                if (passage == Passage::Changed) {
                    R(i) = toLocal.pointFrom(end);
                    P(i) = toLocal.vectorFrom(momentum);
                } else if (passage == Passage::Impossible) {
                    // Marked as ElementBase::markOutsideAperture() marks.
                    count += invalid(i) ? 0 : 1;
                    invalid(i) = true;
                }
            },
            localMarked);
    Kokkos::fence();
    return localMarked;
}

bool SingleGap::applyPlanesOnHost(
        const PartData& particle, const track_reference::Segment& segment,
        track_reference::State& end, const bool record) {
    const track_reference::State& start = segment.start;
    const double startTime              = segment.startTime;
    const double endTime                = segment.endTime;
    if (!(endTime > startTime)) return false;
    requireProfile("SingleGap::applyPlanesOnHost");

    Vector_t<double, 3> newEnd, momentum;
    const Passage passage =
            passGap(profile_m.view_host(), voltage_m, omega_m, phase_m, width_m, rmin_m, rmax_m,
                    particle.getM(), particle.getQ(), start.position, end.position, start.momentum,
                    segment.electricField, segment.magneticField, segment.momentumAt,
                    endTime - startTime, endTime, newEnd, momentum);
    if (passage == Passage::None) return false;
    if (passage == Passage::Impossible) {
        throw OpalException(
                "SingleGap::applyPlanesOnHost",
                "The reference particle cannot pass the gap \"" + getName()
                        + "\": its energy after the gap would be below its rest energy, or its "
                          "momentum would not point through the gap.");
    }

    if (record) {
        const double f    = passedFraction(start.position, end.position);
        const double time = endTime - (1.0 - f) * (endTime - startTime);
        const double kinetic =
                (std::sqrt(1.0 + dot(momentum, momentum)) - 1.0) * particle.getM() * Units::eV2MeV;
        Inform msg("SingleGap ", *gmsg);
        msg << level3 << getName() << ": passed at t = " << time << " s, kinetic energy after "
            << kinetic << " MeV" << endl;
    }
    end.position = newEnd;
    end.momentum = momentum;
    return true;
}

void SingleGap::initialise(PartBunch_t* bunch) {
    RefPartBunch_m = bunch;
    if (profileFile_m.empty()) {
        throw OpalException(
                "SingleGap::initialise", "\"" + getName() + "\" has no profile file (FMAPFN).");
    }
    profile_m = readProfile(profileFile_m);
    online_m  = true;
}

void SingleGap::getFieldExtent(double& zBegin, double& zEnd) const {
    zBegin = -0.5 * width_m;
    zEnd   = 0.5 * width_m;
}

std::optional<ApertureShape> SingleGap::getFieldMapRange() const {
    ApertureShape range;
    range.type    = ApertureType::RECTANGULAR;
    range.centreX = 0.5 * (rmin_m + rmax_m);
    range.halfX   = 0.5 * (rmax_m - rmin_m);
    range.centreY = 0.0;
    range.halfY   = getReach().value_or(defaultElementReach);
    return range;
}

Kokkos::DualView<double* [3]> SingleGap::readProfile(const std::string& file) {
    std::ifstream input(file);
    if (!input) {
        throw OpalException(
                "SingleGap::readProfile", "Cannot open the profile file \"" + file + "\".");
    }
    const auto fail = [&file]() {
        throw OpalException(
                "SingleGap::readProfile",
                "The profile file \"" + file
                        + "\" is not valid. It needs the number of points (2 to 1e6), then that "
                          "many lines u, f, df/du, all finite, with u increasing strictly from 0 "
                          "to 1, and nothing after them.");
    };
    int count = 0;
    if (!(input >> count) || count < 2 || count > 1000000) fail();
    Kokkos::DualView<double* [3]> profile("SingleGap::profile", count);
    const auto host = profile.view_host();
    for (int i = 0; i < count; ++i) {
        for (int j = 0; j < 3; ++j) {
            if (!(input >> host(i, j)) || !std::isfinite(host(i, j))) fail();
        }
        if (i > 0 && host(i, 0) <= host(i - 1, 0)) fail();
    }
    if (host(0, 0) != 0.0 || host(count - 1, 0) != 1.0) fail();
    std::string extra;
    if (input >> extra) fail();
    profile.modify<typename decltype(profile)::host_mirror_space>();
    profile.sync<typename decltype(profile)::t_dev::device_type>();
    return profile;
}
