//
// Class Monitor
//   Defines a beam position monitor.
//
#include "AbsBeamline/Monitor.h"

#include "Fields/Fieldmap.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "Steppers/TrackReferenceStep.h"
#include "Structure/LossDataSink.h"
#include "Track/RunDescription.h"
#include "Utilities/Util.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>

const double Monitor::halfLength_s = 0.005;

Monitor::Monitor() : Monitor("") {}

Monitor::Monitor(const Monitor& right)
    : FramelessElement(right),
      filename_m(right.filename_m),
      type_m(right.type_m),
      numPassages_m(0),
      rangeMin_m(right.rangeMin_m),
      rangeMax_m(right.rangeMax_m),
      asciiDump_m(right.asciiDump_m),
      computePercentiles_m(right.computePercentiles_m) {}

Monitor::Monitor(const std::string& name)
    : FramelessElement(name), filename_m(""), type_m(CollectionType::SPATIAL), numPassages_m(0) {}

Monitor::~Monitor() {}

size_t Monitor::applyPlanes(
        const std::shared_ptr<ParticleContainer_t>& pc, const RigidTransform& toLocal,
        const StraightPath& path) {
    if (!online_m || lossDs_m == nullptr || pc == nullptr || type_m != CollectionType::SPATIAL) {
        return 0;
    }

    // Count on the device first; most calls find no particle at the plane and copy nothing.
    const auto nLoc   = pc->getLocalNum();
    const auto Rview  = pc->R.getView();
    const auto Pview  = pc->P.getView();
    const auto dtview = pc->dt.getView();
    const double min  = rangeMin_m;
    const double max  = rangeMax_m;
    size_t passed     = 0;
    Kokkos::parallel_reduce(
            "Monitor::applyPlanes", nLoc,
            KOKKOS_LAMBDA(const size_t i, size_t& count) {
                Vector_t<double, 3> r0, p0;
                path.start(i, Rview(i), Pview(i), dtview(i), r0, p0);
                count += passedInRange(toLocal.pointTo(r0), toLocal.pointTo(Rview(i)), min, max)
                         >= 0.0;
            },
            passed);
    if (passed == 0) {
        return 0;
    }

    auto hR  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Rview);
    auto hP  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Pview);
    auto hdt = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), dtview);
    auto hID = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->ID.getView());
    auto hQ  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->getQView());
    auto hM  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->getMView());

    using HostVectors = Kokkos::View<ippl::Vector<double, 3>*, Kokkos::HostSpace>;
    HostVectors hStartR, hStartP;
    if (path.startR.is_allocated()) {
        hStartR = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), path.startR);
        hStartP = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), path.startP);
    }
    // The start of a drift, StraightPath::start() without start views.
    StraightPath drift;
    drift.duration = path.duration;

    const bool hasSpin = pc->hasSpin();
    HostVectors hPol;
    if (hasSpin) {
        hPol = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->Pol.getView());
    }

    const bool qmAreAttributes =
            (pc->getQMStorageMode() == ParticleContainer_t::QMStorageMode::Attributes);
    const long long turn = static_cast<long long>(pc->getTurns());

    for (size_t i = 0; i < nLoc; ++i) {
        const Vector_t<double, 3> P = hP(i);
        Vector_t<double, 3> r0, p0;
        if (hStartR.is_allocated()) {
            r0 = hStartR(i);
            p0 = hStartP(i);
        } else {
            drift.start(i, hR(i), P, hdt(i), r0, p0);
        }
        const Vector_t<double, 3> a = toLocal.pointTo(r0);
        const Vector_t<double, 3> b = toLocal.pointTo(hR(i));
        const double f              = passedInRange(a, b, min, max);
        if (f < 0.0) {
            continue;
        }

        const Vector_t<double, 3> crossingR = a + f * (b - a);
        const Vector_t<double, 3> crossingP =
                toLocal.vectorTo(Vector_t<double, 3>(p0 + f * (P - p0)));
        const double crossingTime = path.timeAt(f, hdt(i));

        const std::size_t id = static_cast<std::size_t>(hID(i));
        const double q       = qmAreAttributes ? hQ(i) : hQ(0);
        const double m       = qmAreAttributes ? hM(i) : hM(0);

        if (hasSpin) {
            const Vector_t<double, 3> pol(
                    static_cast<double>(hPol(i)[0]), static_cast<double>(hPol(i)[1]),
                    static_cast<double>(hPol(i)[2]));
            lossDs_m->addParticle(
                    OpalParticle(id, crossingR, crossingP, crossingTime, q, m, pol), turn);
        } else {
            lossDs_m->addParticle(OpalParticle(id, crossingR, crossingP, crossingTime, q, m), turn);
        }
    }
    return 0;
}

void Monitor::driftToCorrectPositionAndSave(
        const Vector_t<double, 3>& refR, const Vector_t<double, 3>& refP, const double time) {
    const std::shared_ptr<ParticleContainer_t> pc = RefPartBunch_m->getParticleContainer();
    pc->requireReferenceFrame("Monitor::driftToCorrectPositionAndSave");

    const CoordinateSystemTrafo update(
            refR, getQuaternion(refP, Vector_t<double, 3>(0.0, 0.0, 1.0)));

    const CoordinateSystemTrafo refToLocalCSTrafo =
            update * (misalignment_m * (getCSTrafoGlobal2Local() * pc->getToLabTrafo()));

    const double cBack = Physics::c * (RefPartBunch_m->getT() - time);

    auto Rview  = pc->R.getView();
    auto Pview  = pc->P.getView();
    auto IDview = pc->ID.getView();
    auto Qview  = pc->getQView();
    auto Mview  = pc->getMView();

    auto hR  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Rview);
    auto hP  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Pview);
    auto hID = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), IDview);
    auto hQ  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Qview);
    auto hM  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Mview);

    const bool hasSpin = pc->hasSpin();
    using SpinHostView = Kokkos::View<ippl::Vector<double, 3>*, Kokkos::HostSpace>;
    SpinHostView hPol;
    if (hasSpin) {
        auto Polview = pc->Pol.getView();
        hPol         = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Polview);
    }

    const auto nLoc = pc->getLocalNum();

    const bool qmAreAttributes =
            (pc->getQMStorageMode() == ParticleContainer_t::QMStorageMode::Attributes);
    const long long turn = static_cast<long long>(pc->getTurns());

    for (size_t i = 0; i < nLoc; ++i) {
        const Vector_t<double, 3> globalR = hR(i);
        const Vector_t<double, 3> globalP = hP(i);

        const Vector_t<double, 3> beta = refToLocalCSTrafo.rotateTo(Util::getBeta(globalP));

        const Vector_t<double, 3> localR = refToLocalCSTrafo.transformTo(globalR) - cBack * beta;

        const std::size_t id = static_cast<std::size_t>(hID(i));

        const double q = qmAreAttributes ? hQ(i) : hQ(0);

        const double macroMassGeV = qmAreAttributes ? hM(i) : hM(0);
        const double macroWeight  = std::abs(q) / std::abs(Physics::q_e);

        const double m = macroWeight > 0.0 ? macroMassGeV * Units::GeV2MeV / macroWeight
                                           : macroMassGeV * Units::GeV2MeV;

        if (hasSpin) {
            const Vector_t<double, 3> pol(
                    static_cast<double>(hPol(i)[0]), static_cast<double>(hPol(i)[1]),
                    static_cast<double>(hPol(i)[2]));
            lossDs_m->addParticle(OpalParticle(id, localR, globalP, time, q, m, pol), turn);
        } else {
            lossDs_m->addParticle(OpalParticle(id, localR, globalP, time, q, m), turn);
        }
    }
}

bool Monitor::applyPlanesOnHost(
        const PartData& /*particle*/, const track_reference::Segment& segment,
        track_reference::State& end, const bool record) {
    if (!record || !online_m || lossDs_m == nullptr || RefPartBunch_m == nullptr) {
        return false;
    }
    const std::shared_ptr<ParticleContainer_t> pc = RefPartBunch_m->getParticleContainer();
    const track_reference::State& start           = segment.start;
    const double f = passedInRange(start.position, end.position, rangeMin_m, rangeMax_m);
    if (!pc || f < 0.0) {
        return false;
    }

    const Vector_t<double, 3> point    = start.position + f * (end.position - start.position);
    const Vector_t<double, 3> momentum = start.momentum + f * (end.momentum - start.momentum);
    // The arithmetic of StraightPath::timeAt().
    const double time = segment.endTime - (1.0 - f) * (segment.endTime - segment.startTime);

    const CoordinateSystemTrafo labToMonitor = misalignment_m * csTrafoGlobal2Local_m;
    const Vector_t<double, 3> labPoint       = labToMonitor.transformFrom(point);
    lossDs_m->addReferenceParticle(
            labPoint, labToMonitor.rotateFrom(momentum), time,
            pc->get_sPos() + euclidean_norm(Vector_t<double, 3>(labPoint - pc->getRefPartR())),
            RefPartBunch_m->getGlobalTrackStep(), static_cast<long long>(pc->getTurns()));

    if (type_m == CollectionType::TEMPORAL) {
        driftToCorrectPositionAndSave(point, momentum, time);

        auto stats = lossDs_m->computeStatistics();
        if (!stats.empty()) {
            lossDs_m->save(numPassages_m > 0);
        }
    }

    ++numPassages_m;
    return false;
}

void Monitor::setRunValues(
        const opalx::run::OptionValues& options, const opalx::run::RunContext& /*context*/) {
    asciiDump_m          = options.asciidump;
    computePercentiles_m = options.computePercentiles;
}

void Monitor::initialise(PartBunch_t* bunch) {
    RefPartBunch_m = bunch;

    filename_m = getOutputFN();

    // A loss file of an earlier run is replaced.
    namespace fs = std::filesystem;
    const fs::path lossFileName(filename_m + ".h5");
    if (fs::exists(lossFileName)) {
        ippl::Comm->barrier();
        if (ippl::Comm->rank() == 0) {
            fs::remove(lossFileName);
        }
        ippl::Comm->barrier();
    }

    lossDs_m =
            std::make_unique<LossDataSink>(filename_m, !asciiDump_m, type_m, computePercentiles_m);
    online_m = true;
}

void Monitor::goOffline() {
    if (!lossDs_m) {
        return;
    }

    if (type_m != CollectionType::TEMPORAL) {
        lossDs_m->save(false);
    }
}

void Monitor::getFieldExtent(double& zBegin, double& zEnd) const {
    zBegin = -halfLength_s;
    zEnd   = halfLength_s;
}

std::optional<ApertureShape> Monitor::getFieldMapRange() const {
    if (!std::isfinite(rangeMin_m) || !std::isfinite(rangeMax_m)) {
        return std::nullopt;
    }
    ApertureShape range;
    range.type    = ApertureType::RECTANGULAR;
    range.centreX = 0.5 * (rangeMin_m + rangeMax_m);
    range.halfX   = 0.5 * (rangeMax_m - rangeMin_m);
    range.centreY = 0.0;
    range.halfY   = getReach().value_or(defaultElementReach);
    return range;
}

/// \todo Check switch statements over ElementType and add a MONITOR case where needed.
ElementType Monitor::getType() const { return ElementType::MONITOR; }
