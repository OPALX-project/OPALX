/**
 * \file TestMonitor.cpp
 * \brief Unit tests for Monitor: basic API, the particles applyPlanes() records and the
 *        reference particle applyPlanesOnHost() records.
 *
 * The records are read from the monitor's LossDataSink (private members, opened by the macro
 * below). The particles are real ParticleContainer particles; each test builds the straight segment
 * of path (StraightPath, or track_reference::Segment and the end state of the reference) and
 * the transform into the monitor's frame by hand.
 *
 * ---------------------------------------------------------------------------
 * Coverage
 * ---------------------------------------------------------------------------
 *
 * 1. Basic API: getType(), getRequiredNumberOfTimeSteps(), getFieldExtent(), collection type,
 *    and safe calls without a bunch or a sink.
 *
 * 2. applyPlanes()
 *    - a drift through the plane: point on the straight line, time, momentum unchanged
 *    - a segment that ends on the plane is recorded, the next one that starts there is not
 *    - backward motion is not recorded
 *    - point and momentum in the monitor's own frame
 *    - a segment with start views: point on the chord, interpolated momentum
 *    - each particle's own dt
 *    - a TYPE TEMPORAL monitor records no single particles
 *    - one record per particle that passed
 *    - each record carries the turn count of its container
 *    - with a range: only passages inside it and on its ends; count and rows agree
 *
 * 3. applyPlanesOnHost()
 *    - the reference row in the lab: point on the plane, momentum, time, path length, step
 *    - the same point, momentum and time as applyPlanes() for the same segment
 *    - nothing without the record flag, nothing for a segment that does not pass the plane
 *    - nothing for a passage outside the range
 *    - TYPE TEMPORAL: the bunch at the time the reference passed, with the turn count, which
 *      the reference row carries too
 *
 * 4. goOffline() writes the records when the reference never passed.
 */

#include <gtest/gtest.h>
#include <mpi.h>

#include "Ippl.h"

#define private public
#include "AbsBeamline/Monitor.h"
#include "BeamlineGeometry/Geometry.h"
#undef private

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "../TemporaryDirectory.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "Steppers/TrackReferenceStep.h"
#include "Structure/Beam.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <vector>

extern Inform* gmsg;

// ---------------------------------------------------------------------------
// Monitor of 1 cm, the length OpalMonitor gives it
// ---------------------------------------------------------------------------
class TestMonitor : public Monitor {
public:
    TestMonitor() : Monitor("test_monitor") { getGeometry().setElementLength(0.01); }

    explicit TestMonitor(const std::string& name) : Monitor(name) {
        getGeometry().setElementLength(0.01);
    }
};

// ---------------------------------------------------------------------------
// Fixture
// ---------------------------------------------------------------------------
class MonitorTest : public ::testing::Test {
protected:
    using Vec       = Vector_t<double, 3>;
    using Reference = track_reference::State;
    /// Position (m) and momentum (beta gamma) of each particle at the end of its segment.
    using State = std::vector<std::array<Vec, 2>>;

    static constexpr double eps = std::numeric_limits<double>::epsilon();
    /// End time of the segments (s).
    static constexpr double endTime = 2e-9;
    /// Time step of the particles (s).
    static constexpr double dt = 1e-10;
    /// Charge (C) and mass (GeV) of each particle.
    static constexpr double charge = 1e-15, mass = 0.938;

    static void SetUpTestSuite() {
        int argc    = 0;
        char** argv = nullptr;
        ippl::initialize(argc, argv);
        gmsg = new Inform(nullptr, -1);
    }

    static void TearDownTestSuite() {
        delete gmsg;
        gmsg = nullptr;
        ippl::finalize();
    }

    /// @brief A container with the particles at @p ends and the time steps @p dts (s).
    static std::shared_ptr<ParticleContainer_t> makeContainer(
            const State& ends, const std::vector<double>& dts) {
        ippl::Vector<int, 3> nr        = 8;
        ippl::Vector<double, 3> rmin   = -4.0;
        ippl::Vector<double, 3> rmax   = 4.0;
        ippl::Vector<double, 3> origin = rmin;
        ippl::Vector<double, 3> hr     = (rmax - rmin) / ippl::Vector<double, 3>(nr);
        std::array<bool, 3> decomp     = {true, true, true};
        ippl::NDIndex<3> domain;
        for (unsigned i = 0; i < 3; i++) {
            domain[i] = ippl::Index(nr[i]);
        }
        Mesh_t<3> mesh(domain, hr, origin);
        FieldLayout_t<3> fl(MPI_COMM_WORLD, domain, decomp, true);
        auto pc = std::make_shared<ParticleContainer_t>(mesh, fl);
        pc->setQ(charge);
        pc->setM(mass);

        pc->createParticles(ends.size());
        auto R = pc->R.getHostMirror(), P = pc->P.getHostMirror();
        auto timeSteps = pc->dt.getHostMirror();
        for (size_t i = 0; i < ends.size(); ++i) {
            R(i)         = ends[i][0];
            P(i)         = ends[i][1];
            timeSteps(i) = dts[i];
        }
        Kokkos::deep_copy(pc->R.getView(), R);
        Kokkos::deep_copy(pc->P.getView(), P);
        Kokkos::deep_copy(pc->dt.getView(), timeSteps);
        return pc;
    }

    /// @brief A container with the particles at @p ends, each with the time step dt.
    static std::shared_ptr<ParticleContainer_t> makeContainer(const State& ends) {
        return makeContainer(ends, std::vector<double>(ends.size(), dt));
    }

    /// @brief The particle ids of @p pc, in particle order.
    static std::vector<int64_t> ids(const ParticleContainer_t& pc) {
        const auto id = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.ID.getView());
        std::vector<int64_t> out(pc.getLocalNum());
        for (size_t i = 0; i < out.size(); ++i)
            out[i] = static_cast<int64_t>(id(i));
        return out;
    }

    /**
     * @brief A bunch of one beam whose particles are at @p ends; the frame of the particles is
     *        the lab.
     */
    static std::unique_ptr<PartBunch_t> makeBunch(const State& ends) {
        const auto beam = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
        auto bunch      = std::make_unique<PartBunch_t>(
                std::vector{opalx::test::bunchBeam(*beam, 8, charge, mass)},
                opalx::spacecharge::CartesianDomainConfig3D{});
        auto& pc = *bunch->getParticleContainer();
        if (!ends.empty()) pc.createParticles(ends.size());
        auto R = pc.R.getHostMirror(), P = pc.P.getHostMirror();
        for (size_t i = 0; i < ends.size(); ++i) {
            R(i) = ends[i][0];
            P(i) = ends[i][1];
        }
        Kokkos::deep_copy(pc.R.getView(), R);
        Kokkos::deep_copy(pc.P.getView(), P);
        bunch->resetPcActive();
        return bunch;
    }

    /**
     * @brief A TYPE @p type monitor named @p name that is online and has a sink, as after
     *        initialise() with @p bunch.
     */
    static std::unique_ptr<TestMonitor> makeMonitor(
            CollectionType type = CollectionType::SPATIAL, PartBunch_t* bunch = nullptr,
            const std::string& name = "test_monitor") {
        auto monitor = std::make_unique<TestMonitor>(name);
        monitor->setCollectionType(type);
        monitor->initialise(bunch);
        return monitor;
    }

    /// @brief Place @p monitor shifted and tilted in the lab, then misaligned; returns the
    ///        transform from the lab to its frame.
    static CoordinateSystemTrafo place(Monitor& monitor) {
        monitor.setCSTrafoGlobal2Local(CoordinateSystemTrafo(
                Vec(0.03, -0.02, 0.15), getQuaternion(Vec(0.1, 0.05, 1.0), Vec(0, 0, 1))));
        monitor.setMisalignment(CoordinateSystemTrafo(Vec(1e-3, -2e-3, 0.01), Quaternion()));
        return monitor.getMisalignment() * monitor.getCSTrafoGlobal2Local();
    }

    /// @brief What @p monitor has recorded.
    static const std::vector<OpalParticle>& records(const Monitor& monitor) {
        return monitor.lossDs_m->particles_m;
    }

    /// @brief How far a particle with momentum @p p moves along z in the time @p time (s) (m).
    static double driftZ(const Vec& p, double time) {
        return Physics::c * time * p(2) / std::sqrt(1 + dot(p, p));
    }

    /**
     * @brief Expect @p record to be the passage of the plane by a particle that drifts with
     *        momentum @p p over the time @p time (s) to @p b at endTime, all in the monitor's
     *        frame: the point b - (b_z / p_z) p and the time endTime - b_z / v_z within the
     *        rounding of a few operations, and the momentum @p p bit for bit.
     */
    static void expectDriftPassage(
            const OpalParticle& record, const Vec& b, const Vec& p, double time) {
        const double gamma                = std::sqrt(1 + dot(p, p));
        const std::array<double, 3> point = {record.getX(), record.getY(), record.getZ()};
        for (unsigned d = 0; d < 3; ++d) {
            const double length = Physics::c * time * p(d) / gamma;
            EXPECT_NEAR(
                    point[d], b(d) - b(2) / p(2) * p(d),
                    4 * eps * (std::abs(b(d)) + std::abs(length)))
                    << d;
            EXPECT_EQ(record.getP()(d), p(d)) << d;
        }
        EXPECT_NEAR(
                record.getTime(), endTime - b(2) * gamma / (Physics::c * p(2)), 4 * eps * endTime);
    }

    /// The half drift after the kick of every particle's own dt, in a step that ends at @p end.
    static StraightPath halfDriftEndingAt(double end) {
        StraightPath path;
        path.stepEnd    = end;
        path.remaining  = 0.0;
        path.duration   = 0.5;
        path.momentumAt = 1.0;
        return path;
    }

    /// The segment of the reference's path from @p start at @p startTime to @p endTime (s), with
    /// no fields.
    static track_reference::Segment segment(
            const Reference& start, double startTime, double endTime) {
        track_reference::Segment out;
        out.start     = start;
        out.startTime = startTime;
        out.endTime   = endTime;
        return out;
    }

    /// A half drift of every particle's own dt, ending at endTime.
    const StraightPath halfDrift_m = halfDriftEndingAt(endTime);
    /// The particle handed to applyPlanesOnHost(): a proton (eV); the monitor does not read it.
    const PartData particle_m{1.0, 9.382720813e8, 1e8};
};

// ---------------------------------------------------------------------------
// Basic API
// ---------------------------------------------------------------------------
TEST_F(MonitorTest, GetType) {
    TestMonitor monitor;

    EXPECT_EQ(monitor.getType(), ElementType::MONITOR);
}

TEST_F(MonitorTest, RequiredNumberOfTimeStepsIsZero) {
    TestMonitor monitor;

    EXPECT_EQ(monitor.getRequiredNumberOfTimeSteps(), 0);
}

TEST_F(MonitorTest, GetFieldExtendUsesMonitorHalfLength) {
    TestMonitor monitor;

    double zBegin = 0.0;
    double zEnd   = 0.0;

    monitor.getFieldExtent(zBegin, zEnd);

    EXPECT_DOUBLE_EQ(zBegin, -0.005);
    EXPECT_DOUBLE_EQ(zEnd, 0.005);
}

// ---------------------------------------------------------------------------
// Collection type bookkeeping
// ---------------------------------------------------------------------------
TEST_F(MonitorTest, DefaultCollectionTypeIsSpatial) {
    TestMonitor monitor;

    EXPECT_EQ(monitor.type_m, CollectionType::SPATIAL);
}

TEST_F(MonitorTest, SetCollectionTypeUpdatesCollectionMode) {
    TestMonitor monitor;

    monitor.setCollectionType(CollectionType::TEMPORAL);

    EXPECT_EQ(monitor.type_m, CollectionType::TEMPORAL);

    monitor.setCollectionType(CollectionType::SPATIAL);

    EXPECT_EQ(monitor.type_m, CollectionType::SPATIAL);
}

// ---------------------------------------------------------------------------
// Safe early returns
// ---------------------------------------------------------------------------
TEST_F(MonitorTest, ApplyPlanesWithoutParticleContainerIsSafe) {
    const auto monitor = makeMonitor();

    EXPECT_NO_THROW(monitor->applyPlanes(nullptr, RigidTransform{}, halfDrift_m));
    EXPECT_TRUE(records(*monitor).empty());
}

TEST_F(MonitorTest, ReferenceWithoutReferenceBunchIsNotRecorded) {
    const auto monitor = makeMonitor();
    Reference end{Vec(0.0, 0.0, 0.01), Vec(0.0, 0.0, 0.1)};

    EXPECT_FALSE(monitor->applyPlanesOnHost(
            particle_m, segment({Vec(0.0, 0.0, -0.01), end.momentum}, 0.0, dt), end, true));
    EXPECT_TRUE(monitor->lossDs_m->RefPartR_m.empty());
    EXPECT_EQ(monitor->numPassages_m, 0u);
}

TEST_F(MonitorTest, FieldOnlyApplyOverloadLeavesFieldsUnchanged) {
    TestMonitor monitor;

    Vector_t<double, 3> R(0.0);
    Vector_t<double, 3> P(0.0);

    Vector_t<double, 3> E(0.0);
    E(0) = 1.0;
    E(1) = 2.0;
    E(2) = 3.0;

    Vector_t<double, 3> B(0.0);
    B(0) = 4.0;
    B(1) = 5.0;
    B(2) = 6.0;

    monitor.applyOnHost(R, 0.0, E, B);

    EXPECT_DOUBLE_EQ(E(0), 1.0);
    EXPECT_DOUBLE_EQ(E(1), 2.0);
    EXPECT_DOUBLE_EQ(E(2), 3.0);

    EXPECT_DOUBLE_EQ(B(0), 4.0);
    EXPECT_DOUBLE_EQ(B(1), 5.0);
    EXPECT_DOUBLE_EQ(B(2), 6.0);
}

TEST_F(MonitorTest, GoOfflineWithoutLossDataSinkIsSafe) {
    TestMonitor monitor;

    EXPECT_NO_THROW(monitor.goOffline());
}

// ---------------------------------------------------------------------------
// Particles that pass the plane (applyPlanes)
// ---------------------------------------------------------------------------

// Each particle ends its half drift the given fraction of the drift's z length beyond the plane.
TEST_F(MonitorTest, RecordsADriftCrossingExactly) {
    State ends = {
            {Vec(1e-3, -2e-3, 0.3), Vec(0.02, -0.01, 0.1)},
            {Vec(-4e-3, 1e-3, 0.9), Vec(-0.05, 0.03, 0.5)},
            {Vec(0.0, 5e-4, 0.05), Vec(0.0, 0.0, 2.0)}};
    for (auto& [r, p] : ends)
        r(2) *= driftZ(p, 0.5 * dt);
    const auto pc      = makeContainer(ends);
    const auto monitor = makeMonitor();

    monitor->applyPlanes(pc, RigidTransform{}, halfDrift_m);

    const auto& recorded = records(*monitor);
    ASSERT_EQ(recorded.size(), ends.size());
    for (size_t i = 0; i < ends.size(); ++i) {
        SCOPED_TRACE(i);
        EXPECT_EQ(recorded[i].getId(), ids(*pc)[i]);
        EXPECT_EQ(recorded[i].getCharge(), charge);
        EXPECT_EQ(recorded[i].getMass(), mass);
        EXPECT_FALSE(recorded[i].hasPol());
        expectDriftPassage(recorded[i], ends[i][0], ends[i][1], 0.5 * dt);
    }
}

// The first segment ends exactly on the plane. The second ends where StraightPath::start() puts
// its start exactly on the plane, as the next half drift of the same particle would.
TEST_F(MonitorTest, RecordsALandingOnThePlaneOnce) {
    const Vec p(0.01, -0.02, 0.2);
    Vec r0, p0;
    halfDrift_m.start(0, Vec(0.0), p, dt, r0, p0);
    const State first = {{Vec(1e-3, 2e-3, 0.0), p}}, second = {{Vec(1e-3, 2e-3, -r0(2)), p}};
    halfDrift_m.start(0, second[0][0], p, dt, r0, p0);
    ASSERT_EQ(r0(2), 0.0);
    const auto monitor = makeMonitor();

    monitor->applyPlanes(makeContainer(first), RigidTransform{}, halfDrift_m);
    ASSERT_EQ(records(*monitor).size(), 1u);
    EXPECT_EQ(records(*monitor)[0].getZ(), 0.0);
    EXPECT_EQ(records(*monitor)[0].getTime(), endTime);

    monitor->applyPlanes(
            makeContainer(second), RigidTransform{}, halfDriftEndingAt(endTime + 0.5 * dt));
    EXPECT_EQ(records(*monitor).size(), 1u);
}

// Ends given as fractions of the drift's z length, which is negative here: the first particle
// passes the plane backward, the second lands on it from z > 0; the third moves along it.
TEST_F(MonitorTest, DoesNotRecordBackwardCrossings) {
    const Vec back(0.01, 0.0, -0.1);
    const double length = driftZ(back, 0.5 * dt);
    const State ends    = {
            {Vec(0.0, 0.0, 0.3 * length), back},
            {Vec(0.0, 0.0, 0.0), back},
            {Vec(1e-3, 0.0, -1e-3), Vec(0.1, 0.0, 0.0)}};
    const auto monitor = makeMonitor();

    monitor->applyPlanes(makeContainer(ends), RigidTransform{}, halfDrift_m);

    EXPECT_TRUE(records(*monitor).empty());
}

// The monitor's frame is shifted by more than the particles' offsets and tilted against the
// frame of the particles. Ends and momenta are given in the monitor's frame; they are stored in
// the other frame and come back with the rounding of the transforms there and back, below
// 1e-16 m and 1e-16 |p|. A wrong frame is off by millimetres.
TEST_F(MonitorTest, RecordsInItsOwnFrame) {
    const CoordinateSystemTrafo toLocal(
            Vec(0.008, -0.006, -0.1), getQuaternion(Vec(0.01, -0.02, 1.0), Vec(0, 0, 1)));
    State local = {
            {Vec(1e-3, -2e-3, 0.4), Vec(0.02, -0.01, 0.1)},
            {Vec(3e-3, 1e-3, 0.8), Vec(-0.03, 0.02, 0.3)}};
    State stored;
    for (auto& [r, p] : local) {
        r(2) *= driftZ(p, 0.5 * dt);
        stored.push_back({toLocal.transformFrom(r), toLocal.rotateFrom(p)});
    }
    const auto monitor = makeMonitor();

    monitor->applyPlanes(makeContainer(stored), toLocal.rigid(), halfDrift_m);

    const auto& recorded = records(*monitor);
    ASSERT_EQ(recorded.size(), local.size());
    for (size_t i = 0; i < local.size(); ++i) {
        const auto& [b, p] = local[i];
        const double vz    = driftZ(p, 1.0);
        EXPECT_NEAR(recorded[i].getX(), b(0) - b(2) / p(2) * p(0), 1e-15) << i;
        EXPECT_NEAR(recorded[i].getY(), b(1) - b(2) / p(2) * p(1), 1e-15) << i;
        EXPECT_NEAR(recorded[i].getZ(), 0.0, 1e-15) << i;
        EXPECT_NEAR(recorded[i].getTime(), endTime - b(2) / vz, 1e-15 / vz) << i;
        for (unsigned d = 0; d < 3; ++d)
            EXPECT_NEAR(recorded[i].getP()(d), p(d), 1e-15) << i << " " << d;
    }
}

// An RK4 step hands over its start states. The first particle passes the plane at
// f = 0.004 / 0.01 = 0.4 of the chord from start to end; the second starts beyond it.
TEST_F(MonitorTest, InterpolatesASegmentWithStartViews) {
    const State starts = {
            {Vec(1e-3, 2e-3, -0.004), Vec(0.01, 0.0, 0.1)},
            {Vec(0.0, 0.0, 0.001), Vec(0.0, 0.0, 0.1)}};
    const State ends = {
            {Vec(1.5e-3, 1.9e-3, 0.006), Vec(0.03, -0.01, 0.12)},
            {Vec(0.0, 0.0, 0.004), Vec(0.0, 0.0, 0.1)}};
    StraightPath path;
    path.stepEnd      = endTime;
    path.duration     = 1.0;
    path.momentumAt   = 1.0;
    path.startR       = Kokkos::View<Vec*>("startR", starts.size());
    path.startP       = Kokkos::View<Vec*>("startP", starts.size());
    const auto startR = Kokkos::create_mirror_view(path.startR);
    const auto startP = Kokkos::create_mirror_view(path.startP);
    for (size_t i = 0; i < starts.size(); ++i) {
        startR(i) = starts[i][0];
        startP(i) = starts[i][1];
    }
    Kokkos::deep_copy(path.startR, startR);
    Kokkos::deep_copy(path.startP, startP);
    const auto monitor = makeMonitor();

    monitor->applyPlanes(makeContainer(ends), RigidTransform{}, path);

    const auto& recorded = records(*monitor);
    ASSERT_EQ(recorded.size(), 1u);
    const std::array<double, 3> point = {
            recorded[0].getX(), recorded[0].getY(), recorded[0].getZ()};
    const Vec expectedR(1.2e-3, 1.96e-3, 0.0), expectedP(0.018, -0.004, 0.108);
    for (unsigned d = 0; d < 3; ++d) {
        EXPECT_NEAR(point[d], expectedR(d), 4 * eps * 0.01) << d;
        EXPECT_NEAR(recorded[0].getP()(d), expectedP(d), 4 * eps * 0.12) << d;
    }
    EXPECT_NEAR(recorded[0].getTime(), endTime - 0.6 * dt, 4 * eps * endTime);
}

// Particles 1 and 2 have the time step 0.3 dt of a particle emitted in the step, so their half
// drift is 0.3 times as long. Particles 0 and 1 end 0.1 of the full half drift beyond the plane:
// both pass it at the same point and time. Particle 2 ends 0.5 of it beyond the plane and
// started beyond it; it would pass with the bunch's dt.
TEST_F(MonitorTest, UsesTheOwnDtOfAnEmittedParticle) {
    const Vec p(0.01, 0.0, 0.1);
    const double length = driftZ(p, 0.5 * dt);
    const State ends    = {
            {Vec(0.0, 0.0, 0.1 * length), p},
            {Vec(0.0, 0.0, 0.1 * length), p},
            {Vec(0.0, 0.0, 0.5 * length), p}};
    const auto monitor = makeMonitor();

    monitor->applyPlanes(
            makeContainer(ends, {dt, 0.3 * dt, 0.3 * dt}), RigidTransform{}, halfDrift_m);

    const auto& recorded = records(*monitor);
    ASSERT_EQ(recorded.size(), 2u);
    expectDriftPassage(recorded[0], ends[0][0], p, 0.5 * dt);
    expectDriftPassage(recorded[1], ends[1][0], p, 0.15 * dt);
}

// Proves that a particle emitted in the step and passing the plane in its first half drift is
// recorded at the point between its birth point and its position, at t_b + f dt_i / 2.
// Particle 0 was born at t_b = endTime - dt_i with dt_i = 0.3 dt, at z = -0.4 of its half drift,
// and placed half drifted from there, as EmissionStart::HalfDrifted does; it passes at f = 0.4.
// Particle 1 has the bunch's dt and passes at f = 0.5, at endTime - dt + dt / 4.
TEST_F(MonitorTest, RecordsAnEmittedParticleOnItsFirstHalfDrift) {
    const Vec p(0.02, -0.01, 0.1);
    const double gamma                  = std::sqrt(1 + dot(p, p));
    const std::vector<double> dts       = {0.3 * dt, dt};
    const std::vector<double> fractions = {0.4, 0.5};
    State births, ends;
    for (size_t i = 0; i < dts.size(); ++i) {
        const Vec drift = (0.5 * Physics::c * dts[i] / gamma) * p;
        births.push_back({Vec(1e-3, -2e-3, -fractions[i] * drift(2)), p});
        ends.push_back({births[i][0] + drift, p});
    }
    StraightPath firstHalf;
    firstHalf.stepEnd    = endTime;
    firstHalf.remaining  = 0.5;
    firstHalf.duration   = 0.5;
    firstHalf.momentumAt = 0.0;
    const auto monitor   = makeMonitor();

    monitor->applyPlanes(makeContainer(ends, dts), RigidTransform{}, firstHalf);

    const auto& recorded = records(*monitor);
    ASSERT_EQ(recorded.size(), dts.size());
    for (size_t i = 0; i < dts.size(); ++i) {
        SCOPED_TRACE(i);
        const Vec& birth = births[i][0];
        const Vec point  = birth - birth(2) / p(2) * p;
        EXPECT_NEAR(recorded[i].getX(), point(0), 1e-17);
        EXPECT_NEAR(recorded[i].getY(), point(1), 1e-17);
        EXPECT_NEAR(recorded[i].getZ(), 0.0, 1e-17);
        const double birthTime = endTime - dts[i];
        EXPECT_NEAR(
                recorded[i].getTime(), birthTime + fractions[i] * 0.5 * dts[i], 4 * eps * endTime);
        for (unsigned d = 0; d < 3; ++d)
            EXPECT_EQ(recorded[i].getP()(d), p(d)) << d;
    }
}

TEST_F(MonitorTest, TemporalMonitorRecordsNoSingleCrossings) {
    const Vec p(0.0, 0.0, 0.1);
    const State ends   = {{Vec(0.0, 0.0, 0.5 * driftZ(p, 0.5 * dt)), p}};
    const auto monitor = makeMonitor(CollectionType::TEMPORAL);

    monitor->applyPlanes(makeContainer(ends), RigidTransform{}, halfDrift_m);

    EXPECT_TRUE(records(*monitor).empty());
}

// Particles around the plane moving in all directions; the ones that passed, found here with
// StraightPath::start() on the host, are recorded once each.
TEST_F(MonitorTest, CountsAndRecordsAgree) {
    const size_t n = 300;
    State ends(n);
    for (size_t i = 0; i < n; ++i) {
        const double k = static_cast<double>(i);
        ends[i]        = {
                Vec(1e-3 * std::cos(3 * k), 0.0, 1e-3 * std::sin(1.3 * k)),
                Vec(0.01 * std::sin(k), 0.01 * std::cos(k), 0.1 * std::sin(0.7 * k))};
    }
    const auto pc      = makeContainer(ends);
    const auto monitor = makeMonitor();

    monitor->applyPlanes(pc, RigidTransform{}, halfDrift_m);

    std::map<int64_t, int> expected, recorded;
    for (size_t i = 0; i < n; ++i) {
        Vec r0, p0;
        halfDrift_m.start(i, ends[i][0], ends[i][1], dt, r0, p0);
        if (r0(2) < 0.0 && ends[i][0](2) >= 0.0) expected[ids(*pc)[i]] = 1;
    }
    for (const auto& record : records(*monitor))
        ++recorded[record.getId()];
    EXPECT_GT(expected.size(), n / 10);
    EXPECT_LT(expected.size(), n / 2);
    EXPECT_EQ(recorded, expected);
}

// Proves that a monitor with the range -0.1 m <= x <= 0.2 m records the particles that pass inside
// it and on both ends, at any y, and not those outside; one without a range records all of them.
// The particles move along z only, so each passes the plane at the x where it ends.
TEST_F(MonitorTest, RangeRecordsInsideAndOnBothEnds) {
    const Vec p(0.0, 0.0, 0.1);
    const double z              = 0.5 * driftZ(p, 0.5 * dt);
    const std::vector<double> x = {-0.2, -0.1, 0.05, 0.2, 0.3, -0.1000001, 0.2000001};
    State ends;
    for (const double xi : x)
        ends.push_back({Vec(xi, 3.0, z), p});
    const auto pc      = makeContainer(ends);
    const auto plain   = makeMonitor();
    const auto limited = makeMonitor();
    limited->setRange(-0.1, 0.2);

    plain->applyPlanes(pc, RigidTransform{}, halfDrift_m);
    limited->applyPlanes(pc, RigidTransform{}, halfDrift_m);

    EXPECT_EQ(records(*plain).size(), x.size());
    std::vector<double> recorded;
    for (const auto& record : records(*limited))
        recorded.push_back(record.getX());
    EXPECT_EQ(recorded, (std::vector<double>{-0.1, 0.05, 0.2}));
}

// Proves that the device count and the host rows of a monitor with a range agree: the same
// particles as in CountsAndRecordsAgree, recorded once each if they passed at -0.5 mm <= x <=
// 0.8 mm, found here on the host.
TEST_F(MonitorTest, RangeCountsAndRecordsAgree) {
    const size_t n = 300;
    State ends(n);
    for (size_t i = 0; i < n; ++i) {
        const double k = static_cast<double>(i);
        ends[i]        = {
                Vec(1e-3 * std::cos(3 * k), 0.0, 1e-3 * std::sin(1.3 * k)),
                Vec(0.01 * std::sin(k), 0.01 * std::cos(k), 0.1 * std::sin(0.7 * k))};
    }
    const auto pc      = makeContainer(ends);
    const auto monitor = makeMonitor();
    monitor->setRange(-5e-4, 8e-4);

    monitor->applyPlanes(pc, RigidTransform{}, halfDrift_m);

    std::map<int64_t, int> expected, recorded;
    size_t passed = 0;
    for (size_t i = 0; i < n; ++i) {
        Vec r0, p0;
        halfDrift_m.start(i, ends[i][0], ends[i][1], dt, r0, p0);
        const Vec& b = ends[i][0];
        if (!(r0(2) < 0.0 && b(2) >= 0.0)) continue;
        ++passed;
        const double x = r0(0) + -r0(2) / (b(2) - r0(2)) * (b(0) - r0(0));
        if (x >= -5e-4 && x <= 8e-4) expected[ids(*pc)[i]] = 1;
    }
    for (const auto& record : records(*monitor))
        ++recorded[record.getId()];
    EXPECT_GT(expected.size(), passed / 4);
    EXPECT_LT(expected.size(), passed);
    EXPECT_EQ(recorded, expected);
}

// Proves that a reference passage outside the range is neither recorded nor counted, and one
// inside it is.
TEST_F(MonitorTest, ReferenceOutsideTheRangeIsNotRecorded) {
    const auto bunch   = makeBunch({});
    const auto monitor = makeMonitor(CollectionType::SPATIAL, bunch.get());
    monitor->setRange(-0.1, 0.2);
    const Vec p(0.0, 0.0, 0.1);

    Reference outside{Vec(0.3, 0.0, 0.006), p};
    monitor->applyPlanesOnHost(
            particle_m, segment({Vec(0.3, 0.0, -0.004), p}, endTime - dt, endTime), outside, true);
    EXPECT_TRUE(monitor->lossDs_m->RefPartR_m.empty());
    EXPECT_EQ(monitor->numPassages_m, 0u);

    Reference inside{Vec(0.1, 0.0, 0.006), p};
    monitor->applyPlanesOnHost(
            particle_m, segment({Vec(0.1, 0.0, -0.004), p}, endTime - dt, endTime), inside, true);
    ASSERT_EQ(monitor->lossDs_m->RefPartR_m.size(), 1u);
    EXPECT_DOUBLE_EQ(monitor->lossDs_m->RefPartR_m[0](0), 0.1);
    EXPECT_EQ(monitor->numPassages_m, 1u);
}

// Proves that each record carries the turn count of its container when the particle passes: 0 on
// the first passage, 2 on the second, after two incrementTurns().
TEST_F(MonitorTest, RecordsCarryTheTurnCountOfTheirContainer) {
    const Vec p(0.0, 0.0, 0.1);
    const State ends   = {{Vec(0.0, 0.0, 0.5 * driftZ(p, 0.5 * dt)), p}};
    const auto pc      = makeContainer(ends);
    const auto monitor = makeMonitor();

    monitor->applyPlanes(pc, RigidTransform{}, halfDrift_m);
    pc->incrementTurns();
    pc->incrementTurns();
    monitor->applyPlanes(pc, RigidTransform{}, halfDrift_m);

    EXPECT_EQ(monitor->lossDs_m->turns_m, (std::vector<h5_int64_t>{0, 2}));
}

// Proves that goOffline() writes the records of particles that passed while the reference never
// passed the monitor: one H5 step with both records.
TEST_F(MonitorTest, GoOfflineWritesRecordsWithoutAReferencePassage) {
    const Vec p(0.0, 0.0, 0.1);
    const State ends = {
            {Vec(0.0, 0.0, 0.5 * driftZ(p, 0.5 * dt)), p},
            {Vec(1e-3, 0.0, 0.2 * driftZ(p, 0.5 * dt)), p}};
    opalx::test::TemporaryDirectory directory("opalx-monitor-offline");
    const std::string fileName = (directory.path() / "monitor.h5").string();
    TestMonitor monitor;
    monitor.setOutputFN(fileName);
    monitor.initialise(nullptr);

    monitor.applyPlanes(makeContainer(ends), RigidTransform{}, halfDrift_m);
    ASSERT_EQ(monitor.numPassages_m, 0u);
    monitor.goOffline();

    const h5_file_t file = H5OpenFile(fileName.c_str(), H5_O_RDONLY, H5_PROP_DEFAULT);
    ASSERT_NE(file, static_cast<h5_file_t>(H5_ERR));
    EXPECT_EQ(H5GetNumSteps(file), 1);
    H5SetStep(file, 0);
    EXPECT_EQ(H5PartGetNumParticles(file), static_cast<h5_ssize_t>(ends.size()));
    H5CloseFile(file);
}

// ---------------------------------------------------------------------------
// The reference particle (applyPlanesOnHost)
// ---------------------------------------------------------------------------

// A segment of the reference's path in the frame of a shifted, tilted and misaligned monitor, with
// a kick between its ends (as an RK4 step): it passes the plane at f = 0.004 / 0.01 = 0.4. The
// stored reference of the bunch, the start of the step, lies 2 cm before the plane. The row is in
// the lab, where the transforms round positions near 0.15 m below 1e-16 m; a wrong frame is off
// by millimetres.
TEST_F(MonitorTest, RecordsTheReferenceInTheLab) {
    const auto bunch                      = makeBunch({});
    const auto monitor                    = makeMonitor(CollectionType::SPATIAL, bunch.get());
    const CoordinateSystemTrafo toMonitor = place(*monitor);
    const Vec stepStart(1e-3, 2e-3, -0.02);
    auto& pc = *bunch->getParticleContainer();
    pc.setRefPartR(toMonitor.transformFrom(stepStart));
    pc.set_sPos(2.5);
    bunch->setGlobalTrackStep(7);

    const Reference start{Vec(1e-3, 2e-3, -0.004), Vec(0.01, 0.0, 0.1)};
    Reference end{Vec(1.5e-3, 1.9e-3, 0.006), Vec(0.03, -0.01, 0.12)};
    const Reference before = end;
    EXPECT_FALSE(monitor->applyPlanesOnHost(particle_m, segment(start, 1e-9, 1.1e-9), end, true));
    for (unsigned d = 0; d < 3; ++d) {
        EXPECT_EQ(end.position(d), before.position(d));
        EXPECT_EQ(end.momentum(d), before.momentum(d));
    }

    const LossDataSink& sink = *monitor->lossDs_m;
    ASSERT_EQ(sink.RefPartR_m.size(), 1u);
    const Vec point(1.2e-3, 1.96e-3, 0.0), momentum(0.018, -0.004, 0.108);
    const Vec labPoint    = toMonitor.transformFrom(point),
              labMomentum = toMonitor.rotateFrom(momentum);
    for (unsigned d = 0; d < 3; ++d) {
        EXPECT_NEAR(sink.RefPartR_m[0](d), labPoint(d), 1e-15) << d;
        EXPECT_NEAR(sink.RefPartP_m[0](d), labMomentum(d), 1e-15) << d;
    }
    EXPECT_NEAR(toMonitor.transformTo(sink.RefPartR_m[0])(2), 0.0, 1e-15);
    EXPECT_NEAR(sink.refTime_m[0], 1.04e-9, 4 * eps * 1.1e-9);
    EXPECT_NEAR(sink.spos_m[0], 2.5 + euclidean_norm(Vec(point - stepStart)), 4 * eps * 2.5);
    EXPECT_EQ(sink.globalTrackStep_m[0], 7);
    EXPECT_EQ(monitor->numPassages_m, 1u);
    EXPECT_TRUE(records(*monitor).empty());
}

// A particle and the reference take the same half drift through the plane of a shifted and tilted
// monitor; the host gets the start that StraightPath::start() gives the particle, both in the
// monitor's frame. dt and the end time are powers of two, so the host's endTime - startTime is
// the particle's dt / 2 exactly. Both rows then come from the same operations: the particle's row
// (monitor frame), taken to the lab with the monitor's transform, is the reference row bit for
// bit.
TEST_F(MonitorTest, RecordsTheSameOnHostAndDevice) {
    const double step = std::ldexp(1.0, -33), stepEnd = std::ldexp(1.0, -29);
    const StraightPath drift              = halfDriftEndingAt(stepEnd);
    const auto bunch                      = makeBunch({});
    const auto monitor                    = makeMonitor(CollectionType::SPATIAL, bunch.get());
    const CoordinateSystemTrafo toMonitor = place(*monitor);
    const RigidTransform toLocal          = toMonitor.rigid();
    const Vec localP(0.02, -0.01, 0.1);
    const Vec r = toMonitor.transformFrom(Vec(1e-3, -2e-3, 0.3 * driftZ(localP, 0.5 * step)));
    const Vec p = toMonitor.rotateFrom(localP);

    monitor->applyPlanes(makeContainer({{r, p}}, {step}), toLocal, drift);
    Vec r0, p0;
    drift.start(0, r, p, step, r0, p0);
    Reference end{toLocal.pointTo(r), toLocal.vectorTo(p)};
    monitor->applyPlanesOnHost(
            particle_m,
            segment({toLocal.pointTo(r0), toLocal.vectorTo(p0)}, stepEnd - 0.5 * step, stepEnd),
            end, true);

    ASSERT_EQ(records(*monitor).size(), 1u);
    ASSERT_EQ(monitor->lossDs_m->RefPartR_m.size(), 1u);
    const OpalParticle& particle = records(*monitor)[0];
    const Vec particleR =
            toMonitor.transformFrom(Vec(particle.getX(), particle.getY(), particle.getZ()));
    const Vec particleP = toMonitor.rotateFrom(particle.getP());
    for (unsigned d = 0; d < 3; ++d) {
        EXPECT_EQ(monitor->lossDs_m->RefPartR_m[0](d), particleR(d)) << d;
        EXPECT_EQ(monitor->lossDs_m->RefPartP_m[0](d), particleP(d)) << d;
    }
    EXPECT_EQ(monitor->lossDs_m->refTime_m[0], particle.getTime());
}

TEST_F(MonitorTest, NothingRecordedWithoutRecord) {
    const State ends = {{Vec(0.0, 0.0, 0.01), Vec(0.0, 0.0, 0.1)}};
    const auto bunch = makeBunch(ends);
    bunch->setT(endTime);
    for (const CollectionType type : {CollectionType::SPATIAL, CollectionType::TEMPORAL}) {
        const auto monitor = makeMonitor(type, bunch.get(), "");
        const Reference start{Vec(1e-3, 2e-3, -0.004), Vec(0.01, 0.0, 0.1)};
        Reference end{Vec(1.5e-3, 1.9e-3, 0.006), Vec(0.01, 0.0, 0.1)};

        EXPECT_FALSE(monitor->applyPlanesOnHost(
                particle_m, segment(start, endTime - dt, endTime), end, false));
        EXPECT_TRUE(monitor->lossDs_m->RefPartR_m.empty());
        EXPECT_TRUE(records(*monitor).empty());
        EXPECT_EQ(monitor->numPassages_m, 0u);
    }
}

// A segment backward through the plane, one that ends before it and one that starts on it.
TEST_F(MonitorTest, ReferenceThatDoesNotPassIsNotRecorded) {
    const auto bunch   = makeBunch({});
    const auto monitor = makeMonitor(CollectionType::SPATIAL, bunch.get());
    const Vec forward(0.0, 0.0, 0.1), backward(0.0, 0.0, -0.1);
    const std::vector<std::array<Reference, 2>> segments = {
            {Reference{Vec(0.0, 0.0, 0.006), backward}, Reference{Vec(0.0, 0.0, -0.004), backward}},
            {Reference{Vec(0.0, 0.0, -0.006), forward}, Reference{Vec(0.0, 0.0, -0.001), forward}},
            {Reference{Vec(0.0, 0.0, 0.0), forward}, Reference{Vec(0.0, 0.0, 0.005), forward}}};
    for (auto [start, end] : segments)
        EXPECT_FALSE(monitor->applyPlanesOnHost(
                particle_m, segment(start, endTime - dt, endTime), end, true));

    EXPECT_TRUE(monitor->lossDs_m->RefPartR_m.empty());
    EXPECT_EQ(monitor->numPassages_m, 0u);
}

// The monitor sits at the lab origin and the reference passes its plane there along z, at
// f = 0.4 of a segment that ends at the bunch time; the frame of the rows is then the lab. The
// particles are at the end of the step: each row is the particle drifted back with its momentum
// over the 0.6 dt from the passage to the end of the step, with the time of the passage and the
// turn count of the beam; the reference row has the same turn count. A monitor without a name
// writes no file, so the rows stay in its sink.
TEST_F(MonitorTest, TemporalMonitorSavesTheBunchAtTheReferencePassage) {
    const State ends = {
            {Vec(1e-3, -2e-3, 0.01), Vec(0.02, -0.01, 0.1)},
            {Vec(-4e-3, 1e-3, 0.02), Vec(-0.05, 0.03, 0.5)},
            {Vec(0.0, 5e-4, -0.01), Vec(0.0, 0.0, 2.0)}};
    const auto bunch = makeBunch(ends);
    bunch->setT(endTime);
    bunch->getParticleContainer()->incrementTurns();
    const auto monitor = makeMonitor(CollectionType::TEMPORAL, bunch.get(), "");
    const Vec p(0.0, 0.0, 0.1);
    Reference end{Vec(0.0, 0.0, 0.006), p};

    monitor->applyPlanesOnHost(
            particle_m, segment({Vec(0.0, 0.0, -0.004), p}, endTime - dt, endTime), end, true);

    EXPECT_EQ(monitor->lossDs_m->refTurns_m, (std::vector<h5_int64_t>{1}));
    EXPECT_EQ(monitor->numPassages_m, 1u);
    const auto& recorded = records(*monitor);
    ASSERT_EQ(recorded.size(), ends.size());
    const auto id = ids(*bunch->getParticleContainer());
    for (size_t i = 0; i < ends.size(); ++i) {
        SCOPED_TRACE(i);
        const auto& [r, momentum] = ends[i];
        const Vec back =
                r - Physics::c * 0.6 * dt / std::sqrt(1 + dot(momentum, momentum)) * momentum;
        EXPECT_EQ(recorded[i].getId(), id[i]);
        EXPECT_NEAR(recorded[i].getTime(), endTime - 0.6 * dt, 4 * eps * endTime);
        EXPECT_NEAR(recorded[i].getX(), back(0), 1e-15);
        EXPECT_NEAR(recorded[i].getY(), back(1), 1e-15);
        EXPECT_NEAR(recorded[i].getZ(), back(2), 1e-15);
        for (unsigned d = 0; d < 3; ++d)
            EXPECT_EQ(recorded[i].getP()(d), momentum(d)) << d;
        EXPECT_EQ(monitor->lossDs_m->turns_m[i], 1);
    }
}
