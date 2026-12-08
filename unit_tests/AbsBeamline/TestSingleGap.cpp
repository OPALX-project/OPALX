/**
 * \file TestSingleGap.cpp
 * \brief Unit tests for SingleGap: the profile file, the change of momentum (the numbers of the
 *        tests of CyclotronRFKick on master), the reference particle on the host, the particles of
 *        a container, monitors next to the gap in a beamline, and the lookup box.
 */

#include <gtest/gtest.h>
#include <mpi.h>

#include "Ippl.h"

// Opens the records of a Monitor (Monitor::lossDs_m, LossDataSink::particles_m) to the tests.
#define private public
#include "AbsBeamline/Monitor.h"
#undef private

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "../TemporaryDirectory.h"
#include "AbsBeamline/SingleGap.h"
#include "Algorithms/PartData.h"
#include "Elements/OpalBeamline.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "Steppers/TrackReferenceStep.h"
#include "Structure/Beam.h"
#include "Utilities/LogicalError.h"
#include "Utilities/OpalException.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

extern Inform* gmsg;

namespace {
    using Vector = Vector_t<double, 3>;
    using State  = track_reference::State;
    /// Position (m) and momentum (beta gamma) of each particle at the end of its segment.
    using Ends = std::vector<std::array<Vector, 2>>;

    /// Proton rest energy (eV), as in the tests on master.
    constexpr double mass = 938272088.16;
    /// Angular frequency of master's tests (rad/s).
    const double omega = Physics::two_pi * 50.65e6;

    class SingleGapTest : public ::testing::Test {
    protected:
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

        void SetUp() override {
            directory_.create("opalx-single-gap");
            // f(u) = 1 + u^3, which cubic Hermite interpolation gives exactly.
            profile_ = write("profile.dat", "3\n0 1 0\n0.5 1.125 0.75\n1 2 3\n");
        }

        void TearDown() override { directory_.reset(); }

        /// Write @p text to the file @p name in the test directory; its path.
        std::string write(const std::string& name, const std::string& text) const {
            const std::string path = (directory_.path() / name).string();
            std::ofstream(path) << text;
            return path;
        }

        /// A gap as in master's tests: @p voltage (V), 50.65 MHz, phase @p phase (rad), width
        /// @p width (m), the profile 1 + u^3 from x = 0 to 5.2 m; read when @p read.
        std::shared_ptr<SingleGap> makeGap(
                double phase, double width, double voltage = 847000.0, bool read = true,
                const std::string& name = "G") const {
            auto gap = std::make_shared<SingleGap>(name);
            gap->setProfileFile(profile_);
            gap->setVoltage(voltage);
            gap->setAngularFrequency(omega);
            gap->setPhase(phase);
            gap->setGapWidth(width);
            gap->setRange(0.0, 5.2);
            if (read) gap->initialise(nullptr);
            return gap;
        }

        /// A segment of the reference from z = -1 mm to z = 1 mm at x, momentum @p p, that passes
        /// the plane halfway, at the time @p time (s); it lasts 1 ns.
        struct SegmentAndEnd {
            State start, end;
            double startTime, endTime;
        };
        static SegmentAndEnd segmentAndEnd(double x, const Vector& p, double time) {
            return {{Vector(x, 0.0, -1e-3), p},
                    {Vector(x, 0.0, 1e-3), p},
                    time - 0.5e-9,
                    time + 0.5e-9};
        }

        /// The segment from @p start at @p startTime to @p endTime (s), without fields.
        static track_reference::Segment segment(
                const State& start, double startTime, double endTime) {
            track_reference::Segment out;
            out.start     = start;
            out.startTime = startTime;
            out.endTime   = endTime;
            return out;
        }

        /// The segment of @p p without its end.
        static track_reference::Segment segment(const SegmentAndEnd& p) {
            return segment(p.start, p.startTime, p.endTime);
        }

        /// A container with the particles at @p ends, time step @p dt (s) and a proton of
        /// charge number @p charge as its reference.
        static std::shared_ptr<ParticleContainer_t> makeContainer(
                const Ends& ends, double dt, double charge = 1.0) {
            ippl::Vector<int, 3> nr        = 8;
            ippl::Vector<double, 3> rmin   = -8.0;
            ippl::Vector<double, 3> rmax   = 8.0;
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
            pc->setReference(PartData(charge, mass, 0.4 * mass));
            pc->createParticles(ends.size());
            auto R = pc->R.getHostMirror(), P = pc->P.getHostMirror();
            auto timeSteps = pc->dt.getHostMirror();
            for (size_t i = 0; i < ends.size(); ++i) {
                R(i)         = ends[i][0];
                P(i)         = ends[i][1];
                timeSteps(i) = dt;
            }
            Kokkos::deep_copy(pc->R.getView(), R);
            Kokkos::deep_copy(pc->P.getView(), P);
            Kokkos::deep_copy(pc->dt.getView(), timeSteps);
            return pc;
        }

        /// R and P of the particles of @p pc, on the host.
        static Ends ends(const ParticleContainer_t& pc) {
            const auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.R.getView());
            const auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.P.getView());
            Ends out(pc.getLocalNum());
            for (size_t i = 0; i < out.size(); ++i)
                out[i] = {R(i), P(i)};
            return out;
        }

        /// InvalidMask of the particles of @p pc, on the host.
        static std::vector<bool> invalid(const ParticleContainer_t& pc) {
            const auto mask = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), pc.InvalidMask.getView());
            return std::vector<bool>(mask.data(), mask.data() + pc.getLocalNum());
        }

        /// Expect the same vectors, bit for bit.
        static void expectSame(const Vector& actual, const Vector& expected) {
            for (unsigned d = 0; d < 3; ++d)
                EXPECT_EQ(actual(d), expected(d)) << d;
        }

        opalx::test::TemporaryDirectory directory_;
        std::string profile_;
    };

}  // namespace

// Each malformed profile file of master's tests, a missing file, a value that is not finite and
// too many points are refused, directly and through initialise().
TEST_F(SingleGapTest, BadProfilesThrow) {
    for (const std::string text :
         {"0", "2\n0 1 0\n", "2\n0 1 0\n0 2 1\n", "2\n0 1 0\n0.9 2 1\n", "2\n0 1 0\n1 2 1\nextra",
          "2\n0 1e999 0\n1 2 1\n", "1000001\n0 1 0\n1 2 1\n"}) {
        SCOPED_TRACE(text);
        const std::string file = write("bad.dat", text);
        EXPECT_THROW(SingleGap::readProfile(file), OpalException);
        SingleGap gap("G");
        gap.setProfileFile(file);
        EXPECT_THROW(gap.initialise(nullptr), OpalException);
    }
    EXPECT_THROW(SingleGap::readProfile(write("bad.dat", "") + ".missing"), OpalException);
    EXPECT_THROW(SingleGap("G").initialise(nullptr), OpalException);
}

// The interpolation gives the values and slopes of the file at its points, master's values of
// 1 + u^3 and 3 u^2 between them, and nothing outside 0 <= u <= 1.
TEST_F(SingleGapTest, InterpolationGivesThePointsAndValuesBetweenThem) {
    const auto profile = SingleGap::readProfile(profile_).view_host();
    for (const double u : {0.0, 0.1, 0.5, 0.9, 1.0}) {
        double value = 0.0, slope = 0.0;
        ASSERT_TRUE(SingleGap::interpolate(profile, u, value, slope)) << u;
        EXPECT_NEAR(value, 1 + u * u * u, 1e-14) << u;
        EXPECT_NEAR(slope, 3 * u * u, 1e-14) << u;
    }
    for (size_t i = 0; i + 1 < profile.extent(0); ++i) {
        double value = 0.0, slope = 0.0;
        ASSERT_TRUE(SingleGap::interpolate(profile, profile(i, 0), value, slope));
        EXPECT_EQ(value, profile(i, 1)) << i;
        EXPECT_EQ(slope, profile(i, 2)) << i;
    }
    double value = 1.0, slope = 1.0;
    EXPECT_FALSE(SingleGap::interpolate(profile, -1e-6, value, slope));
    EXPECT_EQ(value, 0.0);
    EXPECT_EQ(slope, 0.0);
    EXPECT_FALSE(SingleGap::interpolate(profile, 1.000001, value, slope));
}

// Master's energy gain test: the gain is q V T cos(phi0) at u = 0 and t = 0 for widths 0 and 0.3 m
// and three phases; charge number 2 doubles it.
TEST_F(SingleGapTest, EnergyGainTransitTimeAndPhase) {
    const double gamma = 1 + 72e6 / mass;
    const double pz    = std::sqrt(gamma * gamma - 1);
    for (const double width : {0.0, 0.3}) {
        for (const double phase : {0.0, Physics::pi, Physics::pi / 2}) {
            const auto gap = makeGap(phase, width);
            for (const double charge : {1.0, 2.0}) {
                SCOPED_TRACE(::testing::Message() << width << " " << phase << " " << charge);
                SegmentAndEnd p = segmentAndEnd(0.0, Vector(0.0, 0.0, pz), 0.0);
                ASSERT_TRUE(gap->applyPlanesOnHost(
                        PartData(charge, mass, pz * mass), segment(p), p.end, false));
                const double a       = omega * width / (2 * Physics::c * (pz / gamma));
                const double transit = width == 0 ? 1 : std::sin(a) / a;
                EXPECT_NEAR(
                        (std::sqrt(1 + dot(p.end.momentum, p.end.momentum)) - gamma) * mass,
                        charge * 847000 * transit * std::cos(phase), charge * 3e-7);
            }
        }
    }
}

// Master's focusing test: at u = 0.6 and t = 1 ns the momentum is master's, and the new end is the
// passing point plus the rest of the segment with the new momentum.
TEST_F(SingleGapTest, RotationAndNewEnd) {
    const auto gap = makeGap(0.4, 0.3);
    const Vector p(0.01, 0.0, 0.4);
    SegmentAndEnd crossing = segmentAndEnd(0.6 * 5.2, p, 1e-9);
    ASSERT_TRUE(gap->applyPlanesOnHost(
            PartData(1.0, mass, 0.4 * mass), segment(crossing), crossing.end, true));

    const double bg = std::hypot(0.01, 0.4), gamma = std::sqrt(1 + bg * bg);
    const double phi = omega * 1e-9 - 0.4;
    const double a   = omega * 0.3 / (2 * Physics::c * (bg / gamma));
    const double g1 =
            gamma + 847000 * (1 + std::pow(0.6, 3)) * std::sin(a) / a * std::cos(phi) / mass;
    const double angle = -3 * 0.6 * 0.6 * 847000 / 5.2 * std::sin(phi) * Physics::c
                         / (omega * Physics::two_pi * bg * mass);
    const double tangent = std::sqrt(g1 * g1 - 1 - 0.01 * 0.01);
    const Vector& q      = crossing.end.momentum;
    EXPECT_NEAR(q(0), std::cos(angle) * 0.01 + std::sin(angle) * tangent, 1e-14);
    EXPECT_EQ(q(1), 0.0);
    EXPECT_NEAR(q(2), -std::sin(angle) * 0.01 + std::cos(angle) * tangent, 1e-14);

    // Passed at f = 1/2 of a segment of 1 ns, at c = (3.12, 0, 0).
    const Vector end =
            Vector(0.6 * 5.2, 0.0, 0.0) + (0.5e-9 * Physics::c / std::sqrt(1 + dot(q, q))) * q;
    for (unsigned d = 0; d < 3; ++d)
        EXPECT_NEAR(crossing.end.position(d), end(d), 1e-15) << d;
}

// Outside 0 <= u <= 1, a backward passage, a segment that does not reach the plane, a step back in
// time and VOLT = 0 leave the end bit for bit as it was and return false.
TEST_F(SingleGapTest, HostLeavesEndUnchangedWhenItDoesNotAct) {
    const auto gap  = makeGap(0.4, 0.3);
    const auto dead = makeGap(0.4, 0.3, 0.0);
    const Vector p(0.01, 0.001, 0.4);
    const PartData proton(1.0, mass, 0.4 * mass);

    std::vector<std::pair<std::shared_ptr<SingleGap>, SegmentAndEnd>> cases{
            {gap, segmentAndEnd(-0.1, p, 1e-9)},
            {gap, segmentAndEnd(5.3, p, 1e-9)},
            {dead, segmentAndEnd(2.0, p, 1e-9)}};
    SegmentAndEnd backward = segmentAndEnd(2.0, p, 1e-9);
    std::swap(backward.start.position, backward.end.position);
    cases.push_back({gap, backward});
    SegmentAndEnd before   = segmentAndEnd(2.0, p, 1e-9);
    before.end.position(2) = -0.5e-3;
    cases.push_back({gap, before});
    SegmentAndEnd back = segmentAndEnd(2.0, p, 1e-9);
    std::swap(back.startTime, back.endTime);
    cases.push_back({gap, back});

    for (size_t i = 0; i < cases.size(); ++i) {
        SCOPED_TRACE(i);
        auto& [element, c] = cases[i];
        State end          = c.end;
        end.hitMaterial    = true;
        EXPECT_FALSE(element->applyPlanesOnHost(proton, segment(c), end, true));
        expectSame(end.position, c.end.position);
        expectSame(end.momentum, c.end.momentum);
        EXPECT_TRUE(end.hitMaterial);
    }
}

// In a gap placed shifted and turned: a particle on the same segment as the reference gets the
// reference's new end and momentum, to rounding; particles that do not pass, or pass outside
// 0 <= u <= 1, keep R and P bit for bit; nothing is marked.
TEST_F(SingleGapTest, BunchMatchesTheReference) {
    const auto gap = makeGap(0.4, 0.3);
    const CoordinateSystemTrafo toGap(
            Vector(-2.0, 0.1, 0.3), getQuaternion(Vector(0.3, 0.05, 1.0), Vector(0, 0, 1)));
    const RigidTransform toLocal = toGap.rigid();
    const double dt              = 1e-10;
    StraightPath path;
    path.stepEnd  = 2e-9;
    path.duration = 0.5;

    // In the gap's frame: passes at x = 3.12 m after 0.3 of the segment; stays before the plane;
    // passes at x = 6 m, beyond RMAX.
    const Vector p(0.01, 0.002, 0.4);
    const double travel = path.duration * dt * Physics::c / std::sqrt(1 + dot(p, p));
    const std::vector<Vector> localEnds{
            Vector(3.12, 0.01, 0.0) + 0.7 * travel * p, Vector(3.12, 0.0, -0.5),
            Vector(6.0, 0.0, 0.0) + 0.5 * travel * p};
    Ends start;
    for (const Vector& end : localEnds)
        start.push_back({toGap.transformFrom(end), toGap.rotateFrom(p)});
    const auto pc = makeContainer(start, dt);

    EXPECT_EQ(gap->applyPlanes(pc, toLocal, path), 0u);
    const Ends after = ends(*pc);

    // The reference on the segment of particle 0, as the kernel sees it.
    Vector r0, p0;
    path.start(0, start[0][0], start[0][1], dt, r0, p0);
    State end{toLocal.pointTo(start[0][0]), toLocal.vectorTo(start[0][1])};
    const double startTime = path.stepEnd - path.duration * dt;
    ASSERT_TRUE(gap->applyPlanesOnHost(
            PartData(1.0, mass, 0.4 * mass),
            segment({toLocal.pointTo(r0), toLocal.vectorTo(p0)}, startTime, path.stepEnd), end,
            false));
    const Vector R = toLocal.pointFrom(end.position), P = toLocal.vectorFrom(end.momentum);
    for (unsigned d = 0; d < 3; ++d) {
        EXPECT_NEAR(after[0][0](d), R(d), 1e-14) << d;
        EXPECT_NEAR(after[0][1](d), P(d), 1e-15) << d;
    }
    EXPECT_GT(std::abs(after[0][1](0) - start[0][1](0)), 1e-6);
    for (size_t i = 1; i < start.size(); ++i) {
        SCOPED_TRACE(i);
        expectSame(after[i][0], start[i][0]);
        expectSame(after[i][1], start[i][1]);
    }
    EXPECT_EQ(invalid(*pc), std::vector<bool>(start.size(), false));
}

// With uniform E and B turned into the gap's frame like the momentum, a particle gets the
// reference's new end and momentum, to rounding, in the half drift before the kick and after it.
TEST_F(SingleGapTest, BunchMatchesTheReferenceInAField) {
    const auto gap = makeGap(0.4, 0.3);
    const CoordinateSystemTrafo toGap(
            Vector(-2.0, 0.1, 0.3), getQuaternion(Vector(0.3, 0.05, 1.0), Vector(0, 0, 1)));
    const RigidTransform toLocal = toGap.rigid();
    const double dt              = 1e-10;
    const Vector p(0.01, 0.002, 0.4), E(2e6, 0.0, -1e6), B(0.3, -1.5, 0.8);
    for (const double momentumAt : {0.0, 1.0}) {
        SCOPED_TRACE(momentumAt);
        StraightPath path;
        path.stepEnd    = 2e-9;
        path.duration   = 0.5;
        path.remaining  = momentumAt == 0.0 ? 0.5 : 0.0;
        path.momentumAt = momentumAt;
        // Passes at x = 3.12 m after 0.3 of the segment.
        const double travel = path.duration * dt * Physics::c / std::sqrt(1 + dot(p, p));
        const Ends start{
                {toGap.transformFrom(Vector(3.12, 0.01, 0.0) + 0.7 * travel * p),
                 toGap.rotateFrom(p)}};
        const auto pc = makeContainer(start, dt);
        auto fieldE = pc->E.getHostMirror(), fieldB = pc->B.getHostMirror();
        fieldE(0) = E;
        fieldB(0) = B;
        Kokkos::deep_copy(pc->E.getView(), fieldE);
        Kokkos::deep_copy(pc->B.getView(), fieldB);
        EXPECT_EQ(gap->applyPlanes(pc, toLocal, path), 0u);
        const Ends after = ends(*pc);

        Vector r0, p0;
        path.start(0, start[0][0], start[0][1], dt, r0, p0);
        track_reference::Segment seg =
                segment({toLocal.pointTo(r0), toLocal.vectorTo(p0)},
                        path.stepEnd - (path.remaining + path.duration) * dt,
                        path.stepEnd - path.remaining * dt);
        seg.electricField = toLocal.vectorTo(E);
        seg.magneticField = toLocal.vectorTo(B);
        seg.momentumAt    = momentumAt;
        const State unchanged{toLocal.pointTo(start[0][0]), toLocal.vectorTo(start[0][1])};
        State end = unchanged, withoutFields = unchanged;
        const PartData proton(1.0, mass, 0.4 * mass);
        ASSERT_TRUE(gap->applyPlanesOnHost(proton, seg, end, false));
        ASSERT_TRUE(gap->applyPlanesOnHost(
                proton, segment(seg.start, seg.startTime, seg.endTime), withoutFields, false));
        const Vector R = toLocal.pointFrom(end.position), P = toLocal.vectorFrom(end.momentum);
        for (unsigned d = 0; d < 3; ++d) {
            EXPECT_NEAR(after[0][0](d), R(d), 1e-14) << d;
            EXPECT_NEAR(after[0][1](d), P(d), 1e-15) << d;
        }
        // The fields matter.
        EXPECT_GT(euclidean_norm(Vector(end.momentum - withoutFields.momentum)), 1e-8);
    }
}

// The gap changes the momentum of the time of the passage: after a passage in the half drift before
// the kick, the stored momentum turned forward over h is the start momentum turned over h, then
// changed by the gap.
TEST_F(SingleGapTest, GapChangesTheMomentumAtThePassage) {
    const auto gap = makeGap(0.4, 0.3);
    const PartData proton(1.0, mass, 0.4 * mass);
    const Vector p(0.01, 0.002, 0.4), B(0.2, 1.5, -0.3), none(0.0);
    // Passed at f = 0.3 of a segment of 1 ns that starts where the momentum belongs: h = 0.3 ns.
    const Vector a(3.12, 0.0, -0.3e-3), b(3.12, 0.0, 0.7e-3);
    const double h               = 0.3e-9;
    track_reference::Segment seg = segment({a, p}, 0.0, 1e-9);
    seg.magneticField            = B;
    State end{b, p};
    ASSERT_TRUE(gap->applyPlanesOnHost(proton, seg, end, false));

    const BorisPusher pusher;
    Vector turned = p;
    pusher.kick(a, turned, none, B, h, mass, 1.0);
    State expected{b, turned};
    ASSERT_TRUE(gap->applyPlanesOnHost(proton, segment({a, turned}, 0.0, 1e-9), expected, false));
    Vector forward = end.momentum;
    pusher.kick(a, forward, none, B, h, mass, 1.0);
    for (unsigned d = 0; d < 3; ++d)
        EXPECT_NEAR(forward(d), expected.momentum(d), 1e-15) << d;
    EXPECT_GT(euclidean_norm(Vector(end.momentum - expected.momentum)), 1e-3);
}

// On a circle in a uniform B along y, one passage of the gap (f = 1, energy gain 0.1 % of the
// total energy) leaves an end position error that falls 4 times when the step halves, whether the
// gap falls before or after the kick, and that is the Boris error of the same run without voltage.
TEST_F(SingleGapTest, SecondOrderInAUniformMagneticField) {
    const std::string flat = write("flat.dat", "2\n0 1 0\n1 1 0\n");
    const double field     = 1.0;  // B_y (T)
    const double gamma0    = 1 + 72e6 / mass;
    const double voltage   = 1e-3 * gamma0 * mass;
    const double xGap      = 2.0;
    // Radius (m) and angular frequency (rad/s) of the circle at gamma.
    const auto radius = [&](double gamma) {
        return std::sqrt(gamma * gamma - 1) * mass / (field * Physics::c);
    };
    const auto frequency = [&](double gamma) {
        return field * Physics::c * Physics::c / (gamma * mass);
    };
    // A quarter turn to the gap at x = 2 m, z = 0, then on to 2.3 times that.
    const double tGap = 0.5 * Physics::pi / frequency(gamma0);
    const double tEnd = 2.3 * tGap;
    const PartData proton(1.0, mass, std::sqrt(gamma0 * gamma0 - 1) * mass);
    const track_reference::FieldEvaluator uniform = [&](const Vector&, const Vector&, double,
                                                        Vector&, Vector& B) {
        B(1) += field;
        return false;
    };

    // Error (m) of the end position after @p steps; @p beforeKick tells where the gap acted.
    const auto error = [&](double volt, int steps, bool& beforeKick) {
        auto gap = makeGap(0.0, 0.0, volt, false);
        gap->setProfileFile(flat);
        gap->setAngularFrequency(1e-3);  // cos(omega t) = 1 to rounding
        gap->initialise(nullptr);
        int passages                                 = 0;
        const track_reference::PlaneEvaluator planes = [&](const track_reference::Segment& seg,
                                                           State& end) {
            if (gap->applyPlanesOnHost(proton, seg, end, false)) {
                ++passages;
                beforeKick = seg.momentumAt == 0.0;
            }
        };
        const double r0 = radius(gamma0);
        State state{Vector(xGap - r0, 0.0, -r0), Vector(std::sqrt(gamma0 * gamma0 - 1), 0, 0)};
        const double dt = tEnd / steps;
        for (int i = 1; i <= steps; ++i)
            state = track_reference::advance(state, dt, i * dt, mass, 1.0, uniform, planes);
        EXPECT_EQ(passages, volt != 0.0 ? 1 : 0);
        // Exact: the circle through the gap point with the new energy.
        const double gamma = gamma0 + volt / mass, r = radius(gamma);
        const double angle = frequency(gamma) * (tEnd - tGap);
        const Vector exact(xGap - r + r * std::cos(angle), 0.0, r * std::sin(angle));
        return euclidean_norm(Vector(state.position - exact));
    };

    std::array<double, 2> largest{0.0, 0.0};
    std::array<int, 2> before{0, 0};
    for (int steps = 1000; steps < 1008; ++steps) {
        for (const int k : {0, 1}) {
            SCOPED_TRACE(::testing::Message() << steps << " " << k);
            bool beforeKick = false, unused = false;
            const double withGap = error(voltage, (k + 1) * steps, beforeKick);
            const double without = error(0.0, (k + 1) * steps, unused);
            EXPECT_LT(withGap, 1.2 * without);
            EXPECT_GT(withGap, without / 1.2);
            largest[k] = std::max(largest[k], withGap);
            before[k] += beforeKick ? 1 : 0;
        }
    }
    EXPECT_GT(largest[0] / largest[1], 3.5);
    EXPECT_LT(largest[0] / largest[1], 4.5);
    // The gap acted before the kick in some of the 16 runs and after it in others.
    EXPECT_GT(before[0] + before[1], 0);
    EXPECT_LT(before[0] + before[1], 16);
}

// A gap that takes more energy than the particle has: the particle that passes is marked as lost
// and counted once, the one that does not pass is not; the reference on that segment throws.
TEST_F(SingleGapTest, ImpossibleParticleIsMarkedAndReferenceThrows) {
    const auto gap  = makeGap(0.0, 0.0, -100e6);
    const double dt = 1e-10;
    StraightPath path;
    path.stepEnd  = 0.25e-10;  // passed halfway, at t = 0
    path.duration = 0.5;
    const Vector p(0.0, 0.0, 0.4);
    // Distance along z over the segment (m).
    const double length = path.duration * dt * Physics::c * p(2) / std::sqrt(1 + dot(p, p));
    const auto pc =
            makeContainer({{Vector(2.6, 0.0, 0.5 * length), p}, {Vector(2.6, 0.0, -0.1), p}}, dt);

    EXPECT_EQ(gap->applyPlanes(pc, RigidTransform(), path), 1u);
    EXPECT_EQ(invalid(*pc), (std::vector<bool>{true, false}));
    EXPECT_EQ(gap->applyPlanes(pc, RigidTransform(), path), 0u);

    State end{Vector(2.6, 0.0, 0.5 * length), p};
    EXPECT_THROW(
            gap->applyPlanesOnHost(
                    PartData(1.0, mass, 0.4 * mass),
                    segment({Vector(2.6, 0.0, -0.5 * length), p}, path.stepEnd - path.duration * dt,
                            path.stepEnd),
                    end, false),
            OpalException);
}

// RK4 hands over start views; the gap refuses them.
TEST_F(SingleGapTest, StartViewsThrow) {
    const auto gap = makeGap(0.0, 0.0);
    const auto pc  = makeContainer({{Vector(2.6, 0.0, 0.0), Vector(0.0, 0.0, 0.4)}}, 1e-10);
    StraightPath path;
    path.startR = Kokkos::View<Vector*>("startR", 1);
    path.startP = Kokkos::View<Vector*>("startP", 1);
    EXPECT_THROW(gap->applyPlanes(pc, RigidTransform(), path), LogicalError);
}

// The lookup box is x from RMIN to RMAX, y within the reach and z within half the gap width, and
// the gap deletes no particle in it or around it.
TEST_F(SingleGapTest, LookupBoxIsTheRangeAlongX) {
    auto gap = makeGap(0.0, 0.02);
    gap->setRange(1.5, 2.5);
    gap->setReach(0.3);
    const auto [lower, upper] = gap->getLocalSupportBox(0.3).getCorners();
    expectSame(lower, Vector(1.5, -0.3, -0.01));
    expectSame(upper, Vector(2.5, 0.3, 0.01));
    const auto boxes = gap->getLocalSupportBoxes(0.3);
    ASSERT_EQ(boxes.size(), 1u);
    expectSame(boxes[0].centre, Vector(2.0, 0.0, 0.0));
    expectSame(boxes[0].half, Vector(0.5, 0.3, 0.01));

    EXPECT_FALSE(gap->getRegions().deletesParticles);
    const Vector p(0.0, 0.0, 0.4);
    const auto pc = makeContainer(
            {{Vector(2.0, 0.0, 0.0), p},
             {Vector(1.0, 0.0, 0.0), p},
             {Vector(3.0, 0.0, 0.0), p},
             {Vector(2.0, 0.5, 0.0), p}},
            1e-10);
    EXPECT_EQ(gap->markOutsideAperture(pc, RigidTransform()), 0u);
    EXPECT_EQ(invalid(*pc), std::vector<bool>(4, false));
}

// In a beamline, a MONITOR just before the gap and one just behind it, all passed in one half
// drift: the first records the momentum before the gap, the second the momentum after it, in
// either order of the line.
TEST_F(SingleGapTest, MonitorsBeforeAndBehindTheGap) {
    const double dt = 1e-10;
    const Vector p(0.001, 0.0, 0.4);
    const Ends start{
            {Vector(0.0, 0.0, 3e-3), p}, {Vector(0.01, -0.002, 4e-3), Vector(-0.002, 0.001, 0.41)}};
    for (const bool reversed : {false, true}) {
        SCOPED_TRACE(reversed);
        const auto beam = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
        Attributes::setPredefinedString(*beam->findAttribute("PARTICLE"), "PROTON");
        PartBunch_t bunch(
                std::vector{opalx::test::bunchBeam(*beam, start.size())},
                opalx::spacecharge::CartesianDomainConfig3D{});
        auto& pc = *bunch.getParticleContainer();
        pc.createParticles(start.size());
        auto R = pc.R.getHostMirror(), P = pc.P.getHostMirror();
        for (size_t i = 0; i < start.size(); ++i) {
            R(i) = start[i][0];
            P(i) = start[i][1];
        }
        Kokkos::deep_copy(pc.R.getView(), R);
        Kokkos::deep_copy(pc.P.getView(), P);
        bunch.resetPcActive();
        bunch.setTimeStep(dt);
        pc.setRefPartR(Vector(0.0));
        pc.setRefPartP(p);

        // The line sorts these elements by name; the names put the monitor behind the gap first
        // when reversed.
        const auto before =
                std::make_shared<Monitor>(reversed ? "SingleGapTestC" : "SingleGapTestA");
        const auto behind =
                std::make_shared<Monitor>(reversed ? "SingleGapTestA" : "SingleGapTestC");
        auto gap = makeGap(0.3, 0.0, 1e6, false, "SingleGapTestB");
        gap->setRange(-0.5, 0.5);
        OpalBeamline beamline;
        for (const auto& [element, z0] :
             std::vector<std::pair<std::shared_ptr<ElementBase>, double>>{
                     {before, -1e-3}, {gap, 0.0}, {behind, 1e-3}}) {
            element->getGeometry().setElementLength(element == gap ? 0.0 : 0.01);
            element->setCSTrafoGlobal2Local(
                    CoordinateSystemTrafo(Vector(0.0, 0.0, z0), Quaternion()));
            element->fixPosition();
            beamline.addElement(element, bunch);
        }
        beamline.placeElements();
        beamline.buildElementMapping(defaultElementMappingGrid, defaultElementReach);

        StraightPath path;
        path.stepEnd  = 1e-9;
        path.duration = 0.5;
        EXPECT_EQ(beamline.applyPlanes(bunch, 0, path), 0u);
        const Ends after                        = ends(pc);
        const std::vector<OpalParticle>& first  = before->lossDs_m->particles_m;
        const std::vector<OpalParticle>& second = behind->lossDs_m->particles_m;
        ASSERT_EQ(first.size(), start.size());
        ASSERT_EQ(second.size(), start.size());
        for (size_t i = 0; i < start.size(); ++i) {
            SCOPED_TRACE(i);
            EXPECT_GT(std::abs(after[i][1](2) - start[i][1](2)), 1e-6);
            expectSame(first[i].getP(), start[i][1]);
            expectSame(second[i].getP(), after[i][1]);
        }
    }
}
