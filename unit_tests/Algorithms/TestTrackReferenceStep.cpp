#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "AbsBeamline/Monitor.h"
#include "AbsBeamline/Multipole.h"
#include "Algorithms/BunchReference.h"
#include "Algorithms/PartData.h"
#include "Elements/OpalBeamline.h"
#include "PartBunch/PartBunch.h"
#include "Structure/Beam.h"
#include "Utilities/OpalException.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <array>
#include <memory>
#include <string>

using track_reference::State;
using Vector = Vector_t<double, 3>;

namespace {
    class CountingMonitor : public Monitor {
    public:
        CountingMonitor() : Monitor("M") { getGeometry().setElementLength(1); }
        void initialise(PartBunch_t*) override {}
        void recordReference(const Vector&, const Vector&, const double) override { ++calls; }
        int calls = 0;
    };

}  // namespace

class TrackReferenceStepTest : public ::testing::Test {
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
};

TEST_F(TrackReferenceStepTest, DriftAndMidpointTime) {
    const State start{Vector(0.2, -0.1, 0.3), Vector(0.3, 0.4, 1.2)};
    const double dt = 1e-10, time = 2e-9;
    int calls  = 0;
    auto field = [&](const Vector& r, const Vector& p, double t, bool record, Vector&, Vector&) {
        ++calls;
        EXPECT_TRUE(record);
        EXPECT_DOUBLE_EQ(t, time - 0.5 * dt);
        for (unsigned d = 0; d < 3; ++d)
            EXPECT_NEAR(
                    r(d),
                    start.position(d) + 0.5 * Physics::c * dt * p(d) / std::sqrt(1 + dot(p, p)),
                    2e-16);
        return true;
    };
    const auto end = track_reference::advance(start, dt, time, 9.382720813e8, 1, field);
    EXPECT_EQ(calls, 1);
    EXPECT_TRUE(end.hitMaterial);
    for (unsigned d = 0; d < 3; ++d) {
        EXPECT_NEAR(
                end.position(d),
                start.position(d)
                        + Physics::c * dt * start.momentum(d)
                                  / std::sqrt(1 + dot(start.momentum, start.momentum)),
                2e-16);
        EXPECT_DOUBLE_EQ(end.momentum(d), start.momentum(d));
    }
    EXPECT_THROW(track_reference::advance(start, 0, time, 1, 1, field), std::invalid_argument);
}

TEST_F(TrackReferenceStepTest, MagneticBorisAngleAndEnergyForBothCharges) {
    const State start{Vector(0), Vector(0, 0, 1)};
    const double mass = 9.382720813e8, dt = 1e-10, fieldStrength = 0.8;
    for (double charge : {-1., 1.}) {
        const auto end = track_reference::advance(
                start, dt, dt, mass, charge,
                [&](const Vector&, const Vector&, double, bool, Vector&, Vector& b) {
                    b(1) = fieldStrength;
                    return false;
                });
        const double angle = 2
                             * std::atan(
                                     0.5 * dt * charge * Physics::c * Physics::c * fieldStrength
                                     / (std::sqrt(2.) * mass));
        EXPECT_NEAR(end.momentum(0), -std::sin(angle), 2e-16);
        EXPECT_NEAR(end.momentum(2), std::cos(angle), 2e-16);
        EXPECT_NEAR(dot(end.momentum, end.momentum), 1., 3e-16);
    }
}

TEST_F(TrackReferenceStepTest, BeamlineTrialsDoNotWriteMonitors) {
    auto beamObject = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
    Beam& beam      = *beamObject;
    PartBunch_t bunch(
            {opalx::test::bunchBeam(beam, 0)}, opalx::spacecharge::CartesianDomainConfig3D{});
    OpalBeamline lattice;
    auto monitor = std::make_shared<CountingMonitor>();
    monitor->setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector(0), Quaternion()));
    monitor->fixPosition();
    lattice.addElement(monitor, bunch);
    lattice.placeElements();
    lattice.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
    auto* stored = dynamic_cast<CountingMonitor*>(lattice.getElements().begin()->get());
    ASSERT_NE(stored, nullptr);
    const PartData reference(1., 9.382720813e8, 1e6);
    const State start{Vector(0, 0, 0.2), Vector(0, 0, 1)};
    const auto trial = track_reference::advance(
            start, 1e-10, 1e-10, reference.getM(), reference.getQ(),
            track_reference::beamlineFields(lattice, false));
    EXPECT_EQ(stored->calls, 0);
    const auto committed = track_reference::advance(
            start, 1e-10, 1e-10, reference.getM(), reference.getQ(),
            track_reference::beamlineFields(lattice, true));
    EXPECT_EQ(stored->calls, 1);
    for (unsigned d = 0; d < 3; ++d) {
        EXPECT_DOUBLE_EQ(trial.position(d), committed.position(d));
        EXPECT_DOUBLE_EQ(trial.momentum(d), committed.momentum(d));
    }
}

TEST_F(TrackReferenceStepTest, LineOrderMakesReferenceFieldSumsIndependentOfAddresses) {
    auto beamObject = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
    Beam& beam      = *beamObject;
    PartBunch_t bunch(
            {opalx::test::bunchBeam(beam, 0)}, opalx::spacecharge::CartesianDomainConfig3D{});
    // Line order sums first, second, third; the second lattice holds them in reverse address
    // order, so a sum in address order would round differently.
    const std::array<double, 3> dipoles{0.1, 0.2, 0.3};
    ASSERT_NE((dipoles[0] + dipoles[1]) + dipoles[2], (dipoles[2] + dipoles[1]) + dipoles[0]);
    const std::array<std::string, 3> names{"first", "second", "third"};
    const PartData reference(1., 9.382720813e8, 1e6);
    const State start{Vector(0, 0, 0.5), Vector(0, 0, 0.1)};
    std::array<std::array<double, 12>, 2> snapshots{};
    for (unsigned arrangement = 0; arrangement < 2; ++arrangement) {
        std::array<std::shared_ptr<Multipole>, 3> magnets;
        for (auto& magnet : magnets)
            magnet = std::make_shared<Multipole>("unassigned");
        std::sort(magnets.begin(), magnets.end());
        if (arrangement == 1) std::reverse(magnets.begin(), magnets.end());
        OpalBeamline lattice;
        for (unsigned role = 0; role < 3; ++role) {
            auto& magnet = *magnets[role];
            magnet.getGeometry().setElementLength(1.);
            lattice.addElement(magnets[role], bunch);
            magnet.setName(names[role]);
            magnet.setNormalComponent(0, dipoles[role]);
            magnet.setAperture(ApertureType::RECTANGULAR, {0.4, 0.4});
            magnet.setCSTrafoGlobal2Local(CoordinateSystemTrafo());
            magnet.fixPosition();
        }
        lattice.placeElements();
        lattice.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
        Vector electric(0.), magnetic(0.);
        lattice.applyOnHost(start.position, 0., electric, magnetic);
        EXPECT_EQ(magnetic(1), (dipoles[0] + dipoles[1]) + dipoles[2]);
        const auto end = track_reference::advance(
                start, 1e-9, 1e-9, reference.getM(), reference.getQ(),
                track_reference::beamlineFields(lattice, false));
        for (unsigned d = 0; d < 3; ++d) {
            snapshots[arrangement][d]     = electric(d);
            snapshots[arrangement][3 + d] = magnetic(d);
            snapshots[arrangement][6 + d] = end.position(d);
            snapshots[arrangement][9 + d] = end.momentum(d);
        }
    }
    for (unsigned i = 0; i < snapshots[0].size(); ++i)
        EXPECT_EQ(snapshots[0][i], snapshots[1][i]) << "field/end-state component " << i;
}

TEST_F(TrackReferenceStepTest, MisalignmentMovesTheElementForBunchAndReference) {
    auto beamObject = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
    PartBunch_t bunch(
            {opalx::test::bunchBeam(*beamObject, 2)},
            opalx::spacecharge::CartesianDomainConfig3D{});
    // A quadrupole over lab z in [0, 1) m with a 4 mm bore, shifted by DX = 3 mm and DZ = 0.3 m.
    // In the misaligned frame a lab point has local x - 3 mm and local z - 0.3 m.
    auto quad = std::make_shared<Multipole>("Q");
    quad->getGeometry().setElementLength(1.);
    quad->setNormalComponent(1, 2.);
    quad->setAperture(ApertureType::RECTANGULAR, {4e-3, 4e-3});
    quad->setCSTrafoGlobal2Local(CoordinateSystemTrafo());
    quad->setMisalignment(CoordinateSystemTrafo(Vector(3e-3, 0., 0.3), Quaternion()));
    quad->fixPosition();
    OpalBeamline lattice;
    lattice.addElement(quad, bunch);
    lattice.placeElements();
    lattice.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
    const CoordinateSystemTrafo misaligned =
            quad->getMisalignment() * quad->getCSTrafoGlobal2Local();

    // Reference side: the misaligned element too. At z = 0.15 m only the nominal body would be
    // there; at x = -2 mm the nominal bore would hold the point, the misaligned one does not.
    const Vector forward(0., 0., 1.);
    EXPECT_TRUE(lattice.getElements(Vector(1e-3, 0., 0.15)).empty());
    for (const Vector& point : {Vector(0., 0., 0.5), Vector(1e-3, 0., 1.2)}) {
        EXPECT_EQ(lattice.getElements(point).size(), 1u);
        Vector electric(0.), magnetic(0.), expectedE(0.), expectedB(0.);
        lattice.applyOnHost(point, 0., electric, magnetic);
        quad->applyOnHost(misaligned.transformTo(point), 0., expectedE, expectedB);
        EXPECT_NE(expectedB(1), 0.);
        for (unsigned d = 0; d < 3; ++d)
            EXPECT_NEAR(magnetic(d), expectedB(d), 1e-15) << d;
    }
    EXPECT_NO_THROW(lattice.getElementMapping().checkReferencePoint(Vector(1e-3, 0., 0.5), 0.5));
    EXPECT_THROW(
            lattice.getElementMapping().checkReferencePoint(Vector(-2e-3, 0., 0.5), 0.5),
            OpalException);
    // On the nominal axis the reference is 3 mm off the misaligned axis and gets a kick.
    const PartData reference(1., 9.382720813e8, 1e6);
    const auto end = track_reference::advance(
            State{Vector(0., 0., 0.5), forward}, 1e-10, 1e-10, reference.getM(), reference.getQ(),
            track_reference::beamlineFields(lattice, false));
    EXPECT_FALSE(end.hitMaterial);
    EXPECT_NE(end.momentum(0), 0.);
    EXPECT_EQ(end.momentum(1), 0.);

    // Bunch side: the misaligned element. The particle on the nominal axis gets the field at
    // misaligned x = -3 mm; the one at x = -2 mm is outside the misaligned bore.
    const std::array<Vector, 2> positions{Vector(0., 0., 0.5), Vector(-2e-3, 0., 0.5)};
    auto pc = bunch.getParticleContainer(0);
    pc->createParticles(positions.size());
    auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
    auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->P.getView());
    for (size_t i = 0; i < positions.size(); ++i) {
        R(i) = positions[i];
        P(i) = forward;
    }
    Kokkos::deep_copy(pc->R.getView(), R);
    Kokkos::deep_copy(pc->P.getView(), P);
    bunch.resetPcActive();
    bunch.setTimeStep(1e-12);

    lattice.applyExternalFields(bunch);
    const auto B = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());
    // The same field as the reference gets at that point.
    Vector referenceE(0.), referenceB(0.);
    lattice.applyOnHost(positions[0], 0., referenceE, referenceB);
    EXPECT_NE(referenceB(1), 0.);
    for (unsigned d = 0; d < 3; ++d)
        EXPECT_NEAR(B(0)(d), referenceB(d), 1e-15) << d;

    EXPECT_EQ(lattice.applyElementApertures(bunch), 1u);
    const auto invalid =
            Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->InvalidMask.getView());
    EXPECT_FALSE(invalid(0));
    EXPECT_TRUE(invalid(1));
}

TEST_F(TrackReferenceStepTest, LaunchPlaneCountsForwardPassesOnce) {
    const track_reference::LaunchPlane plane(Vector(0.1, 0, 0.5), Vector(0, 0, 2));
    const Vector forward(0, 0, 1), backward(0, 0, -1);
    EXPECT_DOUBLE_EQ(plane.distance(Vector(3, 4, 0.75)), 0.25);

    // A step that starts on the plane does not count.
    EXPECT_FALSE(plane.passedForward(Vector(0, 0, 0.5), Vector(0, 0, 0.6), forward));
    // A step that lands on the plane counts, and the next step from there does not.
    EXPECT_TRUE(plane.passedForward(Vector(0, 0, 0.4), Vector(0, 0, 0.5), forward));
    EXPECT_FALSE(plane.passedForward(Vector(0, 0, 0.5), Vector(0, 0, 0.6), forward));
    // A pass against the normal does not count, nor a forward position change with the momentum
    // pointing back.
    EXPECT_FALSE(plane.passedForward(Vector(0, 0, 0.6), Vector(0, 0, 0.4), backward));
    EXPECT_FALSE(plane.passedForward(Vector(0, 0, 0.4), Vector(0, 0, 0.6), backward));

    EXPECT_THROW(track_reference::LaunchPlane(Vector(0), Vector(0)), std::invalid_argument);
}

TEST_F(TrackReferenceStepTest, CircularOrbitPassesTheLaunchPlaneOncePerTurn) {
    // A proton at beta gamma = 0.2 in 2 T along y: radius about 0.31 m, 500 steps per turn.
    const double mass = 9.382720813e8, charge = 1, field = 2, betaGamma = 0.2;
    const double gamma = std::sqrt(1 + betaGamma * betaGamma);
    const double period =
            Physics::two_pi * gamma * mass / (Physics::c * Physics::c * charge * field);
    const unsigned stepsPerTurn = 500;
    const double dt             = period / stepsPerTurn;
    const auto uniformField = [&](const Vector&, const Vector&, double, bool, Vector&, Vector& b) {
        b(1) = field;
        return false;
    };

    State state{Vector(0), Vector(0, 0, betaGamma)};
    const track_reference::LaunchPlane plane(state.position, state.momentum);
    unsigned turns = 0;
    for (unsigned step = 1; step <= 3 * stepsPerTurn + stepsPerTurn / 2; ++step) {
        const State end =
                track_reference::advance(state, dt, step * dt, mass, charge, uniformField);
        if (plane.passedForward(state.position, end.position, end.momentum)) ++turns;
        state = end;
        if (step % stepsPerTurn == stepsPerTurn / 2) EXPECT_EQ(turns, step / stepsPerTurn) << step;
    }
    EXPECT_EQ(turns, 3u);
}
