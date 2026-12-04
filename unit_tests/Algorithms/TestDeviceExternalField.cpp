#include <unistd.h>
#include <array>
#include <filesystem>
#include <fstream>
#include "AbsBeamline/CyclotronSector.h"
#include "AbsBeamline/ScalingFFAMagnet.h"
#include "AbsBeamline/VariableRFCavity.h"
#include "Algorithms/DefaultVisitor.h"
#include "Algorithms/DeviceExternalField.h"
#include "Algorithms/ExternalFieldRayTracker.h"
#include "Algorithms/PartData.h"
#include "Algorithms/PolynomialTimeDependence.h"
#include "Attributes/Attributes.h"
#include "BeamlineCore/ConstantFocusingRep.h"
#include "BeamlineCore/DriftRep.h"
#include "BeamlineCore/MarkerRep.h"
#include "BeamlineCore/MultipoleRep.h"
#include "BeamlineCore/RBendRep.h"
#include "BeamlineCore/SBendRep.h"
#include "Beamlines/FlaggedBeamline.h"
#include "Elements/OpalBeamline.h"
#include "PartBunch/PartBunch.h"
#include "Structure/Beam.h"
#include "Utilities/OpalException.h"
#include "gtest/gtest.h"

using Vector = device_external::Vector;

namespace {
    struct MagneticFieldKernel {
        device_external::Lattice device;
        Kokkos::View<Vector*> points;
        Kokkos::View<Vector*> fields;

        KOKKOS_INLINE_FUNCTION void operator()(int i) const {
            fields(i) = device.magnetic(points(i));
        }
    };

    struct SupportKernel {
        Kokkos::View<const device_external::Element*> elements;
        Kokkos::View<Vector*> points;
        Kokkos::View<int*> flags;

        KOKKOS_INLINE_FUNCTION void operator()(int i) const {
            flags(i) = elements(0).contains(points(i));
        }
    };
}  // namespace

class DeviceExternalFieldTest : public ::testing::Test {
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

namespace {
    // Non-axis-aligned placement, misalignment and moving bunch frame. The
    // evaluator receives their ordinary composition, with no lattice assumptions.
    CoordinateSystemTrafo fieldTestFrame() {
        const double s = std::sin(.31) / std::sqrt(14.);
        const CoordinateSystemTrafo placed(
                Vector(.7, -.4, 1.2), Quaternion(std::cos(.31), s, 2 * s, 3 * s));
        const CoordinateSystemTrafo misaligned(
                Vector(.001, -.002, .003), Quaternion(std::cos(.07), std::sin(.07), 0., 0.));
        const CoordinateSystemTrafo bunch(
                Vector(-.2, .1, .5), Quaternion(std::cos(.13), 0., 0., std::sin(.13)));
        return misaligned * placed * bunch;
    }

    void setFieldTestParticles(
            const std::shared_ptr<ParticleContainer_t>& pc, const std::vector<Vector>& points) {
        auto r = pc->R.getHostMirror();
        for (size_t i = 0; i < points.size(); ++i)
            r(i) = points[i];
        Kokkos::deep_copy(pc->R.getView(), r);
        Kokkos::deep_copy(pc->P.getView(), Vector(.2, -.3, 1.1));
        Kokkos::deep_copy(pc->E.getView(), Vector(.3, -.4, .5));
        Kokkos::deep_copy(pc->B.getView(), Vector(-.7, .2, .6));
        if (pc->hasSpin()) Kokkos::deep_copy(pc->Pol.getView(), Vector(.3, .4, .2));
    }

    void expectUnmoved(
            const std::shared_ptr<ParticleContainer_t>& pc, const std::vector<Vector>& points) {
        const auto r = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
        const auto p = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->P.getView());
        const auto pol =
                Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->Pol.getView());
        for (size_t i = 0; i < points.size(); ++i)
            for (unsigned d = 0; d < 3; ++d) {
                EXPECT_EQ(r(i)(d), points[i](d));
                EXPECT_EQ(p(i)(d), Vector(.2, -.3, 1.1)(d));
                if (pc->hasSpin()) EXPECT_EQ(pol(i)(d), Vector(.3, .4, .2)(d));
            }
    }

    struct OverriddenFFA : ScalingFFAMagnet {
        OverriddenFFA() : ScalingFFAMagnet("overridden") {}
        void apply(const std::shared_ptr<ParticleContainer_t>&) override {}
    };
    struct OverriddenRF : VariableRFCavity {
        OverriddenRF() : VariableRFCavity("overridden") {}
        void apply(const std::shared_ptr<ParticleContainer_t>&) override {}
    };
}  // namespace

TEST_F(DeviceExternalFieldTest, FramedFFAMatchesRoundTripsForGeneralModelsOrdersAndEmptyRanks) {
    Beam beam;
    Attributes::setRealArray(*beam.findAttribute("POLARIZATION"), {.3, .4, .2});
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
    const auto pc = bunch.getParticleContainer();
    ASSERT_TRUE(pc->hasSpin());
    const auto frame    = fieldTestFrame();
    const double radius = 3.7;
    std::vector<Vector> points;
    // Empty odd ranks exercise local ownership without skipping collective setup.
    if (ippl::Comm->rank() % 2 == 0)
        for (double phi : {-.26, -.1, .04, .2, .31})
            for (double y : {-.16, -.002, 0., .003, .16})
                points.push_back(frame.transformFrom(
                        Vector(radius * (std::cos(phi) - 1), y, radius * std::sin(phi))));
    pc->createParticles(points.size());
    const std::vector<std::shared_ptr<endfieldmodel::EndFieldModel>> models{
            std::make_shared<endfieldmodel::Tanh>(.08, .035, 20),
            std::make_shared<endfieldmodel::Enge>(
                    std::vector<double>{.23, .87, -.12, .041}, .08, .035),
            std::make_shared<endfieldmodel::AsymmetricEnge>(
                    std::vector<double>{-.19, .67, .08}, .09, .04,
                    std::vector<double>{.31, 1.17, -.09, .02}, .07, .03)};
    for (double sign : {1., -1.}) {
        ScalingFFAMagnet magnet("general-frame");
        magnet.setR0(sign * radius);
        magnet.setRMin(2.9);
        magnet.setRMax(4.6);
        magnet.setVerticalExtent(.15);
        magnet.setAzimuthalExtent(.25);
        magnet.setPhiStart(.03);
        magnet.setTanDelta(.47);
        magnet.setFieldIndex(5.3);
        magnet.setDipoleConstant(-.61);
        for (const auto& model : models) {
            magnet.setEndField(model);
            for (size_t order = 0; order <= 12; ++order) {
                SCOPED_TRACE(::testing::Message() << "sign " << sign << " order " << order);
                magnet.setMaxOrder(order);
                magnet.initialise();
                setFieldTestParticles(pc, points);
                pc->transformBunch(frame);
                magnet.apply(pc);
                pc->transformBunch(frame.inverted());
                const auto legacy =
                        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());
                setFieldTestParticles(pc, points);
                ASSERT_TRUE(device_external::applyInBunchFrame(magnet, pc, frame));
                expectUnmoved(pc, points);
                const auto b =
                        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());
                const auto e =
                        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->E.getView());
                for (size_t i = 0; i < points.size(); ++i) {
                    Vector local(0.);
                    magnet.getFieldValue(frame.transformTo(points[i]), local);
                    const Vector expected = Vector(-.7, .2, .6) + frame.rotateFrom(local);
                    for (unsigned d = 0; d < 3; ++d) {
                        EXPECT_NEAR(
                                b(i)(d), legacy(i)(d), 2e-13 * std::max(1., std::abs(expected(d))));
                        EXPECT_NEAR(
                                b(i)(d), expected(d), 2e-13 * std::max(1., std::abs(expected(d))));
                        EXPECT_DOUBLE_EQ(e(i)(d), Vector(.3, -.4, .5)(d));
                    }
                }
            }
        }
        magnet.setDipoleConstant(0.);
        setFieldTestParticles(pc, points);
        ASSERT_TRUE(device_external::applyInBunchFrame(magnet, pc, frame));
        const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());
        expectUnmoved(pc, points);
        for (size_t i = 0; i < points.size(); ++i)
            for (unsigned d = 0; d < 3; ++d)
                EXPECT_DOUBLE_EQ(b(i)(d), Vector(-.7, .2, .6)(d));
    }
}

TEST_F(DeviceExternalFieldTest, FramedRFAccumulatesInOrderAtMidpointWithExactNativeSupport) {
    Beam beam;
    Attributes::setRealArray(*beam.findAttribute("POLARIZATION"), {.3, .4, .2});
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
    bunch.setT(2.1e-9);
    bunch.setdT(1.3e-9);
    const auto pc = bunch.getParticleContainer();
    const std::vector<Vector> local{Vector(0., 0., 0.),         Vector(0., 0., .2),
                                    Vector(.1, .05, .1),        Vector(-.1, -.05, .1),
                                    Vector(.10000001, 0., .1),  Vector(0., -.05000001, .1),
                                    Vector(0., 0., -.00000001), Vector(.01, -.02, .04)};
    const size_t count = ippl::Comm->rank() % 2 == 0 ? local.size() : 0;
    pc->createParticles(count);
    VariableRFCavity cavity("framed-rf");
    cavity.setLength(.2);
    cavity.setWidth(.2);
    cavity.setHeight(.1);
    cavity.setAmplitudeModel(
            std::make_shared<PolynomialTimeDependence>(std::vector<double>{.7, 1e6}));
    cavity.setFrequencyModel(
            std::make_shared<PolynomialTimeDependence>(std::vector<double>{3.1, 2e7}));
    cavity.setPhaseModel(
            std::make_shared<PolynomialTimeDependence>(std::vector<double>{.31, -1e7}));
    cavity.initialise(&bunch);
    for (const auto& frame : {CoordinateSystemTrafo(), fieldTestFrame()}) {
        std::vector<Vector> points;
        for (size_t i = 0; i < count; ++i)
            points.push_back(frame.transformFrom(local[i]));
        setFieldTestParticles(pc, points);
        // Repeated, overlapping occurrences preserve ordered additive fields.
        for (int occurrence = 0; occurrence < 3; ++occurrence) {
            pc->transformBunch(frame);
            cavity.apply(pc);
            pc->transformBunch(frame.inverted());
        }
        const auto legacy =
                Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->E.getView());
        setFieldTestParticles(pc, points);
        for (int occurrence = 0; occurrence < 3; ++occurrence)
            ASSERT_TRUE(device_external::applyInBunchFrame(cavity, pc, frame));
        expectUnmoved(pc, points);
        const auto e = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->E.getView());
        const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());
        for (size_t i = 0; i < points.size(); ++i) {
            Vector contribution(0.), ignored(0.);
            cavity.apply(
                    frame.transformTo(points[i]), Vector(0.), bunch.getT() + .5 * bunch.getdT(),
                    contribution, ignored);
            const Vector expected = Vector(.3, -.4, .5) + 3. * frame.rotateFrom(contribution);
            for (unsigned d = 0; d < 3; ++d) {
                EXPECT_NEAR(e(i)(d), expected(d), 2e-13 * std::max(1., std::abs(expected(d))));
                // Boundary points are checked against the native scalar formula:
                // repeated legacy position round trips can move a point across a face.
                if (i >= 4)
                    EXPECT_NEAR(e(i)(d), legacy(i)(d), 2e-13 * std::max(1., std::abs(expected(d))));
                EXPECT_DOUBLE_EQ(b(i)(d), Vector(-.7, .2, .6)(d));
            }
        }
    }
}

TEST_F(DeviceExternalFieldTest, UnsupportedFieldCapabilityLeavesAllParticleStateUntouched) {
    Beam beam;
    Attributes::setRealArray(*beam.findAttribute("POLARIZATION"), {.3, .4, .2});
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
    const auto pc = bunch.getParticleContainer();
    const std::vector<Vector> points{Vector(.1, .2, .3)};
    pc->createParticles(points.size());
    setFieldTestParticles(pc, points);
    OverriddenFFA customFFA;
    OverriddenRF customRF;
    MultipoleRep other("other-model");
    for (auto* element : std::vector<ElementBase*>{&customFFA, &customRF, &other})
        EXPECT_FALSE(device_external::applyInBunchFrame(*element, pc, fieldTestFrame()));
    expectUnmoved(pc, points);
    const auto e = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->E.getView());
    const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());
    for (unsigned d = 0; d < 3; ++d) {
        EXPECT_DOUBLE_EQ(e(0)(d), Vector(.3, -.4, .5)(d));
        EXPECT_DOUBLE_EQ(b(0)(d), Vector(-.7, .2, .6)(d));
    }
}

TEST_F(DeviceExternalFieldTest, OrderedCandidatesPreserveOccurrencesAndRejectUnknowns) {
    Beam beam;
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
    FlaggedBeamline line;
    DefaultVisitor visitor(line, false, false);
    OpalBeamline lattice;
    for (const auto* name : {"shared", "other", "shared"}) {
        DriftRep drift(name);
        drift.getGeometry().setElementLength(1.);
        drift.setCSTrafoGlobal2Local(CoordinateSystemTrafo());
        drift.fixPosition();
        lattice.visit(drift, visitor, bunch);
    }
    const auto declared = lattice.getElementByType(ElementType::ANY);
    const auto first = declared.front(), last = declared.back();
    ASSERT_NE(first, last);
    ASSERT_EQ(first->getName(), last->getName());
    lattice.prepareSections();
    std::set<std::shared_ptr<ElementBase>> selected;
    selected.insert(last);
    selected.insert(first);
    const std::vector<std::shared_ptr<ElementBase>> expected{first, last};
    EXPECT_EQ(device_external::orderedCandidates(lattice, selected), expected);
    EXPECT_TRUE(device_external::orderedCandidates(lattice, {}).empty());

    // A merge can repeat an existing pointer. Retain set selection semantics,
    // without accidentally merging distinct occurrences that share a name.
    OpalBeamline duplicate = lattice;
    lattice.merge(duplicate);
    lattice.prepareSections();
    EXPECT_EQ(device_external::orderedCandidates(lattice, selected), expected);
    EXPECT_EQ(device_external::orderedCandidates(lattice, lattice.getElements()).size(), 3u);
    selected.insert(std::make_shared<DriftRep>("shared"));
    EXPECT_THROW(device_external::orderedCandidates(lattice, selected), OpalException);
    EXPECT_THROW(device_external::orderedCandidates(lattice, {nullptr}), OpalException);
}

TEST_F(DeviceExternalFieldTest, PreparedOrderMakesDeviceFrameAndFieldWorkIndependentOfAddresses) {
    Beam beam;
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
    const auto particles = bunch.getParticleContainer();
    particles->createParticles(3);
    FlaggedBeamline line;
    DefaultVisitor visitor(line, false, false);
    std::array<std::array<double, 36>, 2> snapshots{};
    const std::array<std::string, 3> names{"first", "second", "third"};
    for (unsigned arrangement = 0; arrangement < 2; ++arrangement) {
        OpalBeamline lattice;
        for (unsigned i = 0; i < 3; ++i) {
            MultipoleRep magnet("unassigned");
            magnet.getGeometry().setElementLength(3.);
            lattice.visit(magnet, visitor, bunch);
        }
        // Assign physical roles AFTER allocating the occurrences. This forces
        // opposite pointer-to-physics order, independent of allocator behavior.
        const auto allocated = lattice.getElements();
        unsigned index       = 0;
        for (const auto& occurrence : allocated) {
            const unsigned role = arrangement == 0 ? index : 2 - index;
            auto& magnet        = dynamic_cast<Multipole&>(*occurrence);
            magnet.setName(names[role]);
            magnet.setNormalComponent(0, 0.4 * (role + 1));
            magnet.setNormalComponent(1, 0.2 * (role + 1));
            magnet.setSkewComponent(1, 0.07 * (role + 1));
            magnet.setAperture(ApertureType::RECTANGULAR, {2., 2.});
            const double angle = 0.11 + 0.19 * role;
            magnet.setCSTrafoGlobal2Local(CoordinateSystemTrafo(
                    Vector(0.03 * (role + 1), -0.05 * (role + 1), -0.7),
                    Quaternion(std::cos(angle / 2), 0., std::sin(angle / 2), 0.)));
            magnet.fixPosition();
            ++index;
        }
        lattice.prepareSections();
        ASSERT_EQ((*allocated.begin())->getName(), names[arrangement == 0 ? 0 : 2]);
        std::set<std::shared_ptr<ElementBase>> selected;
        for (auto it = allocated.rbegin(); it != allocated.rend(); ++it)
            selected.insert(*it);
        const auto ordered = device_external::orderedCandidates(lattice, selected);
        ASSERT_EQ(ordered.size(), names.size());
        for (unsigned i = 0; i < names.size(); ++i)
            EXPECT_EQ(ordered[i]->getName(), names[i]);

        auto r = Kokkos::create_mirror(particles->R.getView());
        auto p = Kokkos::create_mirror(particles->P.getView());
        for (unsigned i = 0; i < 3; ++i) {
            r(i) = Vector(0.0123456789 * (i + 1), -0.0234567891 * (i + 1), 0.3123456789);
            p(i) = Vector(0.0034567891 * (i + 1), -0.0045678912 * (i + 1), 0.0734567891);
        }
        Kokkos::deep_copy(particles->R.getView(), r);
        Kokkos::deep_copy(particles->P.getView(), p);
        Kokkos::deep_copy(particles->E.getView(), Vector(0.123456789, -0.234567891, 0.345678912));
        Kokkos::deep_copy(particles->B.getView(), Vector(0.));
        // Exercise the actual device element kernel and the same R/P/E/B
        // round trips used by production, including overlapping field supports.
        for (const auto& element : ordered) {
            const auto transform = lattice.getCSTrafoLab2Local(element);
            particles->transformBunch(transform);
            element->apply(particles);
            particles->transformBunch(transform.inverted());
        }
        const auto outR =
                Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), particles->R.getView());
        const auto outP =
                Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), particles->P.getView());
        const auto outE =
                Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), particles->E.getView());
        const auto outB =
                Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), particles->B.getView());
        for (unsigned i = 0; i < 3; ++i) {
            EXPECT_GT(dot(outB(i), outB(i)), 0.1);
            for (unsigned d = 0; d < 3; ++d) {
                snapshots[arrangement][12 * i + d]     = outR(i)(d);
                snapshots[arrangement][12 * i + 3 + d] = outP(i)(d);
                snapshots[arrangement][12 * i + 6 + d] = outE(i)(d);
                snapshots[arrangement][12 * i + 9 + d] = outB(i)(d);
            }
        }
    }
    for (unsigned i = 0; i < snapshots[0].size(); ++i) {
        EXPECT_TRUE(std::isfinite(snapshots[0][i]));
        EXPECT_EQ(snapshots[0][i], snapshots[1][i]) << "phase/field component " << i;
    }
}

TEST_F(DeviceExternalFieldTest, ThinMagnetDeviceImpulseEnergyAndSpectators) {
    Beam beam;
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
    FlaggedBeamline line;
    DefaultVisitor visitor(line, false, false);
    OpalBeamline lattice;
    MultipoleRep magnet("thin");
    magnet.getGeometry().setElementLength(0.003);
    magnet.setNormalComponent(0, 0.8);
    ASSERT_DOUBLE_EQ(magnet.getNormalComponent(0), 0.8);
    magnet.setAperture(ApertureType::RECTANGULAR, {0.02, 0.02});
    magnet.setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector(0, 0, 0.01), Quaternion()));
    magnet.fixPosition();
    lattice.visit(magnet, visitor, bunch);
    lattice.prepareSections();
    ASSERT_TRUE(device_external::Builder::supports(lattice));
    const auto device = device_external::Builder::build(lattice);
    const double mass = 9.382720813e8, dt = 0.1 * std::sqrt(2.) / Physics::c;
    Kokkos::View<Vector*> r("r", 3), p("p", 3), e("e", 3), b("b", 3);
    auto rh = Kokkos::create_mirror_view(r);
    rh(0) = rh(2) = Vector(0);
    rh(1)         = Vector(0.1, 0, 0);
    Kokkos::deep_copy(r, rh);
    Kokkos::deep_copy(p, Vector(0, 0, 1));
    ASSERT_EQ(device.transport(r, p, e, b, 3, {}, dt, mass, 1), 0);
    const auto result    = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), p);
    const auto positions = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), r);
    EXPECT_NEAR(result(0)(0), -Physics::c * 0.8 * 0.003 / mass, 2e-13);
    EXPECT_NEAR(dot(result(0), result(0)), 1., 2e-13);
    EXPECT_DOUBLE_EQ(result(1)(0), 0.);  // Exact spatial support, not an infinite slab.
    for (unsigned d = 0; d < 3; ++d) {
        EXPECT_DOUBLE_EQ(result(0)(d), result(2)(d));
        EXPECT_DOUBLE_EQ(positions(0)(d), positions(2)(d));
    }
    const PartData reference(1., mass, 1e6);
    ExternalFieldRayTracker host(lattice, reference);
    ExternalFieldRayTracker::State start;
    start.momentum      = Vector(0, 0, 1);
    const auto expected = host.advance(start, dt);
    for (unsigned d = 0; d < 3; ++d) {
        EXPECT_NEAR(positions(0)(d), expected.position(d), 2e-13);
        EXPECT_NEAR(result(0)(d), expected.momentum(d), 2e-13);
    }
    EXPECT_EQ(device.transport(r, p, e, b, 3, {}, 0, mass, 1), 3);
}

TEST_F(DeviceExternalFieldTest, DeviceFieldsMatchPlacedHostBendsWithFringesAndMultipole) {
    Beam beam;
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
    for (int kind = 0; kind < 3; ++kind) {
        FlaggedBeamline line;
        DefaultVisitor visitor(line, false, false);
        OpalBeamline lattice;
        SBendRep sector("sector");
        RBendRep rectangular("rectangular");
        MultipoleRep quad("quad");
        sector.getGeometry() = Geometry::makeSBend(1., 0.5);
        rectangular.getGeometry().setElementLength(1.);
        quad.getGeometry().setElementLength(1.);
        sector.setFieldComponents({0.8, 0.3}, {0.1, -0.2});
        rectangular.setFieldComponents({0.8, 0.3}, {0.1, -0.2});
        sector.setFullGap(0.03);
        rectangular.setFullGap(0.03);
        sector.setFringeIntegral(0.4);
        rectangular.setFringeIntegral(0.4);
        quad.setNormalComponent(0, 0.8);
        quad.setNormalComponent(1, 0.3);
        quad.setSkewComponent(0, 0.1);
        quad.setSkewComponent(1, -0.2);
        ElementBase& element = kind == 0   ? static_cast<ElementBase&>(sector)
                               : kind == 1 ? static_cast<ElementBase&>(rectangular)
                                           : static_cast<ElementBase&>(quad);
        const CoordinateSystemTrafo frame(
                Vector(1., -2., 0.3), Quaternion(std::cos(0.2), 0., std::sin(0.2), 0.));
        element.setCSTrafoGlobal2Local(frame);
        element.fixPosition();
        element.setAperture(ApertureType::ELLIPTICAL, {0.2, 0.1});
        lattice.visit(element, visitor, bunch);
        lattice.prepareSections();
        ASSERT_TRUE(device_external::Builder::supports(lattice));
        const auto device = device_external::Builder::build(lattice);
        Kokkos::View<Vector*> points("points", 7), fields("fields", 7);
        auto input           = Kokkos::create_mirror_view(points);
        const Vector local[] = {Vector(0.01, 0.02, -0.02), Vector(0.01, 0.02, 0.02),
                                Vector(-0.06, 0.01, 0.49), Vector(-0.23, 0.01, 0.97),
                                Vector(0, 0, 1.04),        Vector(0.5, 0, 0.5),
                                Vector(0, 0.2, 0.5)};
        for (unsigned i = 0; i < 7; ++i)
            input(i) = frame.transformFrom(local[i]);
        Kokkos::deep_copy(points, input);
        Kokkos::parallel_for("test spatial field", 7, MagneticFieldKernel{device, points, fields});
        const auto output = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), fields);
        for (unsigned i = 0; i < 7; ++i) {
            Vector electric(0), expected(0);
            lattice.getFieldAt(input(i), Vector(0, 0, 1), 0., electric, expected);
            for (unsigned d = 0; d < 3; ++d)
                EXPECT_NEAR(output(i)(d), expected(d), 2e-13);
        }
    }
}

TEST_F(DeviceExternalFieldTest, FrameTransformAndReverseDriftStayOnDevice) {
    device_external::Lattice lattice;
    const CoordinateSystemTrafo frame(
            Vector(1, 2, 3), Quaternion(std::cos(0.3), 0., std::sin(0.3), 0.));
    const device_external::Rigid deviceFrame{frame.getOrigin(), frame.getRotationMatrix()};
    Kokkos::View<Vector*> r("r", 1), p("p", 1), e("e", 1), b("b", 1);
    const Vector start(0.01, 0.02, 0.03), momentum(0.1, 0.2, 1.);
    Kokkos::deep_copy(r, start);
    Kokkos::deep_copy(p, momentum);
    ASSERT_EQ(lattice.transport(r, p, e, b, 1, deviceFrame, 1e-10, 1e9, -1.), 0);
    auto forward = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), r);
    for (unsigned d = 0; d < 3; ++d)
        EXPECT_NEAR(
                forward(0)(d),
                start(d)
                        + Physics::c * 1e-10 * momentum(d) / std::sqrt(1 + dot(momentum, momentum)),
                2e-15);
    ASSERT_EQ(lattice.transport(r, p, e, b, 1, deviceFrame, -1e-10, 1e9, -1.), 0);
    const auto backward = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), r);
    for (unsigned d = 0; d < 3; ++d)
        EXPECT_NEAR(backward(0)(d), start(d), 2e-15);
    EXPECT_EQ(lattice.transport(r, p, e, b, 1, deviceFrame, 1e-10, 0, 1), 1);
}

TEST_F(DeviceExternalFieldTest, UniformRFCavityGeometryUsesItsWidthAndRejectsMagneticOnlyOracle) {
    Beam beam;
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
    FlaggedBeamline line;
    DefaultVisitor visitor(line, false, false);
    OpalBeamline lattice;
    VariableRFCavity cavity("buncher");
    cavity.setLength(0.1);
    cavity.setWidth(0.4);
    cavity.setHeight(0.2);
    // Generic aperture loss is distinct from RF WIDTH/HEIGHT field support.
    cavity.setAperture(ApertureType::RECTANGULAR, {1e-5, 1e-5});
    cavity.setCSTrafoGlobal2Local(CoordinateSystemTrafo());
    cavity.fixPosition();
    lattice.visit(cavity, visitor, bunch);
    lattice.prepareSections();
    ASSERT_TRUE(device_external::Builder::supports(lattice));
    const auto device = device_external::Builder::build(lattice);
    EXPECT_FALSE(device.magneticOnly);
    EXPECT_DOUBLE_EQ(device.maximumStep, 0.1 / (4 * Physics::c));
    Kokkos::View<Vector*> points("RF support points", 8);
    auto input = Kokkos::create_mirror_view(points);
    input(0)   = Vector(0, 0, 0);
    input(1)   = Vector(0, 0, 0.1);
    input(2)   = Vector(0.2, 0, 0.05);
    input(3)   = Vector(-0.2, 0.1, 0.05);
    input(4)   = Vector(0.201, 0, 0.05);
    input(5)   = Vector(0, -0.101, 0.05);
    input(6)   = Vector(0, 0, -1e-8);
    input(7)   = Vector(0.1, 0.01, 0.05);
    Kokkos::deep_copy(points, input);
    Kokkos::View<int*> flags("RF support flags", 8);
    Kokkos::parallel_for("RF support check", 8, SupportKernel{device.elements, points, flags});
    const auto actual = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), flags);
    for (int i = 0; i < 8; ++i)
        EXPECT_EQ(bool(actual(i)), cavity.isInside(input(i)));
    device_external::State state;
    state.momentum = Vector(0, 0, 1);
    EXPECT_FALSE(device.advance(state, 1e-12, 9.38e8, 1));
    auto stored = std::dynamic_pointer_cast<VariableRFCavity>(*lattice.getElements().begin());
    ASSERT_TRUE(stored);
    stored->setHeight(0);
    EXPECT_FALSE(device_external::Builder::supports(lattice));
    EXPECT_THROW(device_external::Builder::build(lattice), OpalException);
}

TEST_F(DeviceExternalFieldTest, RejectsUnimplementedDeviceFieldInsteadOfHostFallback) {
    Beam beam;
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
    FlaggedBeamline line;
    DefaultVisitor visitor(line, false, false);
    OpalBeamline lattice;
    MultipoleRep sextupole("sextupole");
    sextupole.getGeometry().setElementLength(1);
    sextupole.setNormalComponent(2, 0.5);
    sextupole.setCSTrafoGlobal2Local(CoordinateSystemTrafo());
    sextupole.fixPosition();
    lattice.visit(sextupole, visitor, bunch);
    lattice.prepareSections();
    EXPECT_FALSE(device_external::Builder::supports(lattice));
    EXPECT_THROW(device_external::Builder::build(lattice), OpalException);
    auto stored = *lattice.getElements().begin();
    dynamic_cast<Multipole&>(*stored).setNormalComponent(2, 0.);
    EXPECT_TRUE(device_external::Builder::supports(lattice));
    dynamic_cast<Multipole&>(*stored).setSkewComponent(3, 0.25);
    EXPECT_FALSE(device_external::Builder::supports(lattice));
    EXPECT_THROW(device_external::Builder::build(lattice), OpalException);
    dynamic_cast<Multipole&>(*stored).setSkewComponent(3, 0.);
    EXPECT_TRUE(device_external::Builder::supports(lattice));
    stored->setMisalignment(CoordinateSystemTrafo(Vector(1e-4, 0, 0), Quaternion()));
    EXPECT_FALSE(device_external::Builder::supports(lattice));
    EXPECT_THROW(device_external::Builder::build(lattice), OpalException);
    stored->setMisalignment(
            CoordinateSystemTrafo(Vector(0), Quaternion(std::cos(0.1), 0., std::sin(0.1), 0.)));
    EXPECT_FALSE(device_external::Builder::supports(lattice));
    EXPECT_THROW(device_external::Builder::build(lattice), OpalException);
    stored->setMisalignment(CoordinateSystemTrafo());
    EXPECT_TRUE(device_external::Builder::supports(lattice));
}

TEST_F(DeviceExternalFieldTest,
       EligibilityAcceptsPassivesAndRejectsOtherFieldModelsWithoutMutation) {
    Beam beam;
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
    FlaggedBeamline line;
    DefaultVisitor visitor(line, false, false);
    OpalBeamline lattice;
    DriftRep drift("drift");
    drift.getGeometry().setElementLength(1.);
    drift.setCSTrafoGlobal2Local(CoordinateSystemTrafo());
    drift.fixPosition();
    MarkerRep marker("marker");
    marker.setCSTrafoGlobal2Local(CoordinateSystemTrafo());
    marker.fixPosition();
    lattice.visit(drift, visitor, bunch);
    lattice.visit(marker, visitor, bunch);
    lattice.prepareSections();
    const auto before = lattice.getElements();
    ASSERT_EQ(before.size(), 2u);
    EXPECT_TRUE(device_external::Builder::supports(lattice));
    EXPECT_TRUE(device_external::Builder::supports(lattice));
    EXPECT_EQ(lattice.getElements(), before);
    EXPECT_NO_THROW(device_external::Builder::build(lattice));

    ConstantFocusingRep other("other-field-model");
    other.getGeometry().setElementLength(1.);
    other.setCSTrafoGlobal2Local(CoordinateSystemTrafo());
    other.fixPosition();
    lattice.visit(other, visitor, bunch);
    lattice.prepareSections();
    const auto unsupported = lattice.getElements();
    EXPECT_FALSE(device_external::Builder::supports(lattice));
    EXPECT_EQ(lattice.getElements(), unsupported);
    EXPECT_THROW(device_external::Builder::build(lattice), OpalException);
}

TEST_F(DeviceExternalFieldTest, CyclotronSectorRetainsItsMappedTrackingPath) {
    // A real mapped sector must remain on its established device field path.
    // Use the same synthetic PSI-map layout as TestCyclotronSector.
    const auto filename = std::filesystem::temp_directory_path()
                          / ("opalx-ring-eligibility-" + std::to_string(getpid()) + ".map");
    {
        std::ofstream out(filename);
        out << "1000 100 0 5.625\n";
        for (int i = 0; i < 13; ++i)
            out << "header ";
        out << "5 8 a b c d e 2 a b c d 0.100000000E+01-0.100000000E+01 a b c d e f LREC= a b c d "
               "e\n";
        for (int i = 0; i < 5; ++i) {
            if (i) out << "a b c d e f\n";
            for (int channel = 0; channel < 4; ++channel)
                for (int j = 0; j < 8; ++j)
                    out << (channel == 0 ? 10. : 0.) << ' ';
            out << '\n';
        }
    }
    const auto map = CyclotronSectorFieldMap::read(filename.string());
    std::filesystem::remove(filename);
    Beam beam;
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
    FlaggedBeamline line;
    DefaultVisitor visitor(line, false, false);
    OpalBeamline lattice;
    CyclotronSector sector("mapped-cyclotron-sector");
    sector.configure(map, 8, -0.05, 0.05, 1., {});
    sector.setCSTrafoGlobal2Local(CoordinateSystemTrafo());
    sector.fixPosition();
    lattice.visit(sector, visitor, bunch);
    lattice.prepareSections();
    const auto before = lattice.getElements();
    ASSERT_EQ(before.size(), 1u);
    ASSERT_EQ((*before.begin())->getType(), ElementType::CYCLOTRONSECTOR);
    EXPECT_FALSE(device_external::Builder::supports(lattice));
    EXPECT_THROW(device_external::Builder::build(lattice), OpalException);
    EXPECT_EQ(lattice.getElements(), before);
    Vector electric(0.), magnetic(0.);
    (*before.begin())->apply(Vector(0., 0., 0.1), Vector(0., 0., 0.4), 0., electric, magnetic);
    EXPECT_NEAR(magnetic(1), 1., 1e-14);
}

TEST_F(DeviceExternalFieldTest, EligibilityRejectsHigherBendComponentsButAllowsZeroPadding) {
    Beam beam;
    PartBunch_t bunch(
            {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
    for (unsigned kind = 0; kind < 2; ++kind) {
        FlaggedBeamline line;
        DefaultVisitor visitor(line, false, false);
        OpalBeamline lattice;
        SBendRep sector("sector");
        RBendRep rectangular("rectangular");
        sector.getGeometry() = Geometry::makeSBend(1., 0.2);
        rectangular.getGeometry().setElementLength(1.);
        sector.setFieldComponents({1., 0.2, 0.}, {0.3, 0.4, 0.});
        rectangular.setFieldComponents({1., 0.2, 0.}, {0.3, 0.4, 0.});
        ElementBase& element = kind == 0 ? static_cast<ElementBase&>(sector)
                                         : static_cast<ElementBase&>(rectangular);
        element.setCSTrafoGlobal2Local(CoordinateSystemTrafo());
        element.fixPosition();
        lattice.visit(element, visitor, bunch);
        lattice.prepareSections();
        ASSERT_TRUE(device_external::Builder::supports(lattice));
        EXPECT_NO_THROW(device_external::Builder::build(lattice));
        const auto stored = *lattice.getElements().begin();
        for (bool normal : {true, false}) {
            const std::vector<double> normalCoefficients = {1., 0.2, normal ? 0.1 : 0.};
            const std::vector<double> skewCoefficients   = {0.3, 0.4, normal ? 0. : 0.1};
            if (kind == 0)
                dynamic_cast<SBend&>(*stored).setFieldComponents(
                        normalCoefficients, skewCoefficients);
            else
                dynamic_cast<RBend&>(*stored).setFieldComponents(
                        normalCoefficients, skewCoefficients);
            EXPECT_FALSE(device_external::Builder::supports(lattice));
            EXPECT_THROW(device_external::Builder::build(lattice), OpalException);
        }
    }
}

TEST_F(DeviceExternalFieldTest, ScalingFFASpiralSupportMatchesElementAndAccumulatesFringes) {
    Beam beam;
    FlaggedBeamline line;
    DefaultVisitor visitor(line, false, false);
    const double pi = std::acos(-1.), radius = 4.42;
    for (double sign : {1., -1.}) {
        PartBunch_t bunch(
                {1.}, {1.}, {&beam}, {0}, 1., "LF2", opalx::spacecharge::CartesianDomainConfig3D{});
        OpalBeamline lattice;
        for (unsigned i = 0; i < 2; ++i) {
            ScalingFFAMagnet magnet("ffa" + std::to_string(i));
            magnet.setR0(sign * radius);
            magnet.setFieldIndex(7.717022064259446);
            magnet.setTanDelta(1.);
            magnet.setMaxOrder(4);
            magnet.setRMin(radius - 0.8);
            magnet.setRMax(radius + 1.2);
            magnet.setVerticalExtent(0.5);
            magnet.setAzimuthalExtent(2 * pi / 16);
            magnet.setPhiStart(0.04);
            magnet.setDipoleConstant(i == 0 ? -0.6532097983351404 : 0.502765236428169);
            magnet.setEndField(
                    std::make_shared<endfieldmodel::AsymmetricEnge>(
                            std::vector<double>{-1.3, 3.42, -1.2, 0.23}, 0.04, 0.12 / radius,
                            std::vector<double>{-1.3, 3.42, -1.2, 0.23}, 0.04, 0.12 / radius));
            magnet.initialise();
            magnet.setCSTrafoGlobal2Local(CoordinateSystemTrafo());
            magnet.fixPosition();
            lattice.visit(magnet, visitor, bunch);
        }
        lattice.prepareSections();
        ASSERT_TRUE(device_external::Builder::supports(lattice));
        auto device = device_external::Builder::build(lattice);
        EXPECT_FALSE(device.fieldOracleSupported);
        device_external::State state;
        EXPECT_FALSE(device.advance(state, 1e-12, 938e6, 1.));
        const auto source = lattice.getElements();
        auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), device.elements);
        for (const auto& element : source) {
            const auto& magnet = dynamic_cast<const ScalingFFAMagnet&>(*element);
            for (double r : {radius - 0.81, radius - 0.79, radius, radius + 1.19, radius + 1.21})
                for (double y : {-0.501, -0.499, 0., 0.499, 0.501})
                    for (double offset : {-0.394, -0.391, 0., 0.391, 0.394}) {
                        const double phi = 0.04 + std::log(r / radius) + offset;
                        const Vector point(
                                sign * (r * std::cos(phi) - radius), y, r * std::sin(phi));
                        EXPECT_EQ(host(0).contains(point), magnet.isInside(point));
                    }
        }
        const auto particles = bunch.getParticleContainer();
        particles->createParticles(1);
        const Vector point(sign * radius * (std::cos(0.04) - 1), 0.001, radius * std::sin(0.04));
        Vector expected(0);
        for (const auto& element : source) {
            Vector field(0);
            dynamic_cast<ScalingFFAMagnet&>(*element).getFieldValue(point, field);
            expected += field;
        }
        Kokkos::deep_copy(particles->R.getView(), point);
        Kokkos::deep_copy(particles->B.getView(), Vector(0));
        for (const auto& element : device_external::orderedCandidates(lattice, source))
            element->apply(particles);
        const auto fields =
                Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), particles->B.getView());
        for (unsigned d = 0; d < 3; ++d)
            EXPECT_NEAR(fields(0)(d), expected(d), 1e-12);
    }
}
