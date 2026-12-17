//
// Tests of the OpalBeamline dispatch to the elements near a container: the external fields in
// each element's frame, the aperture loss marks, and the self-field request of the element near
// the source (the first container).
//
#include <gtest/gtest.h>

#include "Ippl.h"

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "../RequestingElement.h"
#include "AbsBeamline/Multipole.h"
#include "Algorithms/Quaternion.hpp"
#include "Elements/OpalBeamline.h"
#include "PartBunch/PartBunch.h"
#include "Structure/Beam.h"
#include "Utilities/LogicalError.h"
#include "Utilities/OpalException.h"

#include <cmath>
#include <memory>
#include <vector>

extern Inform* gmsg;

namespace {
    using Vector = Vector_t<double, 3>;
    using opalx::test::RequestingElement;

    Vector unit(const Vector& v) { return v / std::sqrt(dot(v, v)); }

    class OpalBeamlineDispatchTest : public ::testing::Test {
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
            const auto beam = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
            bunch_m         = std::make_unique<PartBunch_t>(
                    std::vector{opalx::test::bunchBeam(*beam, 8)},
                    opalx::spacecharge::CartesianDomainConfig3D{});
            pc_m = bunch_m->getParticleContainer(0);
            // The reference frame sits 0.3 m downstream of the lab origin.
            pc_m->setToLabTrafo(toLab_m);
            pc_m->createParticles(positions_m.size());
            auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc_m->R.getView());
            auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc_m->P.getView());
            for (size_t i = 0; i < positions_m.size(); ++i) {
                R(i) = positions_m[i];
                P(i) = Vector({0.0, 0.0, 1.0});
            }
            Kokkos::deep_copy(pc_m->R.getView(), R);
            Kokkos::deep_copy(pc_m->P.getView(), P);
            bunch_m->resetPcActive();
            bunch_m->setTimeStep(1e-12);

            // A quadrupole over lab z in [0.2, 0.5) m with a 5 mm bore.
            quadrupole_m->getGeometry().setElementLength(0.3);
            quadrupole_m->setNormalComponent(1, 2.0);
            quadrupole_m->setAperture(ApertureType::RECTANGULAR, {5e-3, 5e-3});
            quadrupole_m->setCSTrafoGlobal2Local(
                    CoordinateSystemTrafo(Vector({0.0, 0.0, 0.2}), Quaternion()));
            quadrupole_m->fixPosition();
            beamline_m.addElement(quadrupole_m, *bunch_m);
            beamline_m.placeElements();
            beamline_m.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
        }

        /// A line of its own with @p elements, each placed by @p placement and misaligned by
        /// @p misalignment.
        std::unique_ptr<OpalBeamline> lineWith(
                const std::vector<std::shared_ptr<ElementBase>>& elements,
                const CoordinateSystemTrafo& placement,
                const CoordinateSystemTrafo& misalignment = CoordinateSystemTrafo()) {
            auto line = std::make_unique<OpalBeamline>();
            for (const auto& element : elements) {
                element->setCSTrafoGlobal2Local(placement);
                element->fixPosition();
                element->setMisalignment(misalignment);
                line->addElement(element, *bunch_m);
            }
            line->placeElements();
            line->buildElementMapping(defaultElementMappingGrid, defaultElementReach);
            return line;
        }

        template <class Attribute>
        static auto host(const Attribute& attribute) {
            return Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), attribute.getView());
        }

        const CoordinateSystemTrafo toLab_m{Vector({0.0, 0.0, -0.3}), Quaternion()};
        const StepTime time_m{2e-9, 1e-12, 7, 0.5};
        /// Away from the origin and rotated; the source overlaps an element of length 0.6 m.
        const CoordinateSystemTrafo placement_m{
                Vector({0.02, -0.01, 0.25}),
                getQuaternion(unit(Vector({0.3, -0.2, 1.0})), Vector({0, 0, 1}))};
        // Reference frame; local z of the quadrupole is z + 0.1. The first three are in its
        // body, the third outside its bore; the last two are in the drift behind it.
        const std::vector<Vector> positions_m{
                Vector({1e-3, 2e-3, 0.0}), Vector({-2e-3, 1e-3, 0.1}), Vector({8e-3, 0.0, 0.05}),
                Vector({1e-3, -1e-3, 0.4}), Vector({9e-3, 0.0, 0.45})};
        std::unique_ptr<PartBunch_t> bunch_m;
        std::shared_ptr<ParticleContainer_t> pc_m;
        std::shared_ptr<Multipole> quadrupole_m = std::make_shared<Multipole>("Q");
        OpalBeamline beamline_m;
    };

    TEST_F(OpalBeamlineDispatchTest, ExternalFieldsAreTheElementFieldInItsFrame) {
        beamline_m.applyExternalFields(*bunch_m);
        EXPECT_TRUE(pc_m->frame().isReference());

        auto R = host(pc_m->R), E = host(pc_m->E), B = host(pc_m->B);
        for (size_t i = 0; i < positions_m.size(); ++i) {
            const Vector local = quadrupole_m->getCSTrafoGlobal2Local().transformTo(
                    toLab_m.transformTo(positions_m[i]));
            Vector expectedE(0.0), expectedB(0.0);
            quadrupole_m->applyOnHost(local, 0.0, expectedE, expectedB);
            for (unsigned d = 0; d < 3; ++d) {
                EXPECT_NEAR(R(i)(d), positions_m[i](d), 1e-15) << i;
                EXPECT_EQ(E(i)(d), 0.0) << i;
                EXPECT_NEAR(B(i)(d), expectedB(d), 1e-15) << i;
                if (i >= 2) EXPECT_EQ(B(i)(d), 0.0) << i;
            }
        }
        // The particles in the bore feel the gradient.
        EXPECT_GT(std::abs(B(0)(0)), 1e-3);
        EXPECT_GT(std::abs(B(1)(1)), 1e-3);
    }

    TEST_F(OpalBeamlineDispatchTest, AperturesMarkOnlyParticlesOutsideTheBoreOfTheirElement) {
        const auto before = host(pc_m->R);
        EXPECT_EQ(beamline_m.applyElementApertures(*bunch_m), 1u);
        // Marks are counted once.
        EXPECT_EQ(beamline_m.applyElementApertures(*bunch_m), 0u);
        EXPECT_TRUE(pc_m->frame().isReference());

        const auto after   = host(pc_m->R);
        const auto invalid = host(pc_m->InvalidMask);
        for (size_t i = 0; i < positions_m.size(); ++i) {
            EXPECT_EQ(invalid(i), i == 2) << i;
            for (unsigned d = 0; d < 3; ++d)
                EXPECT_EQ(after(i)(d), before(i)(d)) << i;
        }
    }

    TEST_F(OpalBeamlineDispatchTest, LineWithoutRequestingElementAsksNothing) {
        EXPECT_FALSE(beamline_m.selfFieldRequest(*bunch_m, time_m));
        // Not even the element grid is searched: a line without one answers too, where every
        // search throws.
        OpalBeamline unmapped;
        EXPECT_THROW(unmapped.applyExternalFields(*bunch_m), LogicalError);
        EXPECT_FALSE(unmapped.selfFieldRequest(*bunch_m, time_m));
    }

    TEST_F(OpalBeamlineDispatchTest, RequestIsInTheLabFrameOfThePlacedElement) {
        const CoordinateSystemTrafo misalignment(
                Vector({1e-3, -2e-3, 4e-3}),
                getQuaternion(unit(Vector({0.0, 0.05, 1.0})), Vector({0, 0, 1})));
        const auto element = std::make_shared<RequestingElement>("REQUESTER", 0.6);
        const auto line    = lineWith({element}, placement_m, misalignment);

        const auto request = line->selfFieldRequest(*bunch_m, time_m);
        ASSERT_TRUE(request);
        ASSERT_EQ(element->queries.size(), 1u);
        const SelfFieldQuery& query = element->queries.front();
        EXPECT_EQ(query.time.t, time_m.t);
        EXPECT_EQ(query.time.dt, time_m.dt);
        EXPECT_EQ(query.time.step, time_m.step);
        EXPECT_EQ(query.time.fieldFraction, time_m.fieldFraction);

        // The middle of the element and its axes, from the placement and misalignment made here.
        const Vector middle =
                placement_m.transformFrom(misalignment.transformFrom(Vector({0, 0, 0.3})));
        ASSERT_TRUE(request->mirror);
        ASSERT_TRUE(request->witnessRegion);
        for (unsigned d = 0; d < 3; ++d) {
            EXPECT_NEAR(request->mirror->pointLab(d), middle(d), 1e-14) << d;
            for (unsigned k = 0; k < 3; ++k) {
                Vector axis(0.0);
                axis(k) = 1.0;
                EXPECT_NEAR(
                        request->witnessRegion->axes[k](d),
                        placement_m.rotateFrom(misalignment.rotateFrom(axis))(d), 1e-15)
                        << k << " " << d;
            }
        }
        // The element is rotated: its axis is not the lab z axis.
        EXPECT_LT(request->witnessRegion->axes[2](2), 0.96);

        // labToElement is the map with which the beamline puts the bunch into the element frame.
        line->applyExternalFields(*bunch_m);
        ASSERT_EQ(element->applied.size(), 1u);
        EXPECT_EQ(element->applied.front().first, pc_m.get());
        const auto& local = element->applied.front().second;
        ASSERT_EQ(local.size(), positions_m.size());
        for (size_t i = 0; i < positions_m.size(); ++i) {
            const Vector expected =
                    query.labToElement.transformTo(toLab_m.transformTo(positions_m[i]));
            for (unsigned d = 0; d < 3; ++d)
                EXPECT_NEAR(local[i](d), expected(d), 1e-14) << i << " " << d;
        }
    }

    TEST_F(OpalBeamlineDispatchTest, ElementAwayFromTheSourceIsNotAsked) {
        const auto element = std::make_shared<RequestingElement>("REQUESTER", 0.6);
        const CoordinateSystemTrafo downstream(Vector({0.0, 0.0, 3.0}), placement_m.getRotation());
        const auto line = lineWith({element}, downstream);
        EXPECT_FALSE(line->selfFieldRequest(*bunch_m, time_m));
        EXPECT_TRUE(element->queries.empty());
    }

    TEST_F(OpalBeamlineDispatchTest, TwoRequestsInOneStepThrow) {
        const auto first  = std::make_shared<RequestingElement>("FIRST", 0.6);
        const auto second = std::make_shared<RequestingElement>("SECOND", 0.6);
        const auto line   = lineWith({first, second}, placement_m);
        EXPECT_THROW(line->selfFieldRequest(*bunch_m, time_m), OpalException);

        // Both are asked; one request is fine.
        first->returnsRequest = false;
        first->queries.clear();
        second->queries.clear();
        EXPECT_TRUE(line->selfFieldRequest(*bunch_m, time_m));
        EXPECT_EQ(first->queries.size(), 1u);
        EXPECT_EQ(second->queries.size(), 1u);
    }
}  // namespace
