//
// Tests of BunchReference: where each beam's reference particle starts and how it advances in a
// field-free line.
//
#include <gtest/gtest.h>

#include "Ippl.h"

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "AbsBeamline/Drift.h"
#include "Algorithms/BunchReference.h"
#include "Distribution/EmittingSamplers.h"
#include "Distribution/SamplingBase.hpp"
#include "Elements/OpalBeamline.h"
#include "Moments/BeamMoments.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "SpaceCharge/SpaceChargeAlgorithm.h"
#include "SpaceCharge/SpaceChargeSolver.h"
#include "Steppers/NumericalIntegrator.h"
#include "Structure/Beam.h"

#include <cmath>
#include <memory>
#include <optional>
#include <string>
#include <vector>

extern Inform* gmsg;

namespace {
    using Vector = Vector_t<double, 3>;

    /// Reports the emission offsets R0 and P0 of a source.
    class OffsetSampler : public SamplingBase {
    public:
        using SamplingBase::SamplingBase;
        bool hasInitialReferencePosition() const override { return true; }
        Vector getInitialReferencePosition() const override { return Vector({1e-3, 0.0, 0.02}); }
        bool hasInitialReferenceMomentum() const override { return true; }
        Vector getInitialReferenceMomentum() const override { return Vector({0.0, 0.01, 0.2}); }
    };

    /// A uniform magnetic field along y in lab x, y and z from -1 m to 1 m.
    class UniformMagneticField final : public ElementBase {
    public:
        explicit UniformMagneticField(double field) : ElementBase("B"), field_m(field) {
            getGeometry().setElementLength(2.0);
            setReach(1.0);
            setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector({0.0, 0.0, -1.0}), Quaternion()));
            fixPosition();
        }
        void initialise(PartBunch_t*) override {}
        void getFieldExtent(double& zBegin, double& zEnd) const override {
            zBegin = 0.0;
            zEnd   = 2.0;
        }
        void applyOnHost(const Vector&, double, Vector&, Vector& magnetic) override {
            magnetic(1) += field_m;
        }
        ElementType getType() const override { return ElementType::ANY; }

    private:
        double field_m;
    };

    /// A space-charge algorithm without self field; the references see none anyway.
    class NoSelfField final : public opalx::spacecharge::SpaceChargeAlgorithm {
    public:
        opalx::spacecharge::SpaceChargeSolveResult solve(
                const opalx::spacecharge::SpaceChargeSolveContext&) override {
            return {};
        }
        opalx::spacecharge::SolveFrame solveFrame() const override {
            return opalx::spacecharge::SolveFrame::Reference;
        }
    };

    class BunchReferenceTest : public ::testing::Test {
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

        // Three beams of protons at PC = 0.1 GeV; only the first holds particles.
        void SetUp() override {
            const auto beam = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
            Attributes::setPredefinedString(*beam->findAttribute("PARTICLE"), "PROTON");
            Attributes::setReal(*beam->findAttribute("PC"), 0.1);
            bunch_m = std::make_unique<PartBunch_t>(
                    std::vector(3, opalx::test::bunchBeam(*beam, 8)),
                    opalx::spacecharge::CartesianDomainConfig3D{});
            auto pc = bunch_m->getParticleContainer(0);
            pc->createParticles(3);
            auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
            auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->P.getView());
            for (size_t i = 0; i < 3; ++i) {
                R(i) = Vector({1e-3 * i, -2e-3, 0.01 + 1e-3 * i});
                P(i) = Vector({0.001 * i, 0.0, 0.1 + 0.01 * i});
            }
            Kokkos::deep_copy(pc->R.getView(), R);
            Kokkos::deep_copy(pc->P.getView(), P);
            bunch_m->resetPcActive();
        }

        /// The integration scheme @p name, whose reference step BunchReference uses.
        std::unique_ptr<NumericalIntegrator> scheme(const std::string& name) {
            return makeNumericalIntegrator(
                    name, {*bunch_m, beamline_m, solver_m, samplers_m, {}, 0, false});
        }

        /**
         * Put a 1 T field along y into the beamline and start every reference at the origin,
         * along z, at the BEAM momentum. The references then circle with a radius of about
         * 0.33 m. @return The period of the orbit (s).
         */
        double startCircularOrbits() {
            const double field = 1.0;
            beamline_m.addElement(std::make_shared<UniformMagneticField>(field), *bunch_m);
            beamline_m.placeElements();
            beamline_m.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
            for (const auto& pc : bunch_m->getParticleContainers()) {
                const PartData& reference = *pc->getReference();
                pc->setRefPartR(Vector(0.0));
                pc->setRefPartP(Vector({0.0, 0.0, reference.getP() / reference.getM()}));
            }
            const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
            return Physics::two_pi * reference.getGamma() * reference.getM()
                   / (Physics::c * Physics::c * reference.getQ() * field);
        }

        static void expectNear(const Vector& actual, const Vector& expected, double tolerance) {
            for (unsigned d = 0; d < 3; ++d)
                EXPECT_NEAR(actual(d), expected(d), tolerance) << d;
        }

        std::unique_ptr<PartBunch_t> bunch_m;
        OpalBeamline beamline_m;
        opalx::spacecharge::SpaceChargeSolver solver_m{std::make_unique<NoSelfField>(), 3};
        EmittingSamplers samplers_m;
    };

    TEST_F(BunchReferenceTest, InitialPoseFromMeanThenSamplerThenDesign) {
        const auto mean = opalx::moments::compute(
                *bunch_m->getParticleContainer(0),
                opalx::moments::Moment::MeanPosition | opalx::moments::Moment::MeanMomentum);
        const auto sampler = std::make_shared<OffsetSampler>(bunch_m->getParticleContainer(1));
        const auto boris   = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0);
        references.setInitialPoses(EmittingSamplers({{}, {sampler}, {}}));

        const auto& withParticles = *bunch_m->getParticleContainer(0);
        expectNear(withParticles.getRefPartR(), mean.meanR(), 1e-18);
        expectNear(withParticles.getRefPartP(), mean.meanP(), 1e-16);

        const auto& emitting = *bunch_m->getParticleContainer(1);
        expectNear(emitting.getRefPartR(), sampler->getInitialReferencePosition(), 0.0);
        expectNear(emitting.getRefPartP(), sampler->getInitialReferenceMomentum(), 0.0);

        const auto& design        = *bunch_m->getParticleContainer(2);
        const PartData& reference = *design.getReference();
        expectNear(design.getRefPartR(), Vector(0.0), 0.0);
        expectNear(
                design.getRefPartP(), Vector({0.0, 0.0, reference.getP() / reference.getM()}), 0.0);
        EXPECT_NEAR(design.getRefPartP()(2), 0.1 / 0.93827208816, 1e-6);
    }

    TEST_F(BunchReferenceTest, BeamReferenceMomentumOverridesTheMean) {
        const auto mean = opalx::moments::compute(
                *bunch_m->getParticleContainer(0), opalx::moments::Moment::MeanPosition);
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {Vector({0.0, 0.0, 0.5})}, 0);
        references.setInitialPoses(EmittingSamplers());

        const auto& pc = *bunch_m->getParticleContainer(0);
        expectNear(pc.getRefPartR(), mean.meanR(), 1e-18);
        expectNear(pc.getRefPartP(), Vector({0.0, 0.0, 0.5}), 0.0);
    }

    TEST_F(BunchReferenceTest, AdvanceInADriftMovesByBetaCDt) {
        const auto drift = std::make_shared<Drift>("D");
        drift->getGeometry().setElementLength(2.0);
        drift->setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector(0.0), Quaternion()));
        drift->fixPosition();
        beamline_m.addElement(drift, *bunch_m);
        beamline_m.placeElements();
        beamline_m.buildElementMapping(defaultElementMappingGrid, defaultElementReach);

        // The reference sits at the origin of its frame and moves obliquely, with the reference
        // step of each scheme.
        auto pc         = bunch_m->getParticleContainer(0);
        const Vector p0 = Vector({0.03, 0.0, 0.12});
        const double dt = 1e-11;
        bunch_m->setTimeStep(dt);
        for (const std::string name : {"BORIS", "RK4"}) {
            SCOPED_TRACE(name);
            pc->setToLabTrafo(CoordinateSystemTrafo());
            pc->setRefPartR(Vector(0.0));
            pc->setRefPartP(p0);
            pc->set_sPos(0.3);
            const auto integrator = scheme(name);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0);

            // Nothing moves before the bunch time is positive.
            bunch_m->setT(0.0);
            references.advance();
            expectNear(pc->getRefPartR(), Vector(0.0), 0.0);
            EXPECT_EQ(pc->get_sPos(), 0.3);

            bunch_m->setT(dt);
            references.advance();
            const double norm = std::sqrt(dot(p0, p0));
            const double ds   = norm / std::sqrt(1.0 + norm * norm) * Physics::c * dt;
            expectNear(pc->getRefPartR(), ds / norm * p0, 1e-16);
            expectNear(pc->getRefPartP(), p0, 1e-16);
            EXPECT_NEAR(pc->get_sPos(), 0.3 + ds, 1e-15);
            EXPECT_FALSE(references.hitElement());
        }
    }

    TEST_F(BunchReferenceTest, ClosedLineCountsOneTurnPerRevolution) {
        const double period         = startCircularOrbits();
        const unsigned stepsPerTurn = 500;
        const double dt             = period / stepsPerTurn;
        bunch_m->setTimeStep(dt);
        auto pc = bunch_m->getParticleContainer(0);
        for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
            SCOPED_TRACE(name);
            pc->setRefPartR(Vector(0.0));
            pc->setRefPartP(
                    Vector({0.0, 0.0, pc->getReference()->getP() / pc->getReference()->getM()}));
            const unsigned long long turnsBefore = pc->getTurns();
            const auto integrator                = scheme(name);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
            references.setLaunchPlanes();
            for (unsigned step = 1; step <= 3 * stepsPerTurn + stepsPerTurn / 2; ++step) {
                bunch_m->setT(step * dt);
                references.advance();
                if (step % stepsPerTurn == stepsPerTurn / 2) {
                    EXPECT_EQ(pc->getTurns() - turnsBefore, step / stepsPerTurn) << step;
                }
            }
            EXPECT_EQ(pc->getTurns() - turnsBefore, 3u);
            EXPECT_FALSE(references.hitElement());
        }
    }

    TEST_F(BunchReferenceTest, LastStepOfTheTurnsEndsOnTheLaunchPlane) {
        const double period            = startCircularOrbits();
        const unsigned stepsPerTurn    = 500;
        const double dt                = period / stepsPerTurn;
        const unsigned long long turns = 2;
        for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
            SCOPED_TRACE(name);
            SetUp();  // a fresh bunch, so the turn counts start at 0
            auto pc = bunch_m->getParticleContainer(0);
            const Vector p0({0.0, 0.0, pc->getReference()->getP() / pc->getReference()->getM()});
            for (const auto& container : bunch_m->getParticleContainers()) {
                container->setRefPartR(Vector(0.0));
                container->setRefPartP(p0);
            }
            const track_reference::LaunchPlane plane(Vector(0.0), p0);
            const auto integrator = scheme(name);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
            references.setLaunchPlanes();
            BunchReference openLine(*bunch_m, beamline_m, *integrator, {}, 0, false);
            openLine.setLaunchPlanes();

            // The steps of ParallelTracker: changeDT(), advanceReference().
            bunch_m->setT(0.0);
            std::vector<unsigned> countedAt;
            unsigned step = 0, shortened = 0;
            while (pc->getTurns() < turns && step < 3 * stepsPerTurn) {
                const Vector r = pc->getRefPartR(), p = pc->getRefPartP();
                const double s                  = pc->get_sPos();
                const unsigned long long before = pc->getTurns();
                const double h                  = references.stepToLaunchPlane(dt, turns);
                EXPECT_EQ(references.stepToLaunchPlane(dt, std::nullopt), dt);
                EXPECT_EQ(openLine.stepToLaunchPlane(dt, turns), dt);
                expectNear(pc->getRefPartR(), r, 0.0);
                expectNear(pc->getRefPartP(), p, 0.0);
                EXPECT_EQ(pc->get_sPos(), s);
                EXPECT_EQ(pc->getTurns(), before);
                EXPECT_FALSE(references.hitElement());
                if (h != dt) ++shortened;

                bunch_m->setTimeStep(h);
                bunch_m->incrementT();
                references.advance();
                ++step;
                ASSERT_LE(pc->getTurns(), before + 1);
                if (pc->getTurns() > before) countedAt.push_back(step);
            }
            ASSERT_EQ(pc->getTurns(), turns);
            ASSERT_EQ(countedAt.size(), 2u);
            EXPECT_NEAR(countedAt[0], stepsPerTurn, 1);
            EXPECT_EQ(countedAt[1], step);
            EXPECT_EQ(shortened, 1u);
            const double ahead = plane.distance(pc->getRefPartR());
            EXPECT_GE(ahead, 0.0);
            EXPECT_LE(ahead, 1e-12);

            // Boris turns the momentum by 2 atan(omega dt / 2) per step instead of omega dt, so
            // its turn lasts omega dt / (2 atan(omega dt / 2)) periods, (omega dt)^2 / 12 = 1.3e-5
            // longer; the turn of RK4 is (omega dt)^4 / 120 = 2e-10 of a period longer. The
            // tolerance, 1e-3 of the Boris lengthening (1.3e-8 of the time), covers the RK4 error
            // and the landing within 1e-12 m (4e-21 s).
            const double omegaDt = Physics::two_pi / stepsPerTurn;
            const double lengthening =
                    name == "RK4" ? 1.0 : omegaDt / (2.0 * std::atan(0.5 * omegaDt));
            EXPECT_NEAR(
                    bunch_m->getT(), turns * period * lengthening,
                    1e-3 * turns * period * omegaDt * omegaDt / 12);

            // The next step, aiming at three turns, starts on the plane: it is not shortened
            // and does not count again.
            const double h = references.stepToLaunchPlane(dt, turns + 1);
            EXPECT_EQ(h, dt);
            bunch_m->setTimeStep(h);
            bunch_m->incrementT();
            references.advance();
            EXPECT_EQ(pc->getTurns(), turns);
            EXPECT_GT(plane.distance(pc->getRefPartR()), 0.0);
        }
    }

    TEST_F(BunchReferenceTest, OpenLineCountsNoTurns) {
        const double dt = startCircularOrbits() / 500;
        bunch_m->setTimeStep(dt);
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, false);
        references.setLaunchPlanes();
        for (unsigned step = 1; step <= 750; ++step) {
            bunch_m->setT(step * dt);
            references.advance();
        }
        // The reference is half a turn past its start, yet nothing is counted.
        EXPECT_GT(std::abs(bunch_m->getParticleContainer(0)->getRefPartR()(0)), 0.6);
        EXPECT_EQ(bunch_m->getParticleContainer(0)->getTurns(), 0u);
    }

    TEST_F(BunchReferenceTest, DecayDaughterContainerTakesTheTurnCountOfItsRoot) {
        const double dt = startCircularOrbits() / 500;
        bunch_m->setTimeStep(dt);
        // Container 2 follows container 0 from the start; container 1 only from the end.
        bunch_m->setPcRoot(2, 0);
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, true);
        references.setLaunchPlanes();
        for (unsigned step = 1; step <= 750; ++step) {
            bunch_m->setT(step * dt);
            references.advance();
        }
        const auto root = bunch_m->getParticleContainer(0);
        EXPECT_EQ(root->getTurns(), 1u);
        EXPECT_EQ(bunch_m->getParticleContainer(2)->getTurns(), 1u);
        EXPECT_EQ(bunch_m->getParticleContainer(1)->getTurns(), 0u);

        bunch_m->setPcRoot(1, 0);
        references.copyFollowers();
        EXPECT_EQ(bunch_m->getParticleContainer(1)->getTurns(), 1u);
    }
}  // namespace
