//
// Tests of BunchReference: where each beam's reference particle starts, how it advances and the
// reference pass before tracking.
//
#include <gtest/gtest.h>

#include "Ippl.h"

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "../PSISectorMap.h"
#include "../TemporaryDirectory.h"
#include "AbsBeamline/CyclotronSector.h"
#include "AbsBeamline/Drift.h"
#include "AbsBeamline/Multipole.h"
#include "AbsBeamline/RFCavity.h"
#include "Algorithms/BunchReference.h"
#include "Algorithms/StepSizeConfig.h"
#include "BeamlineGeometry/Geometry.h"
#include "Distribution/EmittingSamplers.h"
#include "Distribution/SamplingBase.hpp"
#include "Elements/OpalBeamline.h"
#include "Fields/Fieldmap.h"
#include "Moments/BeamMoments.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "SpaceCharge/SpaceChargeAlgorithm.h"
#include "SpaceCharge/SpaceChargeSolver.h"
#include "Steppers/NumericalIntegrator.h"
#include "Structure/Beam.h"
#include "Structure/BoundingBox.h"
#include "Utilities/OpalException.h"
#include "Utility/Inform.h"

#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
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

    /// Zero body length, finite field extent: the length check must use the field extent.
    class FieldSupportOnlyComponent final : public ElementBase {
    public:
        FieldSupportOnlyComponent(const std::string& name, const double fieldLength)
            : ElementBase(name), fieldLength_m(fieldLength) {
            getGeometry() = Geometry::makeNull();
        }

        void apply(const std::shared_ptr<ParticleContainer_t>&, const StepTime& /*time*/) override {
        }
        void initialise(PartBunch_t*) override {}
        void getFieldExtent(double& zBegin, double& zEnd) const override {
            zBegin = 0.0;
            zEnd   = fieldLength_m;
        }
        ElementType getType() const override { return ElementType::ANY; }

    private:
        double fieldLength_m;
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
         * Put @p elements, which make a field of 1 T along y, into the beamline and start every
         * reference at the origin, along z, at the BEAM momentum. The references then circle
         * with a radius of about 0.33 m around x = -0.33 m. @return The period of the orbit (s).
         */
        double startCircularOrbits(
                const std::vector<std::shared_ptr<ElementBase>>& elements = {
                        std::make_shared<UniformMagneticField>(1.0)}) {
            const double field = 1.0;
            placeInBeamline(elements);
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

        /// Start the reference of every beam at the origin with momentum @p momentum.
        void startAtOrigin(const Vector& momentum) {
            for (const auto& pc : bunch_m->getParticleContainers()) {
                pc->setRefPartR(Vector(0.0));
                pc->setRefPartP(momentum);
            }
        }

        /// Move the particles of the first beam to lab z = @p z.
        void moveParticlesTo(double z) {
            auto pc = bunch_m->getParticleContainer(0);
            auto R  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
            for (size_t i = 0; i < pc->getLocalNum(); ++i)
                R(i)(2) = z;
            Kokkos::deep_copy(pc->R.getView(), R);
        }

        /// Place @p elements in the beamline and build its element grid.
        void placeInBeamline(const std::vector<std::shared_ptr<ElementBase>>& elements) {
            for (const auto& element : elements)
                beamline_m.addElement(element, *bunch_m);
            beamline_m.placeElements();
            beamline_m.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
        }

        static std::shared_ptr<Multipole> makeQuadrupole(
                const std::string& name, const double x, const double length) {
            auto quadrupole = std::make_shared<Multipole>(name);
            quadrupole->getGeometry().setElementLength(length);
            quadrupole->setCSTrafoGlobal2Local(
                    CoordinateSystemTrafo(Vector({x, 0.0, 0.0}), Quaternion()));
            quadrupole->fixPosition();
            return quadrupole;
        }

        static StepSizeConfig schedule(
                const double dt, const double zStop, const unsigned long steps) {
            StepSizeConfig stepSizes;
            stepSizes.push_back(dt, zStop, steps);
            stepSizes.resetIterator();
            return stepSizes;
        }

        /// What @p action writes to gmsg at level 2 and below, with 17 digits.
        static std::string logOf(const std::function<void()>& action) {
            std::ostringstream output;
            Inform log("", output, INFORM_ALL_NODES);
            log.setOutputLevel(2);
            log.precision(17);
            Inform* const quiet = gmsg;
            gmsg                = &log;
            try {
                action();
            } catch (...) {
                gmsg = quiet;
                throw;
            }
            gmsg = quiet;
            return output.str();
        }

        /// The number after @p label in @p text; NaN if @p label is not in it.
        static double numberAfter(const std::string& text, const std::string& label) {
            const auto at = text.find(label);
            if (at == std::string::npos) return std::numeric_limits<double>::quiet_NaN();
            return std::stod(text.substr(at + label.size()));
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

    // The reference pass logs "path length <start> m to <end> m in <steps> steps", and on a closed
    // line "returned to its launch plane after <path length> m and <time> s, <distance> m from the
    // launch point, at <angle> rad".

    TEST_F(BunchReferenceTest, PassLengthCheckUsesTheFieldExtent) {
        auto component = std::make_shared<FieldSupportOnlyComponent>("TW_LIKE", 0.1);
        component->setCSTrafoGlobal2Local(CoordinateSystemTrafo(Vector(0.0), Quaternion()));
        component->fixPosition();
        placeInBeamline({component});
        startAtOrigin(Vector({0.0, 0.0, 1.0}));
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0);

        // About 0.2 mm per step at beta gamma = 1: ten steps fit into the 0.1 m field extent.
        EXPECT_NO_THROW(references.referencePass(schedule(1.0e-12, 0.2, 1000), 1.0e-12));

        // About 2.1 cm per step: ten steps do not fit.
        EXPECT_THROW(references.referencePass(schedule(1.0e-10, 0.2, 10), 1.0e-10), OpalException);
    }

    TEST_F(BunchReferenceTest, PassStopsWhenAParallelBranchWouldDeleteTheReference) {
        startAtOrigin(Vector({0.0, 0.0, 1.0}));
        const auto boris    = scheme("BORIS");
        const auto passWith = [&](const double branchReach) {
            OpalBeamline beamline;
            beamline.addElement(makeQuadrupole("Q_HERE", 0.0, 0.5), *bunch_m);
            auto branch = makeQuadrupole("Q_BRANCH", 0.3, 0.5);
            branch->setAperture(ApertureType::RECTANGULAR, {0.05, 0.05});
            if (branchReach > 0.0) branch->setReach(branchReach);
            beamline.addElement(branch, *bunch_m);
            beamline.placeElements();
            beamline.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
            BunchReference references(*bunch_m, beamline, *boris, {}, 0);
            references.referencePass(schedule(1.0e-11, 0.7, 512), 1.0e-11);
        };

        EXPECT_THROW(passWith(0.0), OpalException);
        EXPECT_NO_THROW(passWith(0.2));
    }

    TEST_F(BunchReferenceTest, PassEndsWhenTheReferenceLeavesTheLattice) {
        placeInBeamline({makeQuadrupole("Q", 0.0, 0.5)});
        startAtOrigin(Vector({0.0, 0.0, 1.0}));
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0);

        // Without ZSTOP and with a large step budget the pass still ends just after the element.
        const std::string log = logOf([&] {
            references.referencePass(schedule(1.0e-11, 1.0e6, 1000000), 1.0e-11);
        });
        const double end      = numberAfter(log, " m to ");
        EXPECT_GT(end, 0.5);
        EXPECT_LT(end, 0.52);
    }

    TEST_F(BunchReferenceTest, ClosedLinePassEndsWhereTheReferenceReturns) {
        // 500 steps per turn on a circle of about 0.33 m radius.
        const double period        = startCircularOrbits();
        const double dt            = period / 500;
        const auto pc              = bunch_m->getParticleContainer(0);
        const double beta          = pc->getReference()->getBeta();
        const double stepLength    = beta * Physics::c * dt;
        const double circumference = beta * Physics::c * period;
        const auto boris           = scheme("BORIS");
        const auto passLog         = [&](bool closedLine) {
            BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, closedLine);
            references.setLaunchPlanes();
            return logOf([&] {
                references.referencePass(schedule(dt, 1.0e6, 2000), dt);
            });
        };

        // On a closed line the pass ends at the first step on or past the launch plane.
        const std::string turn = passLog(true);
        const double crossing  = numberAfter(turn, "launch plane after ");
        EXPECT_NEAR(crossing, circumference, stepLength);
        EXPECT_GE(numberAfter(turn, " m to "), crossing);
        EXPECT_LT(numberAfter(turn, " m to "), crossing + stepLength);
        EXPECT_LT(numberAfter(turn, " s, "), 1e-6);
        EXPECT_LT(std::abs(numberAfter(turn, " point, at ")), 1e-9);

        // On an open line the pass uses the whole step budget.
        const std::string budget = passLog(false);
        EXPECT_EQ(numberAfter(budget, " m in "), 2000);
        EXPECT_NEAR(numberAfter(budget, " m to "), 2000 * stepLength, 1e-9);

        // Starting at path length 5 m with the particles 5 cm behind, the pass first steps back
        // 5 cm behind the plane; it then passes the launch point and ends at the return.
        pc->set_sPos(5.0);
        moveParticlesTo(-0.05);
        const std::string tail     = passLog(true);
        const double crossingAfter = numberAfter(tail, "launch plane after ");
        EXPECT_NEAR(numberAfter(tail, "path length "), 5.0 - 0.05, stepLength);
        EXPECT_NEAR(crossingAfter, circumference, stepLength);
        EXPECT_GE(numberAfter(tail, " m to ") - 5.0, crossingAfter);
        EXPECT_LT(numberAfter(tail, " m to ") - 5.0, crossingAfter + stepLength);
    }

    TEST(BoundingBoxRay, HitsBoxOnlyAhead) {
        const BoundingBox box = BoundingBox::getBoundingBox({Vector(0.0), Vector(1.0)});
        const Vector before({-1.0, 0.5, 0.5});
        EXPECT_TRUE(box.isHitByRay(before, Vector({1.0, 0.0, 0.0})));
        EXPECT_FALSE(box.isHitByRay(before, Vector({-1.0, 0.0, 0.0})));
        EXPECT_FALSE(box.isHitByRay(before, Vector({0.0, 1.0, 0.0})));
        EXPECT_TRUE(box.isHitByRay(Vector(0.5), Vector({0.0, 0.0, -1.0})));
        EXPECT_FALSE(BoundingBox().isHitByRay(Vector(0.5), Vector({1.0, 0.0, 0.0})));
    }

    TEST_F(BunchReferenceTest, PassLeavesTheStoredReferenceAlone) {
        const double dt = startCircularOrbits() / 500;
        const auto pc   = bunch_m->getParticleContainer(0);
        pc->set_sPos(5.0);
        moveParticlesTo(-0.05);
        const Vector r = pc->getRefPartR(), p = pc->getRefPartP();
        const double t                      = bunch_m->getT();
        const unsigned long long turnsStart = pc->getTurns();
        const auto boris                    = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, true);
        references.setLaunchPlanes();

        // The pass steps back over the tail and once around the ring.
        references.referencePass(schedule(dt, 1.0e6, 2000), dt);
        expectNear(pc->getRefPartR(), r, 0.0);
        expectNear(pc->getRefPartP(), p, 0.0);
        EXPECT_EQ(pc->get_sPos(), 5.0);
        EXPECT_EQ(pc->getTurns(), turnsStart);
        EXPECT_EQ(bunch_m->getT(), t);
        EXPECT_FALSE(references.hitElement());
    }

    TEST_F(BunchReferenceTest, ClosedLinePassEndsAtTheReturnForEachScheme) {
        const double period        = startCircularOrbits();
        const double dt            = period / 500;
        const double beta          = bunch_m->getParticleContainer(0)->getReference()->getBeta();
        const double stepLength    = beta * Physics::c * dt;
        const double circumference = beta * Physics::c * period;
        // Twelve steps back over 5 cm of bunch tail, then once around the ring.
        bunch_m->getParticleContainer(0)->set_sPos(5.0);
        moveParticlesTo(-0.05);
        for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
            SCOPED_TRACE(name);
            const auto integrator = scheme(name);
            BunchReference references(*bunch_m, beamline_m, *integrator, {}, 0, true);
            references.setLaunchPlanes();
            const std::string log = logOf([&] {
                references.referencePass(schedule(dt, 1.0e6, 2000), dt);
            });
            EXPECT_NEAR(numberAfter(log, "path length "), 5.0 - 12 * stepLength, 1e-9);
            EXPECT_EQ(log.find("did not return"), std::string::npos);
            EXPECT_NEAR(numberAfter(log, "launch plane after "), circumference, 1e-4);
            EXPECT_NEAR(numberAfter(log, " m in "), 12 + 501, 1);
        }
    }

    // Eight sectors of a map of 1 T, all centred on the orbit centre and sector k turned by
    // THETA = -k*pi/4, act like one uniform field: no gap, no double field, right sign and
    // rotation. The reference starts on the seam of the first and the last sector.
    TEST_F(BunchReferenceTest, EightSectorsOfAConstantMapActLikeAUniformField) {
        // Radii 0.2 m to 0.5 m in steps of 1 cm, 45 deg in steps of 5 deg, F = 10 kG.
        opalx::test::TemporaryDirectory directory("opalx-bunch-reference-sectors");
        const std::string file = (directory.path() / "constant.dat").string();
        opalx::test::writePSISectorMap(file, 31, 9, 200, 10, 0, 5, [](int, int) {
            return 10.0;
        });
        const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
        const double radius       = reference.getP() / (Physics::c * reference.getQ());  // B = 1 T
        const Vector centre({-radius, 0.0, 0.0});
        std::vector<std::shared_ptr<ElementBase>> sectors;
        for (int k = 0; k < 8; ++k) {
            auto sector = std::make_shared<CyclotronSector>("SECTOR" + std::to_string(k));
            sector->setFieldMapFN(file);
            const double theta = -k * Physics::pi / 4;
            const Quaternion rotation(std::cos(0.5 * theta), 0, std::sin(0.5 * theta), 0);
            sector->setCSTrafoGlobal2Local(CoordinateSystemTrafo(centre, rotation.conjugate()));
            sector->fixPosition();
            sectors.push_back(sector);
        }
        const double period         = startCircularOrbits(sectors);
        const unsigned stepsPerTurn = 500;
        const double dt             = period / stepsPerTurn;
        const double stepLength     = reference.getBeta() * Physics::c * dt;
        const auto boris            = scheme("BORIS");

        // As in ClosedLinePassEndsWhereTheReferenceReturns.
        BunchReference pass(*bunch_m, beamline_m, *boris, {}, 0, true);
        pass.setLaunchPlanes();
        const std::string log = logOf([&] {
            pass.referencePass(schedule(dt, 1.0e6, 2000), dt);
        });
        EXPECT_NEAR(numberAfter(log, "launch plane after "), Physics::two_pi * radius, stepLength)
                << log;
        EXPECT_LT(numberAfter(log, " s, "), 1e-6) << log;
        EXPECT_LT(std::abs(numberAfter(log, " point, at ")), 1e-9) << log;

        // Two turns, with the steps and the tolerance of LastStepOfTheTurnsEndsOnTheLaunchPlane.
        const auto pc                  = bunch_m->getParticleContainer(0);
        const unsigned long long turns = 2;
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 0, true);
        references.setLaunchPlanes();
        bunch_m->setT(0.0);
        for (unsigned step = 0; pc->getTurns() < turns && step < 3 * stepsPerTurn; ++step) {
            bunch_m->setTimeStep(references.stepToLaunchPlane(dt, turns));
            bunch_m->incrementT();
            references.advance();
        }
        EXPECT_EQ(pc->getTurns(), turns);
        const double omegaDt = Physics::two_pi / stepsPerTurn;
        EXPECT_NEAR(
                bunch_m->getT(), turns * period * omegaDt / (2.0 * std::atan(0.5 * omegaDt)),
                1e-3 * turns * period * omegaDt * omegaDt / 12);
        Fieldmap::clearDictionary();
    }

    TEST_F(BunchReferenceTest, AutophaseSetsTheCavityPhaseOnce) {
        // An ideal cavity of 0.2 m from z = 0.1 m. The autophaser writes <name>_AP.dat; a path
        // as the name puts it into a directory of the test.
        opalx::test::TemporaryDirectory directory;
        directory.create("opalx-bunch-reference", ippl::Comm->getCommunicator());
        auto cavity = std::make_shared<RFCavity>((directory.path() / "CAVITY").string());
        cavity->setCavityType("IDEAL");
        cavity->getGeometry().setElementLength(0.2);
        cavity->setAmplitudem(5.0);
        cavity->setFrequencym(Physics::two_pi * 100.e6);
        cavity->setPhasem(0.0);
        cavity->setAperture(ApertureType::RECTANGULAR, {0.1, 0.05});
        cavity->setCSTrafoGlobal2Local(
                CoordinateSystemTrafo(Vector({0.0, 0.0, 0.1}), Quaternion()));
        cavity->fixPosition();
        placeInBeamline({cavity});
        const PartData& reference = *bunch_m->getParticleContainer(0)->getReference();
        startAtOrigin(Vector({0.0, 0.0, reference.getP() / reference.getM()}));
        const auto boris = scheme("BORIS");
        BunchReference references(*bunch_m, beamline_m, *boris, {}, 6);
        const double dt = 1e-11;

        // The pass sets the phase when the reference reaches the cavity, and the veto.
        references.referencePass(schedule(dt, 1.0, 100000), dt);
        EXPECT_TRUE(cavity->getAutophaseVeto());
        const double phase = cavity->getPhasem();
        EXPECT_TRUE(std::isfinite(phase));
        EXPECT_NE(phase, 0.0);

        // Neither a second pass nor the start search through the cavity sets it again.
        cavity->setPhasem(phase + 0.5);
        references.referencePass(schedule(dt, 1.0, 100000), dt);
        EXPECT_EQ(cavity->getPhasem(), phase + 0.5);
        EXPECT_TRUE(references.findStartPositions(0.5, schedule(dt, 1.0, 100000), [&](double step) {
            bunch_m->setdT(step);
        }));
        EXPECT_GT(bunch_m->getParticleContainer(0)->getRefPartR()(2), 0.4);
        EXPECT_EQ(cavity->getPhasem(), phase + 0.5);
        ippl::Comm->barrier();
    }
}  // namespace
