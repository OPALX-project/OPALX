//
// Tests of the self-field request in a step of the integration schemes: the request of the
// element near the source reaches the solve, and the emission progress of that solve leaves out
// the samplers of the witness containers. The element is a test-only RequestingElement, placed
// away from the origin and rotated; the witnesses (container 1) are born from an EMITTEDFROMFILE
// sampler.
//
#include <gtest/gtest.h>

#include "Ippl.h"

#include "../BunchBeam.h"
#include "../KeywordObjects.h"
#include "../RequestingElement.h"
#include "../TemporaryDirectory.h"
#include "AbsBeamline/ElementRegions.h"
#include "Algorithms/Quaternion.hpp"
#include "Distribution/EmittedFromFile.h"
#include "Distribution/EmittingSamplers.h"
#include "Elements/OpalBeamline.h"
#include "PartBunch/PartBunch.h"
#include "SpaceCharge/SpaceChargeAlgorithm.h"
#include "SpaceCharge/SpaceChargeSolver.h"
#include "Steppers/NumericalIntegrator.h"
#include "Structure/Beam.h"

#include <cmath>
#include <cstddef>
#include <fstream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

extern Inform* gmsg;

namespace {
    using namespace opalx::spacecharge;
    using opalx::test::RequestingElement;
    using Vector = Vector_t<double, 3>;

    Vector unit(const Vector& v) { return v / std::sqrt(dot(v, v)); }

    /// Space-charge test double: records the step state of every solve, leaves E and B alone.
    class RecordingAlgorithm final : public SpaceChargeAlgorithm {
    public:
        SpaceChargeSolveResult solve(const SpaceChargeSolveContext& context) override {
            states.push_back(context.stepState());
            return {.backendSolves = 1};
        }
        SolveFrame solveFrame() const override { return SolveFrame::Reference; }

        std::vector<SpaceChargeStepState> states;
    };

    class SelfFieldRequestStepTest : public ::testing::Test {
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
            directory_m.create("opalx-self-field-request-step");
            const auto beam = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
            bunch_m         = std::make_unique<PartBunch_t>(
                    std::vector(2, opalx::test::bunchBeam(*beam, 64, 1e-13, 0.938)),
                    CartesianDomainConfig3D{});
            // The source: 27 particles on a grid of 2 mm x 2 mm x 4 mm around the origin.
            std::vector<Vector> source;
            for (int i = -1; i <= 1; ++i)
                for (int j = -1; j <= 1; ++j)
                    for (int k = -1; k <= 1; ++k)
                        source.emplace_back(1e-3 * i, 1e-3 * j, 2e-3 * k);
            add(0, source);
            add(1, witnesses_m);
            bunch_m->resetPcActive();
            bunch_m->setTimeStep(dt_m);
            bunch_m->setT(-1e-12);
        }

        /// Append particles at @p positions with momentum (0, 0, 0.5) to container @p container.
        void add(std::size_t container, const std::vector<Vector>& positions) {
            auto& pc                = *bunch_m->getParticleContainer(container);
            const std::size_t first = pc.getLocalNum();
            pc.createParticles(positions.size());
            auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.R.getView());
            auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.P.getView());
            for (std::size_t i = 0; i < positions.size(); ++i) {
                R(first + i) = positions[i];
                P(first + i) = Vector(0.0, 0.0, 0.5);
            }
            Kokkos::deep_copy(pc.R.getView(), R);
            Kokkos::deep_copy(pc.P.getView(), P);
        }

        /// The requesting element, 0.2 m long, with container 1 as witness, its entrance at lab
        /// (0.01, -0.005, @p z0) m, rotated.
        std::shared_ptr<RequestingElement> placeRequester(double z0) {
            const auto element = std::make_shared<RequestingElement>(
                    "REQUESTER", 0.2, std::vector<std::size_t>{1});
            element->setCSTrafoGlobal2Local(placement(z0));
            element->fixPosition();
            beamline_m.addElement(element, *bunch_m);
            beamline_m.placeElements();
            beamline_m.buildElementMapping(defaultElementMappingGrid, defaultElementReach);
            return element;
        }

        static CoordinateSystemTrafo placement(double z0) {
            return CoordinateSystemTrafo(
                    Vector(0.01, -0.005, z0),
                    getQuaternion(unit(Vector(0.15, 0.1, 1.0)), Vector(0.0, 0.0, 1.0)));
        }

        /**
         * @brief An EMITTEDFROMFILE sampler for container 1 with two births, at -1e-12 s (in the
         *        first step from the start time -1e-12 s) and at 1e-12 s; the first is born at
         *        the lab point (3e-4, -2e-4, -5e-4) m with momentum (0, 0, 0.5).
         */
        std::shared_ptr<EmittedFromFile> witnessSampler() {
            const std::string file = (directory_m.path() / "witnesses.dat").string();
            {
                std::ofstream out(file);
                out << "2\n"
                    << "x px y py t pz\n"
                    << "3.0e-4 0.0 -2.0e-4 0.0 -1.0e-12 0.5\n"
                    << "-2.0e-4 0.0 1.0e-4 0.0 -3.0e-12 0.5\n";
            }
            auto sampler =
                    std::make_shared<EmittedFromFile>(bunch_m->getParticleContainer(1), file);
            sampler->setEmissionOffsets(Vector(0.0, 0.0, -5e-4), Vector(0.0), 0.0, "NONE");
            std::size_t requested = 0;
            ippl::Vector<int, 3> meshSize(8);
            sampler->generateParticles(requested, meshSize);
            return sampler;
        }

        std::unique_ptr<NumericalIntegrator> integrator(
                const std::string& name, SpaceChargeSolver& solver, EmittingSamplers& samplers,
                int minBinEmitted = 0) {
            return makeNumericalIntegrator(
                    name, {*bunch_m, beamline_m, solver, samplers, DirichletPlaneConfig{},
                           minBinEmitted, /*aggressiveStateSync=*/false});
        }

        const double dt_m = 1e-12;
        /// Witnesses inside the source.
        const std::vector<Vector> witnesses_m{
                Vector(2e-4, -3e-4, 5e-4), Vector(-5e-4, 4e-4, -1e-3), Vector(0.0, 0.0, 1.5e-3)};
        opalx::test::TemporaryDirectory directory_m;
        std::unique_ptr<PartBunch_t> bunch_m;
        OpalBeamline beamline_m;
    };

    TEST_F(SelfFieldRequestStepTest, RequestOfTheElementNearTheSourceReachesTheSolve) {
        const auto element                 = placeRequester(-0.1);
        auto algorithm                     = std::make_unique<RecordingAlgorithm>();
        const RecordingAlgorithm& observer = *algorithm;
        SpaceChargeSolver solver(std::move(algorithm), 2);
        EmittingSamplers samplers({{}, {witnessSampler()}});
        bunch_m->setGlobalTrackStep(3);
        integrator("BORIS", solver, samplers)->advance();

        ASSERT_EQ(element->queries.size(), 1u);
        const StepTime& time = element->queries.front().time;
        EXPECT_EQ(time.t, -1e-12);
        EXPECT_EQ(time.dt, dt_m);
        EXPECT_EQ(time.step, 3);

        ASSERT_EQ(observer.states.size(), 1u);
        const SpaceChargeStepState& state = observer.states.front();
        ASSERT_TRUE(state.request);
        ASSERT_TRUE(state.request->mirror);
        EXPECT_EQ(state.request->witnesses, std::vector<std::size_t>{1});
        // The mirror plane passes through the middle of the element, in the lab.
        const Vector middle = placement(-0.1).transformFrom(Vector(0.0, 0.0, 0.1));
        for (unsigned d = 0; d < 3; ++d)
            EXPECT_NEAR(state.request->mirror->pointLab(d), middle(d), 1e-15) << d;
        EXPECT_GT(std::abs(middle(0)), 0.01);
        // The witness sampler still emits, but its births do not stretch the source mesh.
        EXPECT_FALSE(state.emissionActive);
        EXPECT_EQ(state.emittedFraction, 1.0);
        EXPECT_EQ(bunch_m->getParticleContainer(1)->getTotalNum(), witnesses_m.size() + 1);
    }

    TEST_F(SelfFieldRequestStepTest, NoRequestAwayFromTheElement) {
        const auto element                 = placeRequester(2.0);
        auto algorithm                     = std::make_unique<RecordingAlgorithm>();
        const RecordingAlgorithm& observer = *algorithm;
        SpaceChargeSolver solver(std::move(algorithm), 2);
        EmittingSamplers samplers({{}, {witnessSampler()}});
        integrator("BORIS", solver, samplers)->advance();

        EXPECT_TRUE(element->queries.empty());
        ASSERT_EQ(observer.states.size(), 1u);
        EXPECT_FALSE(observer.states.front().request);
        // Every sampler counts, as without any requesting element.
        EXPECT_TRUE(observer.states.front().emissionActive);
        EXPECT_EQ(observer.states.front().emittedFraction, 0.0);
    }
}  // namespace
