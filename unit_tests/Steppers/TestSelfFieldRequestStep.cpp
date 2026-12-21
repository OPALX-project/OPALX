//
// Tests of the self-field request in a step of the integration schemes: the request of the
// element near the source reaches the solve, the emission progress of that solve leaves out the
// samplers of the witness containers, and after one step of each scheme (BORIS, BORIS-PRESTEP,
// RK4) of a CartesianPIC3D solve with one energy bin the witnesses hold the field of a solve with
// the mirror pass; one born in the step does too under BORIS and RK4 and has none under
// BORIS-PRESTEP. BORIS-PRESTEP gives the witnesses the field at their start positions, as RK4. A
// solver that solves only on request does nothing outside the element, and a step inside that
// MINBINEMITTED skips leaves the witnesses without field. The self-field dump of SCFIELDDUMPSTEPS
// is written after the witnesses have their field, in each scheme. The element is a test-only
// RequestingElement, placed away from the origin and rotated; the witnesses (container 1) are born
// from an EMITTEDFROMFILE sampler.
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
#include "SpaceCharge/SpaceChargeFactory.h"
#include "SpaceCharge/SpaceChargeSolver.h"
#include "Steppers/NumericalIntegrator.h"
#include "Structure/Beam.h"
#include "Structure/DataSink.h"
#include "Structure/H5PartWrapperForPT.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <map>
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
            makeBunch();
            sink_m = std::make_unique<DataSink>(
                    DataSinkOptions{}, std::vector<H5PartWrapper*>{}, 2,
                    (directory_m.path() / "sink").string(), "test.in");
        }

        /// The bunch of every test: the source in container 0, the witnesses in container 1.
        void makeBunch() {
            const auto beam = opalx::test::makeKeywordObject<Beam>("BEAM", "BEAM");
            bunch_m         = std::make_unique<PartBunch_t>(
                    std::vector(2, opalx::test::bunchBeam(*beam, 64, 1e-13, 0.938)),
                    makeCartesianDomainConfig(SpaceChargeConfig(solverConfig())));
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

        /// A new beamline and bunch in the state SetUp() leaves, for a second run from the same
        /// start. Solvers made for the old bunch must be gone.
        void restart() {
            beamline_m = OpalBeamline();
            makeBunch();
        }

        /// CartesianPIC3D with the OPEN backend and one energy bin, which a mirror needs.
        static CartesianPIC3DConfig solverConfig() {
            CartesianPIC3DConfig config;
            config.backend                      = PoissonSolverType::Open;
            config.binning                      = BinningConfig{};
            config.binning->maximumBins         = 1;
            config.binning->adaptive            = false;
            config.binning->tablePrintFrequency = 0;
            return config;
        }

        std::unique_ptr<SpaceChargeSolver> makeSolver(bool solveOnlyOnRequest = false) {
            CartesianPIC3DConfig config = solverConfig();
            config.solveOnlyOnRequest   = solveOnlyOnRequest;
            return makeSpaceChargeSolver(config, *bunch_m, sink_m.get());
        }

        /// E and B of every particle of container @p container.
        std::vector<std::array<Vector, 2>> fields(std::size_t container) const {
            const auto& pc = *bunch_m->getParticleContainer(container);
            auto E = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.E.getView());
            auto B = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.B.getView());
            std::vector<std::array<Vector, 2>> result(pc.getLocalNum());
            for (std::size_t i = 0; i < result.size(); ++i)
                result[i] = {E(i), B(i)};
            return result;
        }

        /// P of particle @p index of container @p container.
        Vector momentum(std::size_t container, std::size_t index) const {
            const auto& pc = *bunch_m->getParticleContainer(container);
            auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.P.getView());
            return P(index);
        }

        /// The index of the witness born at the lab point of witnessSampler(); -1 if none.
        int newbornWitness() const {
            const auto& pc = *bunch_m->getParticleContainer(1);
            auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.R.getView());
            for (std::size_t i = 0; i < pc.getLocalNum(); ++i) {
                if (std::abs(R(i)(0) - 3e-4) < 1e-9 && std::abs(R(i)(1) + 2e-4) < 1e-9)
                    return static_cast<int>(i);
            }
            return -1;
        }

        /**
         * @brief One step of scheme @p name with the source inside the requesting element: two
         *        backend solves for the one bin, the primary and the mirror, and a field at
         *        every witness present at the start.
         *
         * The witness born in the step has the field at its kick under BORIS and RK4, which
         * gather after the emission, and its momentum changes by about 1e-9; under BORIS-PRESTEP,
         * which gathers before it, it has E = B = 0, and its momentum stays the birth momentum
         * (0, 0, 0.5) up to the rounding of the frame change at birth, as no element adds a
         * field.
         */
        void expectWitnessFieldsAfterOneStepInside(
                const std::string& name, bool solveOnlyOnRequest = false) {
            placeRequester(-0.1);
            const auto solver = makeSolver(solveOnlyOnRequest);
            EmittingSamplers samplers({{}, {witnessSampler()}});
            integrator(name, *solver, samplers)->advance();

            EXPECT_EQ(solver->reportedBinCount(), 1);
            EXPECT_EQ(solver->backendSolveCount(), 2u);
            const auto witness = fields(1);
            ASSERT_EQ(witness.size(), witnesses_m.size() + 1);
            const int newborn = newbornWitness();
            ASSERT_GE(newborn, 0);
            for (std::size_t i = 0; i < witness.size(); ++i) {
                if (static_cast<int>(i) == newborn) continue;
                EXPECT_GT(std::sqrt(dot(witness[i][0], witness[i][0])), 0.0) << i;
            }
            const auto& [E, B]    = witness[newborn];
            const Vector kick     = momentum(1, newborn) - Vector(0.0, 0.0, 0.5);
            const double kickSize = std::sqrt(dot(kick, kick));
            if (name == "BORIS-PRESTEP") {
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_EQ(E(d), 0.0) << d;
                    EXPECT_EQ(B(d), 0.0) << d;
                }
                EXPECT_LT(kickSize, 1e-15);
            } else {
                EXPECT_GT(std::sqrt(dot(E, E)), 0.0);
                EXPECT_GT(kickSize, 1e-12);
            }
        }

        /// E and B after one step of scheme @p name inside the requesting element, by particle
        /// ID, of the witnesses present at the start of the step.
        std::map<std::int64_t, std::array<Vector, 2>> startWitnessFieldsAfterOneStep(
                const std::string& name) {
            const auto& pc = *bunch_m->getParticleContainer(1);
            // A copy, not a view that may alias the attribute on a host build.
            auto startIds = Kokkos::create_mirror(pc.ID.getView());
            Kokkos::deep_copy(startIds, pc.ID.getView());
            const std::size_t startCount = pc.getLocalNum();
            placeRequester(-0.1);
            const auto solver = makeSolver();
            EmittingSamplers samplers({{}, {witnessSampler()}});
            integrator(name, *solver, samplers)->advance();

            const auto witness = fields(1);
            auto ids = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.ID.getView());
            std::map<std::int64_t, std::array<Vector, 2>> result;
            for (std::size_t i = 0; i < witness.size(); ++i) {
                for (std::size_t j = 0; j < startCount; ++j) {
                    if (ids(i) == startIds(j)) result[ids(i)] = witness[i];
                }
            }
            return result;
        }

        /// One step of scheme @p name with the source away from the requesting element: one
        /// backend solve and no field at the witnesses.
        void expectNoWitnessFieldsAfterOneStepOutside(const std::string& name) {
            placeRequester(2.0);
            const auto solver = makeSolver();
            EmittingSamplers samplers({{}, {witnessSampler()}});
            integrator(name, *solver, samplers)->advance();
            EXPECT_EQ(solver->backendSolveCount(), 1u);
            ASSERT_EQ(fields(1).size(), witnesses_m.size() + 1);
            expectNoField(1);
        }

        /// E of every particle of container @p container, by particle ID.
        std::map<std::int64_t, Vector> heldE(std::size_t container) const {
            const auto& pc = *bunch_m->getParticleContainer(container);
            auto E   = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.E.getView());
            auto ids = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc.ID.getView());
            std::map<std::int64_t, Vector> result;
            for (std::size_t i = 0; i < pc.getLocalNum(); ++i)
                result[ids(i)] = E(i);
            return result;
        }

        /// E of the particles of the one record of phase-space file @p file, by particle ID.
        static std::map<std::int64_t, Vector> recordedE(const std::string& file) {
            auto props    = H5CreateFileProp();
            MPI_Comm comm = ippl::Comm->getCommunicator();
            EXPECT_EQ(H5SetPropFileMPIOCollective(props, &comm), H5_SUCCESS);
            auto h5 = H5OpenFile(file.c_str(), H5_O_RDONLY, props);
            EXPECT_EQ(H5CloseProp(props), H5_SUCCESS);
            EXPECT_EQ(H5GetNumSteps(h5), 1);
            EXPECT_EQ(H5SetStep(h5, 0), H5_SUCCESS);
            const std::size_t count = std::max<h5_ssize_t>(0, H5PartGetNumParticles(h5));
            std::vector<h5_int64_t> ids(count);
            std::array<std::vector<h5_float64_t>, 3> e;
            EXPECT_EQ(H5PartReadDataInt64(h5, "id", ids.data()), H5_SUCCESS);
            const std::array<const char*, 3> names{"Ex", "Ey", "Ez"};
            for (unsigned d = 0; d < 3; ++d) {
                e[d].resize(count);
                EXPECT_EQ(H5PartReadDataFloat64(h5, names[d], e[d].data()), H5_SUCCESS);
            }
            EXPECT_EQ(H5CloseFile(h5), H5_SUCCESS);
            std::map<std::int64_t, Vector> result;
            for (std::size_t i = 0; i < count; ++i)
                result[ids[i]] = Vector(e[0][i], e[1][i], e[2][i]);
            return result;
        }

        /// Expect E = B = 0 at every particle of container @p container.
        void expectNoField(std::size_t container) const {
            for (const auto& [E, B] : fields(container)) {
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_EQ(E(d), 0.0);
                    EXPECT_EQ(B(d), 0.0);
                }
            }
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
        std::unique_ptr<DataSink> sink_m;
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

    TEST_F(SelfFieldRequestStepTest, BorisStepInsideGivesTheWitnessesTheField) {
        expectWitnessFieldsAfterOneStepInside("BORIS");
    }

    TEST_F(SelfFieldRequestStepTest, BorisPrestepStepInsideGivesTheWitnessesTheField) {
        expectWitnessFieldsAfterOneStepInside("BORIS-PRESTEP");
    }

    // BORIS-PRESTEP and RK4 both solve at the start positions and gather there, before any drift,
    // so from the same start the witnesses present at the start hold the same E and B after the
    // step, up to the rounding of the deposition (atomic sums in any order on a GPU). A gather
    // after the first half drift would take the field of R_n at R_{n+1/2}, a few percent off.
    TEST_F(SelfFieldRequestStepTest, BorisPrestepGivesTheWitnessesTheFieldAtTheStartPositions) {
        const auto rk4 = startWitnessFieldsAfterOneStep("RK4");
        restart();
        const auto prestep = startWitnessFieldsAfterOneStep("BORIS-PRESTEP");
        ASSERT_EQ(rk4.size(), witnesses_m.size());
        ASSERT_EQ(prestep.size(), witnesses_m.size());
        for (const auto& [id, field] : rk4) {
            ASSERT_EQ(prestep.count(id), 1u) << id;
            EXPECT_GT(std::sqrt(dot(field[0], field[0])), 0.0) << id;
            const double eTolerance = 1e-12 * std::sqrt(dot(field[0], field[0]));
            const double bTolerance = 1e-12 * std::sqrt(dot(field[1], field[1]));
            for (unsigned d = 0; d < 3; ++d) {
                EXPECT_NEAR(prestep.at(id)[0](d), field[0](d), eTolerance) << id << " " << d;
                EXPECT_NEAR(prestep.at(id)[1](d), field[1](d), bTolerance) << id << " " << d;
            }
        }
    }

    // RK4 gathers the witness field after emit() and holds it over its four stages.
    TEST_F(SelfFieldRequestStepTest, Rk4StepInsideGivesTheWitnessesTheField) {
        expectWitnessFieldsAfterOneStepInside("RK4");
    }

    TEST_F(SelfFieldRequestStepTest, StepOutsideSolvesOnceAndLeavesTheWitnessesAlone) {
        expectNoWitnessFieldsAfterOneStepOutside("BORIS");
    }

    TEST_F(SelfFieldRequestStepTest, Rk4StepOutsideSolvesOnceAndLeavesTheWitnessesAlone) {
        expectNoWitnessFieldsAfterOneStepOutside("RK4");
    }

    TEST_F(SelfFieldRequestStepTest, OnlyOnRequestSolvesNothingOutside) {
        placeRequester(2.0);
        const auto solver = makeSolver(true);
        EmittingSamplers samplers({{}, {witnessSampler()}});
        integrator("BORIS", *solver, samplers)->advance();
        EXPECT_EQ(solver->backendSolveCount(), 0u);
        expectNoField(0);
        expectNoField(1);
    }

    TEST_F(SelfFieldRequestStepTest, OnlyOnRequestSolvesInside) {
        expectWitnessFieldsAfterOneStepInside("BORIS", true);
    }

    TEST_F(SelfFieldRequestStepTest, StepInsideSkippedByMinBinEmittedLeavesNoWitnessField) {
        placeRequester(-0.1);
        const auto solver = makeSolver(true);
        EmittingSamplers samplers({{}, {witnessSampler()}});
        integrator("BORIS", *solver, samplers)->advance();
        ASSERT_EQ(solver->backendSolveCount(), 2u);
        const auto witness = fields(1);
        ASSERT_FALSE(witness.empty());
        EXPECT_GT(std::sqrt(dot(witness[0][0], witness[0][0])), 0.0);

        // The next step holds no more particles than MINBINEMITTED: the field of the step before
        // is not handed out again.
        integrator("BORIS", *solver, samplers, 1000)->advance();
        EXPECT_EQ(solver->backendSolveCount(), 2u);
        expectNoField(0);
        expectNoField(1);
    }

    // With SCFIELDDUMPSTEPS = 0 the step 0 writes the phase space once its self field is set,
    // with the self field at the particles; neither a later step nor a step without a solve does.
    TEST_F(SelfFieldRequestStepTest, SelfFieldDumpRightAfterTheSolve) {
        placeRequester(2.0);
        DataSinkOptions options;
        options.enableHDF5       = true;
        options.ebDump           = true;
        options.scFieldDumpSteps = 0;
        const std::string file   = (directory_m.path() / "dump_c0.h5").string();
        std::vector<std::size_t> steps;
        std::vector<double> dumpedEx;
        std::vector<double> heldEx;
        {
            auto first  = std::make_unique<H5PartWrapperForPT>(file, options, H5_O_WRONLY);
            auto second = std::make_unique<H5PartWrapperForPT>(
                    (directory_m.path() / "dump_c1.h5").string(), options, H5_O_WRONLY);
            DataSink sink(
                    options, {first.get(), second.get()}, 2, (directory_m.path() / "dump").string(),
                    "test.in");
            const auto solver = makeSolver();
            EmittingSamplers samplers{EmittingSamplers::PerContainer(2)};
            const auto withSink = [&](int minBinEmitted) {
                return makeNumericalIntegrator(
                        "BORIS", {*bunch_m, beamline_m, *solver, samplers, DirichletPlaneConfig{},
                                  minBinEmitted, false, &sink});
            };
            // Skipped by MINBINEMITTED: no solve, no dump.
            withSink(1000)->advance();
            ASSERT_EQ(solver->backendSolveCount(), 0u);
            withSink(0)->advance();
            ASSERT_EQ(solver->backendSolveCount(), 1u);
            for (const auto& field : fields(0))
                heldEx.push_back(field[0](0));
            bunch_m->incTrackSteps();
            withSink(0)->advance();
            ASSERT_EQ(solver->backendSolveCount(), 2u);
        }
        auto props    = H5CreateFileProp();
        MPI_Comm comm = ippl::Comm->getCommunicator();
        EXPECT_EQ(H5SetPropFileMPIOCollective(props, &comm), H5_SUCCESS);
        auto h5 = H5OpenFile(file.c_str(), H5_O_RDONLY, props);
        EXPECT_EQ(H5CloseProp(props), H5_SUCCESS);
        ASSERT_EQ(H5GetNumSteps(h5), 1);
        EXPECT_EQ(H5SetStep(h5, 0), H5_SUCCESS);
        const auto count = H5PartGetNumParticles(h5);
        ASSERT_EQ(count, static_cast<h5_ssize_t>(heldEx.size()));
        dumpedEx.resize(count);
        EXPECT_EQ(H5PartReadDataFloat64(h5, "Ex", dumpedEx.data()), H5_SUCCESS);
        EXPECT_EQ(H5CloseFile(h5), H5_SUCCESS);
        // No element adds a field, so the E the kick used is the self field of the dump.
        EXPECT_EQ(dumpedEx, heldEx);
        EXPECT_GT(std::abs(*std::max_element(dumpedEx.begin(), dumpedEx.end())), 0.0);
    }

    // With SCFIELDDUMPSTEPS = 0 the record of step 0 is written after the witnesses have their
    // field, in each scheme: every witness record holds the field the witness carries through the
    // step, which is not zero; the witness born in the step is in the record under BORIS and RK4,
    // which emit before the gather, and not under BORIS-PRESTEP, which emits after it. The source
    // record holds the self field of the source. No element adds a field, so E after the step is
    // the self field of the step, up to the rounding of the frame changes of addExternalFields()
    // into the rotated element.
    TEST_F(SelfFieldRequestStepTest, SelfFieldDumpHoldsTheWitnessField) {
        if (ippl::Comm->size() != 1) GTEST_SKIP() << "one rank only";
        const auto expectRecordIsHeld = [](const std::map<std::int64_t, Vector>& record,
                                           const std::map<std::int64_t, Vector>& held) {
            for (const auto& [id, E] : record) {
                ASSERT_EQ(held.count(id), 1u) << id;
                const Vector difference = E - held.at(id);
                EXPECT_LE(
                        std::sqrt(dot(difference, difference)),
                        1e-12 * std::sqrt(dot(held.at(id), held.at(id))))
                        << id;
            }
        };
        for (const std::string name : {"BORIS", "BORIS-PRESTEP", "RK4"}) {
            SCOPED_TRACE(name);
            restart();
            placeRequester(-0.1);
            DataSinkOptions options;
            options.enableHDF5       = true;
            options.ebDump           = true;
            options.scFieldDumpSteps = 0;
            const std::string stem   = (directory_m.path() / ("witness-dump-" + name)).string();
            const std::array<std::string, 2> files{stem + "_c0.h5", stem + "_c1.h5"};
            {
                auto first  = std::make_unique<H5PartWrapperForPT>(files[0], options, H5_O_WRONLY);
                auto second = std::make_unique<H5PartWrapperForPT>(files[1], options, H5_O_WRONLY);
                DataSink sink(options, {first.get(), second.get()}, 2, stem, "test.in");
                const auto solver = makeSolver();
                EmittingSamplers samplers({{}, {witnessSampler()}});
                makeNumericalIntegrator(
                        name, {*bunch_m, beamline_m, *solver, samplers, DirichletPlaneConfig{}, 0,
                               false, &sink})
                        ->advance();
                ASSERT_EQ(solver->backendSolveCount(), 2u);
            }

            const auto source = recordedE(files[0]);
            EXPECT_EQ(source.size(), heldE(0).size());
            expectRecordIsHeld(source, heldE(0));

            const auto witness = recordedE(files[1]);
            EXPECT_EQ(witness.size(), witnesses_m.size() + (name == "BORIS-PRESTEP" ? 0 : 1));
            expectRecordIsHeld(witness, heldE(1));
            for (const auto& [id, E] : witness)
                EXPECT_GT(std::sqrt(dot(E, E)), 0.0) << id;
        }
    }
}  // namespace
