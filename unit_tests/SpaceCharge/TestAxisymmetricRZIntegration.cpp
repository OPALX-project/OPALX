#include <gtest/gtest.h>

#include "../TemporaryDirectory.h"
#include "Attributes/Attributes.h"
#include "Distribution/EmittedFromFile.h"
#include "Ippl.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "SpaceCharge/SpaceChargeFactory.h"
#include "Structure/Beam.h"
#include "Utility/Inform.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <vector>

namespace opalx::spacecharge {
    namespace {
        using Vector                      = Vector_t<double, 3>;
        constexpr double macroCharge      = -2.0e-13;
        constexpr double timeStep         = 1.0e-12;
        constexpr std::size_t radialCells = 6;
        constexpr std::size_t zCells      = 9;
        const std::array positions{Vector(0.0, 0.0, 0.001),     Vector(0.0005, 0.0, 0.002),
                                   Vector(0.0, -0.0006, 0.003), Vector(-0.0008, 0.0, 0.005),
                                   Vector(0.0, 0.001, 0.006),   Vector(0.0007, 0.0007, 0.008)};
        const Vector momentum(0.0, 0.0, 0.4);
        using ParticleFields = std::array<double, 6 * positions.size()>;

        class AxisymmetricRZIntegrationTest : public ::testing::Test {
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

            static AxisymmetricRZConfig config() {
                AxisymmetricRZConfig config;
                config.radialCells        = radialCells;
                config.longitudinalCells  = zCells;
                config.grid.meshSize      = {8, 8, zCells};
                config.grid.decomposition = {false, false, true};
                return config;
            }

            static ParticleFields solve(Beam& beam, bool spreadAcrossRanks, double charge) {
                const int rank      = ippl::Comm->rank();
                const auto size     = static_cast<std::size_t>(ippl::Comm->size());
                const auto settings = config();
                PartBunch_t bunch(
                        {charge}, {Physics::m_e}, {&beam}, {positions.size()}, 1.0, "LF2",
                        makeCartesianDomainConfig(settings));
                bunch.setdT(timeStep);
                bunch.setPcActive(0);
                auto particles = bunch.getParticleContainer();
                std::vector<std::size_t> indices;
                for (std::size_t i = 0; i < positions.size(); ++i) {
                    const int owner = spreadAcrossRanks ? static_cast<int>(i % size) : 0;
                    if (rank == owner) indices.push_back(i);
                }

                // Every rank participates in createParticles even if only rank zero has particles.
                particles->createParticles(indices.size());
                if (!indices.empty()) {
                    auto r  = particles->R.getHostMirror();
                    auto p  = particles->P.getHostMirror();
                    auto dt = particles->dt.getHostMirror();
                    for (std::size_t i = 0; i < indices.size(); ++i) {
                        r(i)  = positions[indices[i]];
                        p(i)  = momentum;
                        dt(i) = timeStep;
                    }
                    particles->setQ(charge);
                    Kokkos::deep_copy(particles->R.getView(), r);
                    Kokkos::deep_copy(particles->P.getView(), p);
                    Kokkos::deep_copy(particles->dt.getView(), dt);
                }

                auto solver = makeSpaceChargeSolver(settings, bunch, nullptr);
                const std::array<std::uint8_t, 1> active{1};
                SpaceChargeStepState step;
                step.timeStep         = timeStep;
                step.emissionActive   = true;
                step.emittedFraction  = 0.5;
                step.mpiSize          = ippl::Comm->size();
                const auto population = bunch.getTotalNumAllContainers();
                EXPECT_EQ(population, positions.size());
                EXPECT_TRUE(solver->solveForPopulation(population, 0, [&] {
                    return SpaceChargeSolveContext(active, step);
                }));
                EXPECT_EQ(solver->backendSolveCount(), 1u);
                EXPECT_EQ(solver->redistributionCount(), 0u);
                EXPECT_EQ(particles->getLocalNum(), indices.size());
                EXPECT_DOUBLE_EQ(particles->getTotalCharge(), positions.size() * charge);

                const auto r = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), particles->R.getView());
                const auto p = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), particles->P.getView());
                const auto dt = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), particles->dt.getView());
                const auto e = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), particles->E.getView());
                const auto b = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), particles->B.getView());

                ParticleFields fields{};
                const auto checked =
                        std::min<std::size_t>(indices.size(), particles->getLocalNum());
                for (std::size_t i = 0; i < checked; ++i) {
                    EXPECT_DOUBLE_EQ(dt(i), timeStep);
                    for (std::size_t d = 0; d < 3; ++d) {
                        EXPECT_DOUBLE_EQ(r(i)[d], positions[indices[i]][d]);
                        EXPECT_DOUBLE_EQ(p(i)[d], momentum[d]);
                        EXPECT_TRUE(std::isfinite(e(i)[d]));
                        EXPECT_TRUE(std::isfinite(b(i)[d]));
                        fields[6 * indices[i] + d]     = e(i)[d];
                        fields[6 * indices[i] + d + 3] = b(i)[d];
                    }
                }
                ippl::Comm->allreduce(fields.data(), fields.size(), std::plus<double>{});
                return fields;
            }
        };

        TEST_F(AxisymmetricRZIntegrationTest, FactoryFieldsAreIndependentOfParticleOwnership) {
            if (static_cast<std::size_t>(ippl::Comm->size()) > zCells) {
                GTEST_SKIP() << "The test requires at least one z cell per rank.";
            }
            Beam beam;
            Attributes::setPredefinedString(*beam.findAttribute("PARTICLE"), "ELECTRON");
            beam.update();
            const auto concentrated = solve(beam, false, macroCharge);
            const auto distributed  = solve(beam, true, macroCharge);
            const auto doubled      = solve(beam, true, 2.0 * macroCharge);

            // Opposite bunch ends have opposite longitudinal fields. The on-axis particle
            // receives neither a radial electric field nor an azimuthal magnetic field.
            EXPECT_GT(concentrated[2], 0.0);
            EXPECT_LT(concentrated[6 * (positions.size() - 1) + 2], 0.0);
            EXPECT_DOUBLE_EQ(concentrated[0], 0.0);
            EXPECT_DOUBLE_EQ(concentrated[1], 0.0);
            EXPECT_DOUBLE_EQ(concentrated[3], 0.0);
            EXPECT_DOUBLE_EQ(concentrated[4], 0.0);
            for (std::size_t i = 0; i < concentrated.size(); ++i) {
                SCOPED_TRACE(i);
                const double floor = i % 6 < 3 ? 1.0 : 1.0e-12;
                const double scale = std::max(floor, std::abs(concentrated[i]));
                EXPECT_NEAR(distributed[i], concentrated[i], 2.0e-11 * scale);
                EXPECT_NEAR(doubled[i], 2.0 * concentrated[i], 4.0e-11 * scale);
            }
        }

        TEST_F(AxisymmetricRZIntegrationTest, DispatchesWithStaggeredCathodeEmission) {
            if (static_cast<std::size_t>(ippl::Comm->size()) > zCells) {
                GTEST_SKIP() << "The test requires at least one z cell per rank.";
            }
            opalx::test::TemporaryDirectory output;
            const auto sourceFile =
                    output.create("axisymmetric-emission", ippl::Comm->getCommunicator())
                    / "source.dat";
            if (ippl::Comm->rank() == 0) {
                std::ofstream file(sourceFile);
                file << "x px y py t pz\n"
                     << "3e-4 0 0 0 -5e-13 0.2\n"
                     << "0 0 4e-4 0 -16e-13 0.2\n"
                     << "-5e-4 0 0 0 -18e-13 0.2\n";
            }
            ippl::Comm->barrier();

            Beam beam;
            Attributes::setPredefinedString(*beam.findAttribute("PARTICLE"), "ELECTRON");
            beam.update();
            auto settings                = config();
            settings.dirichletPlane.kind = DirichletPlaneType::ShiftedGreen;
            PartBunch_t bunch(
                    {macroCharge}, {Physics::m_e}, {&beam}, {3}, 1.0, "LF2",
                    makeCartesianDomainConfig(settings));
            bunch.setdT(timeStep);
            bunch.setPcActive(0);
            auto particles = bunch.getParticleContainer();
            EmittedFromFile sampler(particles, sourceFile.string());
            sampler.setEmissionOffsets(Vector(0.0), Vector(0.0), 0.0, "NONE");
            std::size_t requested = 0;
            sampler.generateParticles(requested, Vector(8.0, 8.0, zCells));
            EXPECT_EQ(requested, 3u);
            auto solver = makeSpaceChargeSolver(settings, bunch, nullptr);
            const std::array<std::uint8_t, 1> active{1};
            SpaceChargeStepState step;
            step.timeStep = timeStep;
            step.mpiSize  = ippl::Comm->size();
            step.time     = -sampler.getGlobalTimeShift();

            for (const std::size_t expected : {1u, 3u}) {
                sampler.emitParticles(step.time, step.timeStep);
                step.emittedFraction  = sampler.getEmittedFraction();
                step.emissionActive   = !sampler.isEmissionDone(step.time);
                const auto population = bunch.getTotalNumAllContainers();
                EXPECT_EQ(population, expected);
                if (expected == 1 && ippl::Comm->rank() != 0) {
                    EXPECT_EQ(particles->getLocalNum(), 0u);
                }
                EXPECT_TRUE(solver->solveForPopulation(population, 0, [&] {
                    return SpaceChargeSolveContext(active, step);
                }));
                EXPECT_DOUBLE_EQ(particles->getTotalCharge(), expected * macroCharge);
                const auto electric = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), particles->E.getView());
                for (std::size_t i = 0; i < particles->getLocalNum(); ++i) {
                    for (unsigned d = 0; d < 3; ++d) {
                        EXPECT_TRUE(std::isfinite(electric(i)[d]));
                    }
                }
                ++step.step;
                step.time += step.timeStep;
            }
            EXPECT_GE(solver->backendSolveCount(), 1u);
            EXPECT_TRUE(sampler.isEmissionDone(step.time));
            ippl::Comm->barrier();
        }
    }  // namespace
}  // namespace opalx::spacecharge
