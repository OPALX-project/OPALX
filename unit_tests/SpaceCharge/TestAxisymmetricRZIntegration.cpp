#include <gtest/gtest.h>

#include "../TemporaryDirectory.h"
#include "Attributes/Attributes.h"
#include "Distribution/EmittedFromFile.h"
#include "Ippl.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "SpaceCharge/SpaceChargeFactory.h"
#include "Steppers/CollectiveRK4.h"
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

            static void configureBeam(Beam& beam) {
                Attributes::setPredefinedString(*beam.findAttribute("PARTICLE"), "ELECTRON");
                beam.update();
            }

            static std::vector<std::size_t> seedParticles(
                    PartBunch_t& bunch, bool spreadAcrossRanks, double charge) {
                const int rank  = ippl::Comm->rank();
                const auto size = static_cast<std::size_t>(ippl::Comm->size());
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
                Kokkos::deep_copy(particles->InvalidMask.getView(), false);
                return indices;
            }

            static SpaceChargeStepState stepState(
                    std::size_t index, double time, bool emitting = false) {
                SpaceChargeStepState step;
                step.step            = index;
                step.time            = time;
                step.timeStep        = timeStep;
                step.emissionActive  = emitting;
                step.emittedFraction = emitting ? 0.5 : 1.0;
                step.mpiSize         = ippl::Comm->size();
                return step;
            }

            static void dispatch(
                    PartBunch_t& bunch, SpaceChargeSolver& solver,
                    const SpaceChargeStepState& step) {
                const std::array<std::uint8_t, 1> active{1};
                const auto population = bunch.getTotalNumAllContainers();
                EXPECT_EQ(population, positions.size());
                EXPECT_TRUE(solver.solveForPopulation(population, 0, [&] {
                    return SpaceChargeSolveContext(active, step);
                }));
            }

            static ParticleFields readFields(
                    PartBunch_t& bunch, const std::vector<std::size_t>& indices) {
                auto particles = bunch.getParticleContainer();
                const auto e   = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), particles->E.getView());
                const auto b = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), particles->B.getView());
                ParticleFields fields{};
                const auto checked =
                        std::min<std::size_t>(indices.size(), particles->getLocalNum());
                for (std::size_t i = 0; i < checked; ++i) {
                    for (std::size_t d = 0; d < 3; ++d) {
                        EXPECT_TRUE(std::isfinite(e(i)[d]));
                        EXPECT_TRUE(std::isfinite(b(i)[d]));
                        fields[6 * indices[i] + d]     = e(i)[d];
                        fields[6 * indices[i] + d + 3] = b(i)[d];
                    }
                }
                ippl::Comm->allreduce(fields.data(), fields.size(), std::plus<double>{});
                return fields;
            }

            static void expectFieldsNear(
                    const ParticleFields& actual, const ParticleFields& expected) {
                for (std::size_t i = 0; i < actual.size(); ++i) {
                    SCOPED_TRACE(i);
                    const double floor = i % 6 < 3 ? 1.0 : 1.0e-12;
                    const double scale = std::max(floor, std::abs(expected[i]));
                    EXPECT_NEAR(actual[i], expected[i], 2.0e-9 * scale);
                }
            }

            static ParticleFields solve(Beam& beam, bool spreadAcrossRanks, double charge) {
                const auto settings = config();
                PartBunch_t bunch(
                        {charge}, {Physics::m_e}, {&beam}, {positions.size()}, 1.0, "LF2",
                        makeCartesianDomainConfig(settings));
                const auto indices   = seedParticles(bunch, spreadAcrossRanks, charge);
                const auto particles = bunch.getParticleContainer();
                auto solver          = makeSpaceChargeSolver(settings, bunch, nullptr);
                dispatch(bunch, *solver, stepState(0, 0.0, true));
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
                const auto checked =
                        std::min<std::size_t>(indices.size(), particles->getLocalNum());
                for (std::size_t i = 0; i < checked; ++i) {
                    EXPECT_DOUBLE_EQ(dt(i), timeStep);
                    for (std::size_t d = 0; d < 3; ++d) {
                        EXPECT_DOUBLE_EQ(r(i)[d], positions[indices[i]][d]);
                        EXPECT_DOUBLE_EQ(p(i)[d], momentum[d]);
                    }
                }
                return readFields(bunch, indices);
            }
        };

        TEST_F(AxisymmetricRZIntegrationTest, FactoryFieldsAreIndependentOfParticleOwnership) {
            if (static_cast<std::size_t>(ippl::Comm->size()) > zCells) {
                GTEST_SKIP() << "The test requires at least one z cell per rank.";
            }
            Beam beam;
            configureBeam(beam);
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

        TEST_F(AxisymmetricRZIntegrationTest, RK4StageSolvesKeepTheConductingPlaneFixed) {
            if (static_cast<std::size_t>(ippl::Comm->size()) > zCells) GTEST_SKIP();
            Beam beam;
            configureBeam(beam);
            auto settings                        = config();
            settings.rk4StageSolves              = true;
            settings.dirichletPlane.kind         = DirichletPlaneType::ShiftedGreen;
            settings.dirichletPlane.planeZ       = 0.00025;
            settings.dirichletPlane.maximumSteps = 1;
            PartBunch_t bunch(
                    {macroCharge}, {Physics::m_e}, {&beam}, {positions.size()}, 1.0, "RK4",
                    makeCartesianDomainConfig(settings));
            const auto indices = seedParticles(bunch, true, macroCharge);
            const auto pc      = bunch.getParticleContainer();
            auto freeSpace     = makeSpaceChargeSolver(config(), bunch, nullptr);
            auto images        = makeSpaceChargeSolver(settings, bunch, nullptr);
            dispatch(bunch, *freeSpace, stepState(0, 0.0));
            auto direct = readFields(bunch, indices);
            dispatch(bunch, *images, stepState(0, 0.0));

            // Impose a rigid, uniformly accelerated trajectory. The two midpoint states
            // have the same boost but different positions relative to the fixed cathode.
            constexpr double gain = 0.1;  // Change in p_z/(mc) over one step.
            const auto* ref       = pc->getReference();
            const double drive    = gain * ref->getM() / (ref->getQ() * Physics::c * timeStep);
            const std::array<std::uint8_t, 1> active{1};
            double previousEz = 0.0;
            collective_rk4::Stepper stepper;
            stepper.advance(bunch, [&](double fraction, bool) {
                if (fraction != 0.0) {
                    const auto stage = stepState(0, fraction * timeStep);
                    freeSpace->solve({active, stage});
                    direct = readFields(bunch, indices);
                    images->solve({active, stage});
                }
                const auto total = readFields(bunch, indices);
                const double ez  = total[2] - direct[2];  // On-axis image field.
                EXPECT_GT(ez, 0.0);
                if (fraction != 0.0) EXPECT_LT(ez, previousEz);
                previousEz = ez;

                // At x > 0, y = 0 the reflected source recedes with velocity -beta*c.
                const double uz   = momentum[2] + fraction * gain;
                const double beta = uz / std::hypot(1.0, uz);
                const double ex   = total[6] - direct[6];
                EXPECT_GT(ex, 0.0);
                EXPECT_NEAR(Physics::c * (total[10] - direct[10]), -beta * ex, 1.e-9 * ex);
                Kokkos::deep_copy(pc->E.getView(), Vector(0.0, 0.0, drive));
                Kokkos::deep_copy(pc->B.getView(), Vector(0.0));
            });
            EXPECT_EQ(images->backendSolveCount(), 4u);
            EXPECT_EQ(images->redistributionCount(), 0u);
        }

        TEST_F(AxisymmetricRZIntegrationTest, EndpointBirthDoesNotChangeFieldsOnExistingParticles) {
            if (static_cast<std::size_t>(ippl::Comm->size()) > zCells) {
                GTEST_SKIP() << "The test requires at least one z cell per rank.";
            }
            Beam beam;
            configureBeam(beam);
            const auto settings = config();
            PartBunch_t bunch(
                    {macroCharge}, {Physics::m_e}, {&beam}, {positions.size()}, 1.0, "LF2",
                    makeCartesianDomainConfig(settings));
            const auto indices   = seedParticles(bunch, true, macroCharge);
            const auto particles = bunch.getParticleContainer();
            const auto newborn   = positions.size() - 1;
            auto r               = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), particles->R.getView());
            auto dt = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), particles->dt.getView());
            auto invalid = particles->InvalidMask.getHostMirror();
            for (std::size_t i = 0; i < indices.size(); ++i) {
                invalid(i) = indices[i] == newborn;
                if (invalid(i)) {
                    r(i)  = Vector(0.005, 0.0, 0.012);
                    dt(i) = 0.0;
                }
            }
            Kokkos::deep_copy(particles->R.getView(), r);
            Kokkos::deep_copy(particles->dt.getView(), dt);
            Kokkos::deep_copy(particles->InvalidMask.getView(), invalid);

            auto solver = makeSpaceChargeSolver(settings, bunch, nullptr);
            dispatch(bunch, *solver, stepState(0, 0.0, true));
            auto reference = readFields(bunch, indices);
            Kokkos::deep_copy(particles->InvalidMask.getView(), false);
            dispatch(bunch, *solver, stepState(1, timeStep, true));
            auto endpoint = readFields(bunch, indices);
            // The newborn is a valid field target. Compare only the older particles.
            std::fill_n(endpoint.begin() + 6 * newborn, 6, 0.0);
            expectFieldsNear(endpoint, reference);

            for (std::size_t i = 0; i < indices.size(); ++i) {
                if (indices[i] == newborn) dt(i) = 0.5 * timeStep;
            }
            Kokkos::deep_copy(particles->dt.getView(), dt);
            dispatch(bunch, *solver, stepState(2, 2 * timeStep, true));
            EXPECT_GT(std::abs(readFields(bunch, indices)[6] - reference[6]), 1.0);
            EXPECT_EQ(solver->backendSolveCount(), 3u);
        }

        TEST_F(AxisymmetricRZIntegrationTest, CathodeGatherEnforcesTangentialBoundaryAtR0Z) {
            if (static_cast<std::size_t>(ippl::Comm->size()) > zCells) {
                GTEST_SKIP() << "The test requires at least one z cell per rank.";
            }
            Beam beam;
            configureBeam(beam);
            auto settings                        = config();
            settings.dirichletPlane.kind         = DirichletPlaneType::ShiftedGreen;
            settings.dirichletPlane.planeZ       = 0.001;
            settings.dirichletPlane.maximumSteps = 1;
            const double planeZ                  = settings.dirichletPlane.planeZ;
            constexpr double probeSpacing        = 1.0e-5;
            PartBunch_t bunch(
                    {macroCharge}, {Physics::m_e}, {&beam}, {positions.size()}, 1.0, "LF2",
                    makeCartesianDomainConfig(settings));
            const auto indices   = seedParticles(bunch, true, macroCharge);
            const auto particles = bunch.getParticleContainer();
            auto r               = particles->R.getHostMirror();
            auto p               = particles->P.getHostMirror();
            auto dt              = particles->dt.getHostMirror();
            // Probe the lower-face case, a plane within the first half cell, and a plane
            // between two cell centers. The latter two include a returning charged particle.
            for (double returnOffset : {5.0e-5, -1.1e-4, -1.3e-3}) {
                SCOPED_TRACE(returnOffset);
                for (std::size_t i = 0; i < indices.size(); ++i) {
                    const auto index = indices[i];
                    r(i)             = positions[index];
                    p(i)             = momentum;
                    dt(i)            = timeStep;
                    if (index == 0) {
                        r(i)[2] = planeZ + 5.0e-5;
                    } else if (index <= 3) {
                        // Zero-duration probes sample the field without modifying its mesh.
                        r(i)  = Vector(0.0005, 0.0, planeZ + (index - 1) * probeSpacing);
                        dt(i) = 0.0;
                    } else if (index == 4) {
                        r(i)[2] = planeZ + returnOffset;
                        if (returnOffset < 0.0) p(i)[2] = -momentum[2];
                    }
                }
                Kokkos::deep_copy(particles->R.getView(), r);
                Kokkos::deep_copy(particles->P.getView(), p);
                Kokkos::deep_copy(particles->dt.getView(), dt);
                auto solver = makeSpaceChargeSolver(settings, bunch, nullptr);
                dispatch(bunch, *solver, stepState(0, 0.0, true));
                const auto images = readFields(bunch, indices);
                EXPECT_DOUBLE_EQ(images[6], 0.0);
                EXPECT_GT(std::abs(images[8]), 1.0);
                EXPECT_GT(std::abs(images[10]), 1.0e-10);
                EXPECT_GT(std::abs(images[12]), 1.0e-3);
                EXPECT_NEAR(images[18], 2 * images[12], 1.0e-10 * std::abs(images[12]));

                dispatch(bunch, *solver, stepState(1, timeStep, true));
                const auto expired = readFields(bunch, indices);
                EXPECT_GT(std::abs(expired[6]), 1.0);

                // Three equal charges source the field. One can return toward the cathode.
                // In the ASTRA convention B = beta_s (z-hat x E) / c at each probe.
                const double meanUz = returnOffset < 0.0 ? momentum[2] / 3.0 : momentum[2];
                const double beta   = meanUz / std::hypot(1.0, meanUz);
                auto expected       = images;
                for (std::size_t j = 0; j < positions.size(); ++j) {
                    expected[6 * j + 3] = -beta * images[6 * j + 1] / Physics::c;
                    expected[6 * j + 4] = beta * images[6 * j] / Physics::c;
                    expected[6 * j + 5] = 0.0;
                }
                auto compatibleSettings           = settings;
                compatibleSettings.astraImageBphi = true;
                auto compatible = makeSpaceChargeSolver(compatibleSettings, bunch, nullptr);
                dispatch(bunch, *compatible, stepState(0, 0.0, true));
                const auto fields = readFields(bunch, indices);
                EXPECT_DOUBLE_EQ(fields[10], 0.0);
                expectFieldsNear(fields, expected);
                dispatch(bunch, *compatible, stepState(1, timeStep, true));
                expectFieldsNear(readFields(bunch, indices), expired);
            }
        }

        TEST_F(AxisymmetricRZIntegrationTest, ReusesTranslatedAndDilatedFreeSpaceFields) {
            if (static_cast<std::size_t>(ippl::Comm->size()) > zCells) {
                GTEST_SKIP() << "The test requires at least one z cell per rank.";
            }
            Beam beam;
            configureBeam(beam);
            auto settings            = config();
            settings.reuse.enabled   = true;
            settings.reuse.tolerance = 0.15;
            PartBunch_t bunch(
                    {macroCharge}, {Physics::m_e}, {&beam}, {positions.size()}, 1.0, "LF2",
                    makeCartesianDomainConfig(settings));
            const auto indices = seedParticles(bunch, true, macroCharge);
            auto particles     = bunch.getParticleContainer();
            auto cached        = makeSpaceChargeSolver(settings, bunch, nullptr);
            auto fresh         = makeSpaceChargeSolver(config(), bunch, nullptr);

            dispatch(bunch, *cached, stepState(1, timeStep));
            EXPECT_EQ(cached->backendSolveCount(), 1u);
            const auto original = readFields(bunch, indices);

            Kokkos::deep_copy(particles->E.getView(), Vector(42.0));
            Kokkos::deep_copy(particles->B.getView(), Vector(42.0));
            dispatch(bunch, *cached, stepState(2, 2.0 * timeStep));
            EXPECT_EQ(cached->backendSolveCount(), 1u);
            expectFieldsNear(readFields(bunch, indices), original);

            auto r                       = particles->R.getHostMirror();
            auto p                       = particles->P.getHostMirror();
            constexpr double translation = 0.003;
            for (std::size_t i = 0; i < indices.size(); ++i) {
                r(i) = positions[indices[i]];
                r(i)[2] += translation;
            }
            Kokkos::deep_copy(particles->R.getView(), r);
            dispatch(bunch, *cached, stepState(3, 3.0 * timeStep));
            EXPECT_EQ(cached->backendSolveCount(), 1u);
            expectFieldsNear(readFields(bunch, indices), original);

            constexpr double dilation = 1.01;
            constexpr double newPz    = 0.405;
            const double gamma0       = std::hypot(1.0, momentum[2]);
            const double gamma        = std::hypot(1.0, newPz);
            for (std::size_t i = 0; i < indices.size(); ++i) {
                const auto& point = positions[indices[i]];
                r(i) =
                        Vector(dilation * point[0], dilation * point[1],
                               translation + dilation * point[2] * gamma0 / gamma);
                p(i) = Vector(0.0, 0.0, newPz);
            }
            Kokkos::deep_copy(particles->R.getView(), r);
            Kokkos::deep_copy(particles->P.getView(), p);
            const auto dilatedStep = stepState(4, 4.0 * timeStep);
            dispatch(bunch, *cached, dilatedStep);
            EXPECT_EQ(cached->backendSolveCount(), 1u);
            EXPECT_EQ(cached->redistributionCount(), 0u);
            const auto dilated = readFields(bunch, indices);

            // All rest-frame dimensions scaled by the same factor. The field scales
            // as its inverse square before transforming to the new lab-frame boost.
            auto scaled = original;
            for (std::size_t i = 0; i < scaled.size(); i += 6) {
                scaled[i] *= gamma / gamma0;
                scaled[i + 1] *= gamma / gamma0;
                scaled[i + 3] *= newPz / momentum[2];
                scaled[i + 4] *= newPz / momentum[2];
            }
            for (double& component : scaled)
                component /= dilation * dilation;
            expectFieldsNear(dilated, scaled);
            dispatch(bunch, *fresh, dilatedStep);
            EXPECT_EQ(fresh->backendSolveCount(), 1u);
            expectFieldsNear(dilated, readFields(bunch, indices));
        }

        TEST_F(AxisymmetricRZIntegrationTest, RefreshesAtBothAgeLimitsAndAfterLoss) {
            if (static_cast<std::size_t>(ippl::Comm->size()) > zCells) {
                GTEST_SKIP() << "The test requires at least one z cell per rank.";
            }
            Beam beam;
            configureBeam(beam);
            auto settings               = config();
            settings.reuse.enabled      = true;
            settings.reuse.maximumSteps = 2;
            settings.reuse.maximumTime  = 2.5 * timeStep;
            PartBunch_t bunch(
                    {macroCharge}, {Physics::m_e}, {&beam}, {positions.size()}, 1.0, "LF2",
                    makeCartesianDomainConfig(settings));
            const auto indices = seedParticles(bunch, true, macroCharge);
            auto solver        = makeSpaceChargeSolver(settings, bunch, nullptr);

            dispatch(bunch, *solver, stepState(1, timeStep));
            EXPECT_EQ(solver->backendSolveCount(), 1u);
            dispatch(bunch, *solver, stepState(2, 1.75 * timeStep));
            dispatch(bunch, *solver, stepState(3, 2.5 * timeStep));
            EXPECT_EQ(solver->backendSolveCount(), 1u);
            dispatch(bunch, *solver, stepState(4, 3.25 * timeStep));
            EXPECT_EQ(solver->backendSolveCount(), 2u);
            dispatch(bunch, *solver, stepState(5, 6.0 * timeStep));
            EXPECT_EQ(solver->backendSolveCount(), 3u);

            // Emulate the tracker marking a loss before the particle is removed.
            // This interior particle changes the charge without changing the bounds.
            constexpr std::size_t lost = 2;
            auto particles             = bunch.getParticleContainer();
            const auto localLoss       = std::find(indices.begin(), indices.end(), lost);
            if (localLoss != indices.end()) {
                auto invalid = particles->InvalidMask.getHostMirror();
                for (std::size_t i = 0; i < indices.size(); ++i)
                    invalid(i) = indices[i] == lost;
                Kokkos::deep_copy(particles->InvalidMask.getView(), invalid);
            }
            const auto lossStep = stepState(6, 7.0 * timeStep);
            dispatch(bunch, *solver, lossStep);
            EXPECT_EQ(solver->backendSolveCount(), 4u);
            const auto fields = readFields(bunch, indices);
            for (std::size_t i = 0; i < 6; ++i)
                EXPECT_DOUBLE_EQ(fields[6 * lost + i], 0.0);
            auto fresh = makeSpaceChargeSolver(config(), bunch, nullptr);
            dispatch(bunch, *fresh, lossStep);
            expectFieldsNear(fields, readFields(bunch, indices));
        }

        TEST_F(AxisymmetricRZIntegrationTest, RefreshesDuringEmissionAndUntilImagesExpire) {
            if (static_cast<std::size_t>(ippl::Comm->size()) > zCells) {
                GTEST_SKIP() << "The test requires at least one z cell per rank.";
            }
            Beam beam;
            configureBeam(beam);
            auto settings          = config();
            settings.reuse.enabled = true;
            PartBunch_t bunch(
                    {macroCharge}, {Physics::m_e}, {&beam}, {positions.size()}, 1.0, "LF2",
                    makeCartesianDomainConfig(settings));
            const auto indices = seedParticles(bunch, true, macroCharge);
            auto emission      = makeSpaceChargeSolver(settings, bunch, nullptr);
            // The cohort and weights are identical across the first two calls.
            // Only the emission flag prevents reuse.
            dispatch(bunch, *emission, stepState(1, timeStep, true));
            EXPECT_EQ(emission->backendSolveCount(), 1u);
            dispatch(bunch, *emission, stepState(2, 2.0 * timeStep, true));
            EXPECT_EQ(emission->backendSolveCount(), 2u);
            const auto firstFreeStep = stepState(3, 3.0 * timeStep);
            dispatch(bunch, *emission, firstFreeStep);
            EXPECT_EQ(emission->backendSolveCount(), 3u);
            const auto freeFields = readFields(bunch, indices);
            dispatch(bunch, *emission, stepState(4, 4.0 * timeStep));
            EXPECT_EQ(emission->backendSolveCount(), 3u);

            settings.dirichletPlane.kind         = DirichletPlaneType::ShiftedGreen;
            settings.dirichletPlane.maximumSteps = 3;
            auto images                          = makeSpaceChargeSolver(settings, bunch, nullptr);
            dispatch(bunch, *images, stepState(1, timeStep));
            EXPECT_EQ(images->backendSolveCount(), 1u);
            dispatch(bunch, *images, stepState(2, 2.0 * timeStep));
            EXPECT_EQ(images->backendSolveCount(), 2u);
            EXPECT_NE(readFields(bunch, indices), freeFields);
            dispatch(bunch, *images, firstFreeStep);
            EXPECT_EQ(images->backendSolveCount(), 3u);
            expectFieldsNear(readFields(bunch, indices), freeFields);
            dispatch(bunch, *images, stepState(4, 4.0 * timeStep));
            EXPECT_EQ(images->backendSolveCount(), 3u);
            expectFieldsNear(readFields(bunch, indices), freeFields);
        }

        TEST_F(AxisymmetricRZIntegrationTest, RefreshesWhenProfileChangesAtFixedBunchSizes) {
            if (static_cast<std::size_t>(ippl::Comm->size()) > zCells) {
                GTEST_SKIP() << "The test requires at least one z cell per rank.";
            }
            Beam beam;
            configureBeam(beam);
            auto settings          = config();
            settings.reuse.enabled = true;
            PartBunch_t bunch(
                    {macroCharge}, {Physics::m_e}, {&beam}, {positions.size()}, 1.0, "LF2",
                    makeCartesianDomainConfig(settings));
            const auto indices = seedParticles(bunch, true, macroCharge);
            auto cached        = makeSpaceChargeSolver(settings, bunch, nullptr);
            dispatch(bunch, *cached, stepState(1, timeStep));

            // Exchange two interior longitudinal coordinates. This preserves the bunch
            // bounds, RMS sizes and charge while changing the joint radial-axial profile.
            auto particles  = bunch.getParticleContainer();
            auto r          = particles->R.getHostMirror();
            auto rearranged = positions;
            std::swap(rearranged[1][2], rearranged[4][2]);
            for (std::size_t i = 0; i < indices.size(); ++i) {
                r(i) = rearranged[indices[i]];
            }
            Kokkos::deep_copy(particles->R.getView(), r);
            const auto next = stepState(2, 2.0 * timeStep);
            dispatch(bunch, *cached, next);
            EXPECT_EQ(cached->backendSolveCount(), 2u);
            const auto fields = readFields(bunch, indices);
            auto fresh        = makeSpaceChargeSolver(config(), bunch, nullptr);
            dispatch(bunch, *fresh, next);
            expectFieldsNear(fields, readFields(bunch, indices));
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
            configureBeam(beam);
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
