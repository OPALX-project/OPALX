/**
 * @file TestWitnessFields.cpp
 * @brief Tests of the witness containers a SelfFieldRequest adds to a CartesianPIC3D solve.
 *
 * Covers:
 * - The beam-frame mesh covers the source and the active witness particles inside the witness
 *   region, taken into the solve frame, and nothing else.
 * - Requests the solve rejects: a witness index that names the source or no container, a P3M
 *   backend, a witness region whose axes are not orthonormal or whose half extents are negative.
 *
 * Every test is independent of the number of ranks: rank 0 creates all particles.
 */

#include <gtest/gtest.h>

#include "../TemporaryDirectory.h"
#include "GaussianBunchReference.h"

#include "AbstractObjects/OpalData.h"
#include "Algorithms/Quaternion.hpp"
#include "PartBunch/BunchStateHandler.h"
#include "PartBunch/CartesianDomain.h"
#include "Physics/Physics.h"
#include "SpaceCharge/CartesianPIC3D/CartesianDomainUpdater.h"
#include "SpaceCharge/CartesianPIC3D/CartesianPIC3DAlgorithm.h"
#include "SpaceCharge/Poisson/PoissonSolver.h"
#include "SpaceCharge/SelfFieldRequest.h"
#include "Structure/DataSink.h"
#include "Utilities/OpalException.h"
#include "Utilities/Options.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace opalx::spacecharge {
    namespace {

        using namespace opalx::test;
        using Particles = ParticleContainer<double, 3>;

        /// Rank 0 adds @p labPositions to @p particles, written in their reference frame; the
        /// other ranks add none. Collective.
        void addParticlesAt(Particles& particles, const std::vector<Vector>& labPositions) {
            const std::size_t count = ippl::Comm->rank() == 0 ? labPositions.size() : 0;
            const std::size_t first = particles.getLocalNum();
            particles.createParticles(count);
            auto positions =
                    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), particles.R.getView());
            for (std::size_t i = 0; i < count; ++i) {
                positions(first + i) = particles.getToLabTrafo().transformFrom(labPositions[i]);
            }
            Kokkos::deep_copy(particles.R.getView(), positions);
        }

        /// A unit vector along @p direction.
        Vector unit(const Vector& direction) {
            return direction / std::sqrt(direction.dot(direction));
        }

        class WitnessFieldsTest : public ::testing::Test {
        protected:
            static void SetUpTestSuite() {
                int argc    = 0;
                char** argv = nullptr;
                ippl::initialize(argc, argv);
                gmsg                = new Inform(nullptr, -1);
                Options::enableHDF5 = false;
            }

            static void TearDownTestSuite() {
                delete gmsg;
                gmsg = nullptr;
                ippl::finalize();
            }

            void SetUp() override {
                auto* opal           = OpalData::getInstance();
                savedInput_m         = opal->getInputFn();
                const auto directory = outputDirectory_m.create(
                        "opalx-witness-fields", ippl::Comm->getCommunicator());
                opal->storeInputFn((directory / "witness_fields.opal").string());
            }

            void TearDown() override {
                ippl::Comm->barrier();
                OpalData::getInstance()->storeInputFn(savedInput_m);
                outputDirectory_m.reset();
                ippl::Comm->barrier();
            }

            static CartesianPIC3DConfig binnedConfig(std::array<std::size_t, 3> meshSize) {
                CartesianPIC3DConfig result;
                result.backend                      = PoissonSolverType::Open;
                result.greenFunction                = GreenFunctionType::Integrated;
                result.grid.meshSize                = meshSize;
                result.grid.decomposition           = {true, true, true};
                result.binning                      = BinningConfig{};
                result.binning->maximumBins         = 1;
                result.binning->adaptive            = false;
                result.binning->tablePrintFrequency = 0;
                return result;
            }

            /// A box around @p centre with axes rotated about (1, 1, 1) and @p half extents.
            static OrientedBox rotatedBox(const Vector& centre, const Vector& half) {
                const CoordinateSystemTrafo rotation(
                        Vector(0.0), getQuaternion(unit(Vector(0.2, -0.3, 1.0)), Vector(0, 0, 1)));
                OrientedBox box;
                box.centre = centre;
                for (unsigned k = 0; k < 3; ++k) {
                    Vector axis(0.0);
                    axis[k]     = 1.0;
                    box.axes[k] = rotation.rotateFrom(axis);
                }
                box.half = half;
                return box;
            }

            /**
             * @brief A source container and witness containers on one domain, with a
             *        CartesianPIC3D algorithm over all of them.
             *
             * Rank 0 creates every particle. All containers use open particle boundaries, as
             * PartBunch does without a periodic box.
             */
            struct Run {
                CartesianDomain<double, 3> domain;
                std::shared_ptr<BunchStateHandler> state = std::make_shared<BunchStateHandler>();
                std::vector<std::unique_ptr<Particles>> containers;
                DataSink sink;
                std::unique_ptr<CartesianPIC3DAlgorithm> algorithm;
                std::vector<std::uint8_t> activity;

                /**
                 * @param sourceToLab Reference frame of the source to the lab.
                 * @param toSolve Reference frame of the source to the solve frame; @p bunch is
                 *        given in the solve frame.
                 */
                Run(const CartesianPIC3DConfig& config, const GaussianBunch& bunch,
                    std::size_t count, std::size_t witnessContainers,
                    const CoordinateSystemTrafo& sourceToLab = {},
                    const CoordinateSystemTrafo& toSolve     = {})
                    : domain(makeCartesianDomainConfig(config)),
                      sink(DataSinkOptions{}, {}, witnessContainers + 1,
                           OpalData::getInstance()->getInputBasename(),
                           OpalData::getInstance()->getInputFn()),
                      activity(witnessContainers + 1, 1) {
                    const CartesianDomainConfig3D domainConfig = makeCartesianDomainConfig(config);
                    const auto layout =
                            domainConfig.layoutType == ParticleLayoutType::SpatialOverlap
                                    ? Particles::LayoutType::SpatialOverlap
                                    : Particles::LayoutType::Spatial;
                    for (std::size_t c = 0; c <= witnessContainers; ++c) {
                        containers.push_back(
                                std::make_unique<Particles>(
                                        domain.mesh(), domain.layout(), false, layout,
                                        domainConfig.overlapCutoff, ippl::BC::NO));
                        containers.back()->setBunchStateHandler(state);
                        containers.back()->setM(Physics::m_e);
                    }
                    Particles& source       = *containers.front();
                    const std::size_t local = ippl::Comm->rank() == 0 ? count : 0;
                    source.createParticles(local);
                    source.setQ(bunch.charge / static_cast<double>(count));
                    source.setToLabTrafo(sourceToLab);
                    sampleGaussian(source.R.getView(), source.P.getView(), local, bunch);
                    const CoordinateSystemTrafo fromSolve = toSolve.inverted();
                    fromSolve.transformBunchTo(source.R.getView(), local);
                    fromSolve.rotateBunchTo(source.P.getView(), local);
                    Kokkos::deep_copy(source.dt.getView(), 1.0e-12);

                    std::vector<Particles*> pointers;
                    for (const auto& container : containers) {
                        pointers.push_back(container.get());
                    }
                    algorithm = std::make_unique<CartesianPIC3DAlgorithm>(
                            config, pointers,
                            std::make_unique<CartesianPIC3DFieldStorage<double, 3>>(domain), &sink,
                            state);
                }

                Particles& operator[](std::size_t index) { return *containers.at(index); }

                SpaceChargeSolveResult solve(
                        const ParticleFrame& frame, std::optional<SelfFieldRequest> request,
                        std::size_t step = 0) {
                    SpaceChargeStepState stepState;
                    stepState.step       = step;
                    stepState.timeStep   = 1.0e-12;
                    stepState.solveFrame = frame;
                    stepState.request    = std::move(request);
                    return algorithm->solve(SpaceChargeSolveContext(activity, stepState));
                }
            };

            opalx::test::TemporaryDirectory outputDirectory_m;
            std::string savedInput_m;
        };

        TEST_F(WitnessFieldsTest, MeshCoversTheWitnessesInsideTheRegion) {
            CartesianPIC3DConfig config;
            config.backend                         = PoissonSolverType::None;
            config.grid.meshSize                   = {8, 8, 8};
            config.grid.boundingBoxIncreasePercent = 0.0;
            CartesianDomain<double, 3> domain(makeCartesianDomainConfig(config));
            CartesianPIC3DFieldStorage<double, 3> storage(domain);
            storage.initializeFields(PoissonSolverType::None);
            PoissonSolverConfig poissonConfig;
            poissonConfig.type = PoissonSolverType::None;
            auto poisson       = makePoissonSolver(
                    poissonConfig, {&storage.chargeDensity(), &storage.electricField()});

            // Source, an active and an inactive witness container, each in its own rotated and
            // translated reference frame.
            const CoordinateSystemTrafo sourceToLab(
                    Vector(0.1, -0.2, 3.0),
                    getQuaternion(unit(Vector(0.1, 0.2, 1.0)), Vector(0, 0, 1)));
            const CoordinateSystemTrafo witnessToLab(
                    Vector(-0.4, 0.3, 2.5),
                    getQuaternion(unit(Vector(-0.3, 0.1, 1.0)), Vector(0, 0, 1)));
            const CoordinateSystemTrafo toSolve(
                    Vector(2.0e-3, 1.0e-3, -4.0e-3),
                    getQuaternion(unit(Vector(0.05, -0.1, 1.0)), Vector(0, 0, 1)));
            std::vector<std::unique_ptr<Particles>> containers;
            for (std::size_t c = 0; c < 3; ++c) {
                containers.push_back(
                        std::make_unique<Particles>(
                                domain.mesh(), domain.layout(), false,
                                Particles::LayoutType::Spatial, 0.0, ippl::BC::NO));
                containers.back()->setToLabTrafo(c == 0 ? sourceToLab : witnessToLab);
            }
            const auto labOfSolve = [&](const Vector& solve) {
                return sourceToLab.transformTo(toSolve.transformFrom(solve));
            };
            const auto solveOfLab = [&](const Vector& lab) {
                return toSolve.transformTo(sourceToLab.transformFrom(lab));
            };
            addParticlesAt(
                    *containers[0], {labOfSolve(Vector(-1.0e-3, -2.0e-3, -3.0e-3)),
                                     labOfSolve(Vector(1.0e-3, 2.0e-3, 3.0e-3))});
            // Inside the region: one beyond the source in every axis, one near it. Outside: one
            // far away. The inactive container holds a particle inside the region.
            const Vector centre    = labOfSolve(Vector(0.0));
            const OrientedBox box  = rotatedBox(centre, Vector(0.05, 0.04, 0.2));
            const Vector beyond    = labOfSolve(Vector(-8.0e-3, 9.0e-3, 0.05));
            const Vector near      = labOfSolve(Vector(5.0e-4, -5.0e-4, 1.0e-3));
            const Vector outside   = labOfSolve(Vector(0.3, 0.0, 0.0));
            const Vector notActive = labOfSolve(Vector(0.0, -0.02, -0.1));
            addParticlesAt(*containers[1], {beyond, near, outside});
            addParticlesAt(*containers[2], {notActive});

            std::vector<Particles*> pointers;
            for (const auto& container : containers) {
                pointers.push_back(container.get());
            }
            CartesianDomainUpdater updater(config, pointers);
            const ParticleFrame solveFrame(ParticleFrame::Kind::SpaceChargeSolve, toSolve);
            const std::array<std::uint8_t, 3> activity{1, 1, 0};
            const auto boundsFor = [&](std::optional<SelfFieldRequest> request) {
                SpaceChargeStepState step;
                step.solveFrame = solveFrame;
                step.request    = std::move(request);
                const SpaceChargeSolveContext context(activity, step);
                const Particles::FrameScope scope(*containers[0], solveFrame);
                EXPECT_FALSE(updater.updateForSolve(
                        DomainCoordinateFrame::Beam, context, {}, nullptr, storage, *poisson));
                return CartesianBounds{storage.lower(), storage.upper()};
            };
            const auto expectBounds = [](const CartesianBounds& bounds,
                                         const std::vector<Vector>& points) {
                for (unsigned d = 0; d < 3; ++d) {
                    double lowest = points.front()[d], highest = points.front()[d];
                    for (const Vector& point : points) {
                        lowest  = std::min(lowest, point[d]);
                        highest = std::max(highest, point[d]);
                    }
                    EXPECT_NEAR(bounds.lower[d], lowest, 1.0e-12) << d;
                    EXPECT_NEAR(bounds.upper[d], highest, 1.0e-12) << d;
                }
            };
            const std::vector<Vector> source{
                    Vector(-1.0e-3, -2.0e-3, -3.0e-3), Vector(1.0e-3, 2.0e-3, 3.0e-3)};

            SelfFieldRequest request;
            request.witnesses     = {1, 2};
            request.witnessRegion = box;
            expectBounds(boundsFor(request), {source[0], source[1], solveOfLab(beyond)});

            // Without a region every particle of an active witness container counts.
            request.witnessRegion.reset();
            expectBounds(
                    boundsFor(request),
                    {source[0], source[1], solveOfLab(beyond), solveOfLab(outside)});

            // Without witnesses, or without a request, only the source counts.
            request.witnesses.clear();
            expectBounds(boundsFor(request), source);
            expectBounds(boundsFor(std::nullopt), source);
            for (const auto& container : containers) {
                EXPECT_TRUE(container->frame().isReference());
            }
        }

        TEST_F(WitnessFieldsTest, RejectsWitnessRequestsTheSolveCannotServe) {
            GaussianBunch source;
            source.sigma  = Vector(1.0e-3);
            source.charge = -1.0e-12;
            source.gamma  = 2.0;
            Run run(binnedConfig({8, 8, 8}), source, 64, 1);

            const auto expectRejected = [&](const SelfFieldRequest& request) {
                EXPECT_THROW((void)run.solve({}, request), OpalException);
                for (const auto& container : run.containers) {
                    EXPECT_TRUE(container->frame().isReference());
                }
            };
            SelfFieldRequest request;
            request.witnesses = {0};
            expectRejected(request);
            request.witnesses = {2};
            expectRejected(request);

            request.witnesses     = {1};
            request.witnessRegion = rotatedBox(Vector(0.0), Vector(0.1));
            request.witnessRegion->axes[2] *= 1.01;
            expectRejected(request);
            request.witnessRegion          = rotatedBox(Vector(0.0), Vector(0.1));
            request.witnessRegion->half[1] = -0.1;
            expectRejected(request);
            request.witnessRegion = rotatedBox(Vector(0.0), Vector(0.1));
            EXPECT_EQ(run.solve({}, request).backendSolves, 1u);

            // P3M would hand the witnesses only the mesh part of the field.
            auto p3m          = binnedConfig({8, 8, 8});
            p3m.backend       = PoissonSolverType::P3M;
            p3m.greenFunction = GreenFunctionType::Standard;
            p3m.p3mCutoff     = 1.0e-3;
            p3m.binning.reset();
            Run withP3M(p3m, source, 64, 1);
            EXPECT_THROW((void)withP3M.solve({}, request), OpalException);
            request.witnesses.clear();
            EXPECT_EQ(withP3M.solve({}, request).backendSolves, 1u);
        }

    }  // namespace
}  // namespace opalx::spacecharge
