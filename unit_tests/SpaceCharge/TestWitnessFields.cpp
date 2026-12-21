/**
 * @file TestWitnessFields.cpp
 * @brief Tests of the witness containers a SelfFieldRequest adds to a CartesianPIC3D solve.
 *
 * Covers:
 * - The beam-frame mesh covers the source and the active witness particles inside the witness
 *   region, taken into the solve frame, and nothing else.
 * - Requests the solve rejects: a witness index that names the source or no container, a P3M
 *   backend, a witness region whose axes are not orthonormal or whose half extents are negative.
 * - The field a witness container receives, in its own rotated and translated reference frame,
 *   against the analytic field of the source's Gaussian plus that of its mirror, on and off the
 *   axis, in front of and behind the source, and beyond it, where the mesh must grow.
 * - Zero field for a witness outside the region and for one born after the solve outside the
 *   mesh; an inactive witness container keeps its fields, an empty one is no problem; a source
 *   that does not receive leaves the witness fields unchanged.
 *
 * Every test is independent of the number of ranks: rank 0 creates all particles. The witness
 * fields of WitnessFieldMatchesDirectAndMirrorGaussians are printed with full precision; to
 * compare rank counts, run it by hand, e.g.
 *   mpirun -n 4 TestWitnessFields --gtest_filter=*Gaussians*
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
#include <cstdio>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace opalx::spacecharge {
    namespace {

        using namespace opalx::test;
        using Particles = ParticleContainer<double, 3>;

        /// Rank 0 adds @p labPositions to @p particles, written in their reference frame, and
        /// tags them in dt with @p firstTag, @p firstTag + 1, ...; the other ranks add none.
        /// Collective.
        void addParticlesAt(
                Particles& particles, const std::vector<Vector>& labPositions,
                std::size_t firstTag = 0) {
            const std::size_t count = ippl::Comm->rank() == 0 ? labPositions.size() : 0;
            const std::size_t first = particles.getLocalNum();
            particles.createParticles(count);
            auto positions =
                    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), particles.R.getView());
            auto tags = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), particles.dt.getView());
            for (std::size_t i = 0; i < count; ++i) {
                positions(first + i) = particles.getToLabTrafo().transformFrom(labPositions[i]);
                tags(first + i)      = static_cast<double>(firstTag + i);
            }
            Kokkos::deep_copy(particles.R.getView(), positions);
            Kokkos::deep_copy(particles.dt.getView(), tags);
        }

        /// Positions, E and B of tagged particles in their reference frame, indexed by tag.
        struct TaggedFields {
            std::vector<Vector> position, electric, magnetic;
        };

        /// R, E and B of the @p count particles tagged by addParticlesAt(), wherever they are,
        /// on every rank. Collective.
        TaggedFields collectTagged(Particles& particles, std::size_t count) {
            const auto r =
                    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), particles.R.getView());
            const auto e =
                    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), particles.E.getView());
            const auto b =
                    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), particles.B.getView());
            const auto tags = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), particles.dt.getView());
            // Each particle lives on one rank; the others add zero, so the sum is exact.
            std::vector<double> values(9 * count, 0.0);
            for (std::size_t i = 0; i < particles.getLocalNum(); ++i) {
                const std::size_t k = static_cast<std::size_t>(tags(i));
                for (unsigned d = 0; d < 3; ++d) {
                    values[9 * k + d]     = r(i)[d];
                    values[9 * k + 3 + d] = e(i)[d];
                    values[9 * k + 6 + d] = b(i)[d];
                }
            }
            ippl::Comm->allreduce(values.data(), values.size(), std::plus<double>());
            TaggedFields result;
            for (std::size_t k = 0; k < count; ++k) {
                const double* v = &values[9 * k];
                result.position.emplace_back(v[0], v[1], v[2]);
                result.electric.emplace_back(v[3], v[4], v[5]);
                result.magnetic.emplace_back(v[6], v[7], v[8]);
            }
            return result;
        }

        /// Sets E and B of every local particle of @p particles to @p electric and @p magnetic.
        void fillFields(Particles& particles, double electric, double magnetic) {
            Kokkos::deep_copy(particles.E.getView(), Vector(electric));
            Kokkos::deep_copy(particles.B.getView(), Vector(magnetic));
        }

        /// A unit vector along @p direction.
        Vector unit(const Vector& direction) {
            return direction / std::sqrt(direction.dot(direction));
        }

        /// Whether the lab point @p lab lies in @p box, by the definition of OrientedBox.
        bool insideBox(const OrientedBox& box, const Vector& lab) {
            for (unsigned k = 0; k < 3; ++k) {
                if (std::abs(Vector(lab - box.centre).dot(box.axes[k])) > box.half[k]) {
                    return false;
                }
            }
            return true;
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

                void gather() { algorithm->gatherOntoWitnesses(activity); }

                void expectReferenceFrames() const {
                    for (const auto& container : containers) {
                        EXPECT_TRUE(container->frame().isReference()) << container->frame().name();
                    }
                }
            };

            /**
             * @brief Witness fields of a small binned solve with a mirror; @p sourceReceives as
             *        in the request.
             */
            static TaggedFields smallWitnessRun(bool sourceReceives) {
                GaussianBunch source;
                source.sigma  = Vector(1.0e-3);
                source.charge = -1.0e-12;
                source.gamma  = 2.0;
                Run run(binnedConfig({16, 16, 16}), source, 512, 1);
                const std::vector<Vector> witnesses{
                        Vector(2.0e-4, -3.0e-4, 1.0e-4), Vector(-1.0e-3, 5.0e-4, -8.0e-4)};
                addParticlesAt(run[1], witnesses);
                SelfFieldRequest request;
                request.mirror         = MirrorSource{.pointLab = Vector(0.0, 0.0, 1.5e-3)};
                request.sourceReceives = sourceReceives;
                request.witnesses      = {1};
                EXPECT_TRUE(run.solve({}, request).witnessFieldsReady);
                run.gather();
                return collectTagged(run[1], witnesses.size());
            }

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

        TEST_F(WitnessFieldsTest, WitnessFieldMatchesDirectAndMirrorGaussians) {
            // The bunch of the mirror test: moderately boosted, in rotated and translated
            // reference and solve frames. The witness container has a reference frame of its
            // own; the region is tilted against the solve frame.
            GaussianBunch source;
            source.sigma  = Vector(2.0e-4, 1.5e-4, 1.0e-3);
            source.charge = -1.0e-10;
            source.gamma  = 5.0;
            const CoordinateSystemTrafo sourceToLab(
                    Vector(0.4, -0.3, 2.0),
                    getQuaternion(unit(Vector(0.3, -0.2, 1.0)), Vector(0.0, 0.0, 1.0)));
            const CoordinateSystemTrafo toSolve(
                    Vector(1.0e-3, -2.0e-3, 5.0e-3),
                    getQuaternion(unit(Vector(-0.1, 0.25, 1.0)), Vector(0.0, 0.0, 1.0)));
            const CoordinateSystemTrafo witnessToLab(
                    Vector(-0.2, 0.5, 1.7),
                    getQuaternion(unit(Vector(0.2, 0.1, 1.0)), Vector(0.0, 0.0, 1.0)));
            const CoordinateSystemTrafo solveToLab = sourceToLab * toSolve.inverted();
            Run run(binnedConfig({32, 32, 32}), source, 20000, 1, sourceToLab, toSolve);
            run[1].setToLabTrafo(witnessToLab);

            // Solve-frame positions: on the axis at the centre and one sigma_z in front and
            // behind; about one and three sigma off the axis; in front beyond the source, which
            // the mesh must then cover; and one outside the region.
            const Vector& s = source.sigma;
            const std::vector<Vector> solvePositions{
                    Vector(0.0, 0.0, 0.0),           Vector(0.0, 0.0, s[2]),
                    Vector(0.0, 0.0, -s[2]),         Vector(s[0], 0.0, 0.5 * s[2]),
                    Vector(0.0, -s[1], -0.5 * s[2]), Vector(3.0 * s[0], 0.0, s[2]),
                    Vector(0.0, 3.0 * s[1], -s[2]),  Vector(-2.0 * s[0], 2.0 * s[1], 0.0),
                    Vector(0.0, 0.0, 5.0 * s[2]),    Vector(0.5, 0.0, 0.0)};
            const std::size_t analytic = solvePositions.size() - 1;
            std::vector<Vector> labPositions;
            for (const Vector& position : solvePositions) {
                labPositions.push_back(solveToLab.transformTo(position));
            }
            addParticlesAt(run[1], labPositions);

            const double planeZ = 0.5e-3;
            SelfFieldRequest request;
            request.mirror = MirrorSource{
                    .pointLab   = solveToLab.transformTo(Vector(0.05, -0.02, planeZ)),
                    .chargeSign = 1};
            request.witnesses = {1};
            request.witnessRegion =
                    rotatedBox(solveToLab.transformTo(Vector(0.0)), Vector(1.0e-2, 1.0e-2, 2.0e-2));
            for (std::size_t k = 0; k < labPositions.size(); ++k) {
                ASSERT_EQ(insideBox(*request.witnessRegion, labPositions[k]), k < analytic) << k;
            }
            const SpaceChargeSolveResult result = run.solve(
                    ParticleFrame(ParticleFrame::Kind::SpaceChargeSolve, toSolve), request);
            EXPECT_TRUE(result.witnessFieldsReady);
            EXPECT_EQ(result.backendSolves, 2u);
            run.gather();
            run.expectReferenceFrames();

            const TaggedFields measured = collectTagged(run[1], solvePositions.size());
            const GaussianBunch image   = mirrored(source, planeZ);
            double errorE = 0.0, normE = 0.0, errorB = 0.0, normB = 0.0, worstE = 0.0;
            for (std::size_t k = 0; k < analytic; ++k) {
                Vector directE, directB, mirrorE, mirrorB;
                gaussianLabField(solvePositions[k], source, directE, directB);
                gaussianLabField(solvePositions[k], image, mirrorE, mirrorB);
                // Solve-frame vectors into the lab, then into the witness reference frame.
                const Vector expectedE =
                        witnessToLab.rotateFrom(solveToLab.rotateTo(Vector(directE + mirrorE)));
                const Vector expectedB =
                        witnessToLab.rotateFrom(solveToLab.rotateTo(Vector(directB + mirrorB)));
                const Vector deltaE = measured.electric[k] - expectedE;
                const Vector deltaB = measured.magnetic[k] - expectedB;
                errorE += deltaE.dot(deltaE);
                normE += expectedE.dot(expectedE);
                errorB += deltaB.dot(deltaB);
                normB += expectedB.dot(expectedB);
                const double relativeE = std::sqrt(deltaE.dot(deltaE) / expectedE.dot(expectedE));
                worstE                 = std::max(worstE, relativeE);
                // Full precision for comparing runs on different numbers of ranks.
                if (ippl::Comm->rank() == 0) {
                    std::printf(
                            "witness %zu: E %.17g %.17g %.17g B %.17g %.17g %.17g | "
                            "relative E error %.3e\n",
                            k, measured.electric[k][0], measured.electric[k][1],
                            measured.electric[k][2], measured.magnetic[k][0],
                            measured.magnetic[k][1], measured.magnetic[k][2], relativeE);
                }
            }
            const double relativeE = std::sqrt(errorE / normE);
            const double relativeB = std::sqrt(errorB / normB);
            if (ippl::Comm->rank() == 0) {
                std::printf(
                        "witness fields: L2 relative error E %.3e B %.3e, largest single E "
                        "%.3e\n",
                        relativeE, relativeB, worstE);
            }
            // About twice the errors measured on 2026-12-17 (E 3.8e-2, B 4.3e-2; see the kit
            // RESULTS.md); they fall to about 1e-2 on a 64^3 mesh with 1.6e5 particles.
            constexpr double tolerance = 0.08;
            EXPECT_LT(relativeE, tolerance);
            EXPECT_LT(relativeB, tolerance);

            // Outside the region: no field, and the mesh did not grow to reach it.
            for (unsigned d = 0; d < 3; ++d) {
                EXPECT_EQ(measured.electric[analytic][d], 0.0);
                EXPECT_EQ(measured.magnetic[analytic][d], 0.0);
            }
            // The witnesses return to their place; the frame changes only round.
            for (std::size_t k = 0; k < solvePositions.size(); ++k) {
                const Vector expected = witnessToLab.transformFrom(labPositions[k]);
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_NEAR(measured.position[k][d], expected[d], 1.0e-12) << k;
                }
            }
        }

        TEST_F(WitnessFieldsTest, WitnessesOutsideTheMeshOrTheRegionGetZero) {
            GaussianBunch source;
            source.sigma  = Vector(1.0e-3);
            source.charge = -1.0e-12;
            source.gamma  = 2.0;
            // Containers: 1 receives, 2 is inactive, 3 is empty.
            Run run(binnedConfig({16, 16, 16}), source, 512, 3);
            const CoordinateSystemTrafo witnessToLab(
                    Vector(0.3, -0.1, 0.8),
                    getQuaternion(unit(Vector(-0.2, 0.1, 1.0)), Vector(0.0, 0.0, 1.0)));
            run[1].setToLabTrafo(witnessToLab);
            run[2].setToLabTrafo(witnessToLab);
            run.activity[2] = 0;
            EXPECT_THROW(run.gather(), OpalException);

            // The source frames are the lab. Inside the region and the mesh; inside the mesh
            // but outside the region, which spans |z| <= 1 mm.
            const double s = 1.0e-3;
            const std::vector<Vector> before{
                    Vector(0.2 * s, -0.3 * s, 0.1 * s), Vector(0.0, 0.0, 2.0 * s)};
            addParticlesAt(run[1], before);
            addParticlesAt(run[2], {Vector(0.1 * s, 0.0, 0.0)});
            SelfFieldRequest request;
            request.mirror        = MirrorSource{.pointLab = Vector(0.0, 0.0, 1.5 * s)};
            request.witnesses     = {1, 2, 3};
            request.witnessRegion = OrientedBox{.half = Vector(5.0 * s, 5.0 * s, 1.0 * s)};
            EXPECT_TRUE(run.solve({}, request).witnessFieldsReady);

            // Born after the solve, inside the region but beyond the mesh, which ends near
            // 3.2 sigma in x.
            addParticlesAt(run[1], {Vector(4.0 * s, 0.0, 0.0)}, before.size());
            const std::size_t count = before.size() + 1;
            for (const std::size_t index : {1, 2}) {
                fillFields(run[index], 3.0, 5.0);
            }
            run.gather();
            run.expectReferenceFrames();

            const TaggedFields fields = collectTagged(run[1], count);
            for (unsigned d = 0; d < 3; ++d) {
                EXPECT_TRUE(std::isfinite(fields.electric[0][d]));
                EXPECT_TRUE(std::isfinite(fields.magnetic[0][d]));
                EXPECT_EQ(fields.electric[1][d], 0.0);
                EXPECT_EQ(fields.magnetic[1][d], 0.0);
                EXPECT_EQ(fields.electric[2][d], 0.0);
                EXPECT_EQ(fields.magnetic[2][d], 0.0);
            }
            EXPECT_GT(fields.electric[0].dot(fields.electric[0]), 0.0);
            EXPECT_GT(fields.magnetic[0].dot(fields.magnetic[0]), 0.0);
            const std::vector<Vector> lab{before[0], before[1], Vector(4.0 * s, 0.0, 0.0)};
            for (std::size_t k = 0; k < count; ++k) {
                const Vector expected = witnessToLab.transformFrom(lab[k]);
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_NEAR(fields.position[k][d], expected[d], 1.0e-12) << k;
                }
            }

            // The inactive container keeps its fields; the empty one stays empty.
            const TaggedFields inactive = collectTagged(run[2], 1);
            for (unsigned d = 0; d < 3; ++d) {
                EXPECT_EQ(inactive.electric[0][d], 3.0);
                EXPECT_EQ(inactive.magnetic[0][d], 5.0);
            }
            EXPECT_EQ(run[3].getTotalNum(), 0u);

            // A solve without witnesses prepares nothing to hand out.
            EXPECT_FALSE(run.solve({}, std::nullopt).witnessFieldsReady);
            EXPECT_THROW(run.gather(), OpalException);
        }

        TEST_F(WitnessFieldsTest, SourceThatDoesNotReceiveLeavesWitnessFieldsAlone) {
            const TaggedFields receives = smallWitnessRun(true);
            const TaggedFields skips    = smallWitnessRun(false);
            // Two solves agree up to the rounding of the deposition (atomic sums in any order on a
            // GPU).
            for (std::size_t k = 0; k < receives.electric.size(); ++k) {
                const double eTolerance =
                        1e-12 * std::sqrt(receives.electric[k].dot(receives.electric[k]));
                const double bTolerance =
                        1e-12 * std::sqrt(receives.magnetic[k].dot(receives.magnetic[k]));
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_NEAR(receives.electric[k][d], skips.electric[k][d], eTolerance);
                    EXPECT_NEAR(receives.magnetic[k][d], skips.magnetic[k][d], bTolerance);
                }
                EXPECT_GT(receives.electric[k].dot(receives.electric[k]), 0.0);
            }
        }

    }  // namespace
}  // namespace opalx::spacecharge
