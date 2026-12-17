/**
 * @file TestMirrorSourcePass.cpp
 * @brief Tests of the mirror source a SelfFieldRequest adds to a CartesianPIC3D solve.
 *
 * Covers:
 * - The analytic reference: the one-dimensional integral for the field of a Gaussian charge
 *   matches the closed form of a spherical Gaussian, the Coulomb field far away, the field of a
 *   long thin bunch near its axis, and the parities of the field.
 * - The mirror field at the source particles, taken as the difference of a solve with and one
 *   without the request, against the analytic field of the source's Gaussian mirrored about the
 *   plane, with the same charge and reversed longitudinal velocity. The plane is given in the
 *   lab, and the reference frame and the solve frame are rotated and translated.
 * - Requests the solve rejects (an active Dirichlet plane, an unbinned solve, a backend without
 *   shifted Green functions, a charge sign other than +1 or -1), and a source that does not
 *   receive: its E and B stay zero while the backend solves still run.
 * - A request with a snapshot label hands the source's charge density before the Poisson solve
 *   to the data sink, and costs no copy of it if the sink writes no snapshot.
 * - DISABLED_AccuracyScan, run by hand, prints a table of the mirror and direct field errors
 *   over the plane distance and the mesh for the bunch of the colliding-beam experiment, the
 *   mirror error also relative to the bunch's own field:
 *   TestMirrorSourcePass --gtest_also_run_disabled_tests --gtest_filter=*AccuracyScan*
 *
 * Every test runs on one rank with the OPEN backend, the INTEGRATED Green function and one
 * energy bin, unless it states otherwise. Bunches are quasi-random (Halton) Gaussian samples.
 */

#include <gtest/gtest.h>

#include "../TemporaryDirectory.h"
#include "GaussianBunchReference.h"

#include "AbstractObjects/OpalData.h"
#include "Algorithms/Quaternion.hpp"
#include "PartBunch/BunchStateHandler.h"
#include "Physics/Physics.h"
#include "SpaceCharge/CartesianPIC3D/CartesianPIC3DAlgorithm.h"
#include "SpaceCharge/SelfFieldRequest.h"
#include "Structure/DataSink.h"
#include "Utilities/OpalException.h"
#include "Utilities/Options.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <utility>

namespace opalx::spacecharge {
    namespace {

        using namespace opalx::test;
        using Particles = ParticleContainer<double, 3>;

        /// Closed form of the field of a spherical Gaussian charge.
        Vector sphericalGaussianField(const Vector& offset, double sigma, double charge) {
            const double radius = std::sqrt(offset.dot(offset));
            const double u      = radius / (std::sqrt(2.0) * sigma);
            const double enclosed =
                    std::erf(u) - 2.0 * u * std::exp(-u * u) / std::sqrt(Physics::pi);
            return offset
                   * (charge * enclosed
                      / (4.0 * Physics::pi * Physics::epsilon_0 * radius * radius * radius));
        }

        /// Deep copies counted by countDeepCopy() while it is the Kokkos deep-copy callback.
        std::size_t deepCopies = 0;
        void countDeepCopy(
                Kokkos::Tools::SpaceHandle, const char*, const void*, Kokkos::Tools::SpaceHandle,
                const char*, const void*, std::uint64_t) {
            ++deepCopies;
        }

        /// Measurement of one mirror solve; errors against the analytic Gaussian fields.
        struct MirrorMeasurement {
            FieldError mirror;
            FieldError direct;
            double largestAspect     = 0.0;  ///< max(gamma hz / hx, gamma hz / hy) of the mesh.
            double restFrameShift    = 0.0;  ///< 2 gamma (zCenter - planeZ) [m].
            std::size_t directSolves = 0;
            std::size_t mirrorSolves = 0;
        };

        class MirrorSourcePassTest : public ::testing::Test {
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
                        "opalx-mirror-source-pass", ippl::Comm->getCommunicator());
                opal->storeInputFn((directory / "mirror_source_pass.opal").string());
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
                result.grid.decomposition           = {false, false, false};
                result.binning                      = BinningConfig{};
                result.binning->maximumBins         = 1;
                result.binning->adaptive            = false;
                result.binning->tablePrintFrequency = 0;
                return result;
            }

            static SelfFieldRequest mirrorRequest(const Vector& pointLab) {
                SelfFieldRequest request;
                request.mirror = MirrorSource{.pointLab = pointLab, .chargeSign = 1};
                return request;
            }

            /// One primary container sampled from a Gaussian and a CartesianPIC3D algorithm.
            struct Run {
                CartesianDomain<double, 3> domain;
                std::shared_ptr<BunchStateHandler> state = std::make_shared<BunchStateHandler>();
                Particles particles;
                DataSink sink;
                std::unique_ptr<CartesianPIC3DAlgorithm> algorithm;
                std::array<std::uint8_t, 1> activity{1};

                /**
                 * @param toLab Reference frame to the lab.
                 * @param toSolve Reference frame to the solve frame; @p bunch is given in the
                 *        solve frame.
                 * @param sinkOptions Options of the data sink; it writes no H5 phase space.
                 */
                Run(const CartesianPIC3DConfig& config, const GaussianBunch& bunch,
                    std::size_t count, const CoordinateSystemTrafo& toLab = {},
                    const CoordinateSystemTrafo& toSolve = {},
                    const DataSinkOptions& sinkOptions   = {})
                    : domain(makeCartesianDomainConfig(config)),
                      particles(domain.mesh(), domain.layout()),
                      sink(sinkOptions, {}, 1, OpalData::getInstance()->getInputBasename(),
                           OpalData::getInstance()->getInputFn()) {
                    particles.setBunchStateHandler(state);
                    particles.createParticles(count);
                    particles.setQ(bunch.charge / static_cast<double>(count));
                    particles.setM(Physics::m_e);
                    particles.setToLabTrafo(toLab);
                    sampleGaussian(particles.R.getView(), particles.P.getView(), count, bunch);
                    const CoordinateSystemTrafo fromSolve = toSolve.inverted();
                    fromSolve.transformBunchTo(particles.R.getView(), count);
                    fromSolve.rotateBunchTo(particles.P.getView(), count);
                    Kokkos::deep_copy(particles.dt.getView(), 1.0e-12);
                    const std::array containers{&particles};
                    algorithm = std::make_unique<CartesianPIC3DAlgorithm>(
                            config, containers,
                            std::make_unique<CartesianPIC3DFieldStorage<double, 3>>(domain), &sink,
                            state);
                }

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

            /**
             * @brief Mirror field of @p source about the solve-frame plane z = @p planeZ, as the
             * difference of a solve with and one without the request, and the direct field.
             *
             * Both solves start from the same positions and momenta, so their direct parts are
             * the same and the difference holds the mirror field and the roundoff of the sum.
             * @p pointOffset moves the lab point of the plane within the plane. The mesh aspect
             * and the shift are read from the mesh after the solve and hold for identity frames.
             */
            static MirrorMeasurement measureMirror(
                    const CartesianPIC3DConfig& config, const GaussianBunch& source,
                    std::size_t count, double planeZ, const CoordinateSystemTrafo& toLab = {},
                    const CoordinateSystemTrafo& toSolve = {},
                    const Vector& pointOffset            = Vector(0.0)) {
                Run run(config, source, count, toLab, toSolve);
                const ParticleFrame frame(ParticleFrame::Kind::SpaceChargeSolve, toSolve);
                const VectorView initialR = copyOf(run.particles.R.getView(), count);
                const VectorView initialP = copyOf(run.particles.P.getView(), count);

                MirrorMeasurement result;
                result.directSolves      = run.solve(frame, std::nullopt).backendSolves;
                const VectorView finalR  = copyOf(run.particles.R.getView(), count);
                const VectorView directE = copyOf(run.particles.E.getView(), count);
                const VectorView directB = copyOf(run.particles.B.getView(), count);

                Kokkos::deep_copy(
                        Kokkos::subview(
                                run.particles.R.getView(), std::make_pair(std::size_t{0}, count)),
                        initialR);
                Kokkos::deep_copy(
                        Kokkos::subview(
                                run.particles.P.getView(), std::make_pair(std::size_t{0}, count)),
                        initialP);
                const Vector pointSolve(pointOffset[0], pointOffset[1], planeZ);
                const Vector pointLab = toLab.transformTo(toSolve.transformFrom(pointSolve));
                result.mirrorSolves   = run.solve(frame, mirrorRequest(pointLab)).backendSolves;
                const auto& mesh      = run.domain.mesh();
                const auto spacing    = mesh.getMeshSpacing();
                const double nz       = static_cast<double>(run.domain.layoutExtents()[2]);
                const double zCenter  = mesh.getOrigin()[2] + 0.5 * nz * spacing[2];
                result.restFrameShift = 2.0 * source.gamma * (zCenter - planeZ);
                result.largestAspect = source.gamma * spacing[2] / std::min(spacing[0], spacing[1]);

                const VectorView mirrorE("mirrorE", count), mirrorB("mirrorB", count);
                subtract(copyOf(run.particles.E.getView(), count), directE, mirrorE);
                subtract(copyOf(run.particles.B.getView(), count), directB, mirrorB);
                // Particles return in their reference frame; compare in the solve frame.
                toSolve.transformBunchTo(finalR, count);
                for (VectorView field : {directE, directB, mirrorE, mirrorB}) {
                    toSolve.rotateBunchTo(field, count);
                }
                result.direct = compareWithGaussian(finalR, directE, directB, source);
                result.mirror =
                        compareWithGaussian(finalR, mirrorE, mirrorB, mirrored(source, planeZ));
                return result;
            }

            /// The bunch of the colliding-beam experiment: 1.25e10 electrons at gamma 480.45.
            static GaussianBunch experimentBunch() {
                return {.centre = Vector(0.0),
                        .sigma  = Vector(1.944e-6, 1.944e-6, 0.6e-3),
                        .charge = -1.25e10 * Physics::q_e,
                        .gamma  = 480.45};
            }

            opalx::test::TemporaryDirectory outputDirectory_m;
            std::string savedInput_m;
        };

        TEST_F(MirrorSourcePassTest, GaussianReferenceMatchesClosedFormsAndSymmetry) {
            const double charge           = 1.0e-12;
            const double coulomb          = charge / (4.0 * Physics::pi * Physics::epsilon_0);
            const auto relativeDifference = [](const Vector& actual, const Vector& expected) {
                const Vector difference = actual - expected;
                return std::sqrt(difference.dot(difference) / expected.dot(expected));
            };

            // Spherical Gaussian: the closed form, inside, at and outside the core.
            const double sigma = 1.0e-3;
            for (const double scale : {0.05, 0.7, 1.0, 2.5, 8.0}) {
                const Vector offset = scale * sigma * Vector(0.3, -0.5, 0.81);
                EXPECT_LT(
                        relativeDifference(
                                gaussianRestField(offset, Vector(sigma), charge),
                                sphericalGaussianField(offset, sigma, charge)),
                        1.0e-11)
                        << "scale " << scale;
            }

            // Far from a triaxial Gaussian the field is Coulomb's, up to (sigma / r)^2.
            const Vector triaxial(1.0e-4, 3.0e-4, 2.0e-3);
            const Vector far(0.2, -0.1, 0.5);
            const double r = std::sqrt(far.dot(far));
            EXPECT_LT(
                    relativeDifference(
                            gaussianRestField(far, triaxial, charge),
                            (coulomb / (r * r * r)) * far),
                    1.0e-4);

            // Near the axis of a long thin bunch the transverse field is that of a line charge
            // lambda(z) with a Gaussian profile, lambda / (2 pi eps0 r) (1 - exp(-r^2 / 2 s^2)).
            const Vector thin(2.0e-6, 2.0e-6, 0.3);
            for (const double z : {0.0, 0.1, 0.4}) {
                const Vector near(3.0e-6, -1.0e-6, z);
                const double radius2 = near[0] * near[0] + near[1] * near[1];
                const double lambda  = charge * std::exp(-0.5 * z * z / (thin[2] * thin[2]))
                                      / (std::sqrt(2.0 * Physics::pi) * thin[2]);
                const double radial = lambda / (2.0 * Physics::pi * Physics::epsilon_0 * radius2)
                                      * (1.0 - std::exp(-0.5 * radius2 / (thin[0] * thin[0])));
                const Vector field = gaussianRestField(near, thin, charge);
                EXPECT_NEAR(field[0], radial * near[0], 1.0e-6 * std::abs(radial * near[0]));
                EXPECT_NEAR(field[1], radial * near[1], 1.0e-6 * std::abs(radial * near[1]));
            }

            // Parities: each component is odd in its own coordinate and even in the others.
            const Vector point(4.0e-5, -2.0e-4, 1.5e-3);
            const Vector reference = gaussianRestField(point, triaxial, charge);
            for (unsigned flip = 0; flip < 3; ++flip) {
                Vector reflected   = point;
                reflected[flip]    = -reflected[flip];
                const Vector field = gaussianRestField(reflected, triaxial, charge);
                for (unsigned d = 0; d < 3; ++d) {
                    const double expected = d == flip ? -reference[d] : reference[d];
                    EXPECT_NEAR(field[d], expected, 1.0e-13 * std::abs(reference[d]));
                }
            }

            // The quadrature has converged: halving the step changes nothing that matters.
            const Vector experimentRest(1.944e-6, 1.944e-6, 480.45 * 0.6e-3);
            for (const Vector& offset :
                 {Vector(1.0e-6, -2.0e-6, 0.1), Vector(5.0e-6, 0.0, 9.6),
                  Vector(0.0, 1.0e-7, 0.0)}) {
                const Vector coarse = gaussianRestField(offset, experimentRest, charge);
                const Vector fine   = gaussianRestField(offset, experimentRest, charge, 0.025);
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_NEAR(coarse[d], fine[d], 1.0e-12 * std::sqrt(fine.dot(fine)));
                }
            }
        }

        TEST_F(MirrorSourcePassTest, MirrorFieldMatchesMirroredGaussian) {
            // A moderately boosted bunch in rotated and translated reference and solve frames;
            // the lab point of the plane lies off the axis.
            GaussianBunch source;
            source.sigma  = Vector(2.0e-4, 1.5e-4, 1.0e-3);
            source.charge = -1.0e-10;
            source.gamma  = 5.0;
            const CoordinateSystemTrafo toLab(
                    Vector(0.4, -0.3, 2.0),
                    getQuaternion(Vector(0.3, -0.2, 1.0), Vector(0.0, 0.0, 1.0)));
            const CoordinateSystemTrafo toSolve(
                    Vector(1.0e-3, -2.0e-3, 5.0e-3),
                    getQuaternion(Vector(-0.1, 0.25, 1.0), Vector(0.0, 0.0, 1.0)));
            const auto moderate = measureMirror(
                    binnedConfig({32, 32, 32}), source, 20000, 0.5e-3, toLab, toSolve,
                    Vector(0.05, -0.02, 0.0));
            // The bunch of the experiment, gamma hz / hx near 7.5e4, 0.3 mm from the plane.
            const auto experiment =
                    measureMirror(binnedConfig({32, 32, 64}), experimentBunch(), 20000, 0.3e-3);

            for (const auto& measured : {moderate, experiment}) {
                EXPECT_EQ(measured.directSolves, 1u);
                EXPECT_EQ(measured.mirrorSolves, 2u);
                EXPECT_EQ(measured.mirror.nonFinite, 0u);
                EXPECT_EQ(measured.direct.nonFinite, 0u);
            }
            // About twice the errors measured on 2026-12-17 (see the kit RESULTS.md).
            constexpr double moderateTolerance   = 0.05;
            constexpr double experimentTolerance = 0.065;
            EXPECT_LT(moderate.mirror.electric, moderateTolerance);
            EXPECT_LT(moderate.mirror.magnetic, moderateTolerance);
            EXPECT_LT(moderate.direct.electric, moderateTolerance);
            EXPECT_LT(experiment.mirror.electric, experimentTolerance);
            EXPECT_LT(experiment.mirror.magnetic, experimentTolerance);
            EXPECT_LT(experiment.direct.electric, experimentTolerance);
            std::printf(
                    "moderate: mirror E %.3e B %.3e direct E %.3e B %.3e\n"
                    "experiment: mirror E %.3e B %.3e direct E %.3e B %.3e\n",
                    moderate.mirror.electric, moderate.mirror.magnetic, moderate.direct.electric,
                    moderate.direct.magnetic, experiment.mirror.electric,
                    experiment.mirror.magnetic, experiment.direct.electric,
                    experiment.direct.magnetic);
        }

        TEST_F(MirrorSourcePassTest, RejectsMirrorsTheSolveCannotAdd) {
            GaussianBunch source;
            source.sigma       = Vector(1.0e-3);
            source.charge      = -1.0e-12;
            source.gamma       = 2.0;
            const auto request = mirrorRequest(Vector(0.0, 0.0, 2.0e-3));

            auto plane           = binnedConfig({8, 8, 8});
            plane.dirichletPlane = {
                    .kind = DirichletPlaneType::ShiftedGreen, .planeZ = -0.01, .maximumSteps = 2};
            Run withPlane(plane, source, 64);
            EXPECT_THROW((void)withPlane.solve({}, request, 1), OpalException);
            EXPECT_TRUE(withPlane.particles.frame().isReference());
            // Once ZEROFACE_MAXSTEPS has passed, the plane no longer blocks a mirror.
            EXPECT_EQ(withPlane.solve({}, request, 2).backendSolves, 2u);

            auto unbinned = binnedConfig({8, 8, 8});
            unbinned.binning.reset();
            Run withoutBins(unbinned, source, 64);
            EXPECT_THROW((void)withoutBins.solve({}, request), OpalException);

            auto periodic    = binnedConfig({8, 8, 8});
            periodic.backend = PoissonSolverType::PeriodicFFT;
            periodic.boundaryConditions.fill(FieldBoundaryCondition::Periodic);
            Run withoutShift(periodic, source, 64);
            EXPECT_THROW((void)withoutShift.solve({}, request), OpalException);
            EXPECT_EQ(withoutShift.solve({}, std::nullopt).backendSolves, 1u);

            // The mirror carries the charge of the source or its opposite, nothing else.
            Run signs(binnedConfig({8, 8, 8}), source, 64);
            for (const int sign : {0, 2, -3}) {
                auto badSign               = request;
                badSign.mirror->chargeSign = sign;
                EXPECT_THROW((void)signs.solve({}, badSign), OpalException) << sign;
                EXPECT_TRUE(signs.particles.frame().isReference());
            }
            auto opposite               = request;
            opposite.mirror->chargeSign = -1;
            EXPECT_EQ(signs.solve({}, opposite).backendSolves, 2u);
        }

        TEST_F(MirrorSourcePassTest, SourceThatDoesNotReceiveKeepsZeroFields) {
            GaussianBunch source;
            source.sigma  = Vector(1.0e-3);
            source.charge = -1.0e-12;
            source.gamma  = 2.0;
            for (const bool withMirror : {false, true}) {
                SCOPED_TRACE(withMirror);
                for (const bool binned : {false, true}) {
                    if (withMirror && !binned) continue;
                    SCOPED_TRACE(binned);
                    auto config = binnedConfig({8, 8, 8});
                    if (!binned) config.binning.reset();
                    Run run(config, source, 256);
                    SelfFieldRequest request;
                    if (withMirror) request = mirrorRequest(Vector(0.0, 0.0, 2.0e-3));
                    request.sourceReceives = false;
                    // Fields left from an earlier step must not survive.
                    Kokkos::deep_copy(run.particles.E.getView(), Vector(3.0));
                    Kokkos::deep_copy(run.particles.B.getView(), Vector(5.0));
                    EXPECT_EQ(run.solve({}, request).backendSolves, withMirror ? 2u : 1u);
                    const auto electric = Kokkos::create_mirror_view_and_copy(
                            Kokkos::HostSpace(), run.particles.E.getView());
                    const auto magnetic = Kokkos::create_mirror_view_and_copy(
                            Kokkos::HostSpace(), run.particles.B.getView());
                    for (std::size_t i = 0; i < run.particles.getLocalNum(); ++i) {
                        for (unsigned d = 0; d < 3; ++d) {
                            EXPECT_EQ(electric(i)[d], 0.0);
                            EXPECT_EQ(magnetic(i)[d], 0.0);
                        }
                    }
                }
            }
        }

        // A request with a snapshot label hands the source's charge density, as deposited before
        // the Poisson solve, to a data sink with ASCIIDUMP; without a label nothing is written.
        TEST_F(MirrorSourcePassTest, SnapshotLabelHandsTheSourceDensityToTheSink) {
            GaussianBunch source;
            source.sigma  = Vector(1.0e-3);
            source.charge = -1.0e-12;
            source.gamma  = 2.0;
            Run run(binnedConfig({8, 8, 8}), source, 256, {}, {}, {.asciiDump = true});
            const std::string stem = OpalData::getInstance()->getInputBasename();
            const auto fileOf      = [&stem](int step) {
                return stem + "-RHO_scalar-collwin_vis-00000" + std::to_string(step) + ".dat";
            };

            auto request = mirrorRequest(Vector(0.0, 0.0, 2.0e-3));
            EXPECT_EQ(run.solve({}, request, 3).backendSolves, 2u);
            request.snapshotLabel = "interaction_start";
            EXPECT_EQ(run.solve({}, request, 4).backendSolves, 2u);
            EXPECT_FALSE(std::filesystem::exists(fileOf(3)));
            ASSERT_TRUE(std::filesystem::exists(fileOf(4)));

            std::ifstream in(fileOf(4));
            std::map<std::string, std::string> header;
            double sum       = 0.0;
            std::size_t rows = 0;
            for (std::string line; std::getline(in, line);) {
                if (line.rfind("# ", 0) == 0) {
                    const auto equals = line.find('=');
                    if (equals != std::string::npos)
                        header[line.substr(2, equals - 2)] = line.substr(equals + 1);
                    continue;
                }
                std::istringstream row(line);
                int i = 0, j = 0, k = 0;
                double x = 0, y = 0, z = 0, rho = 0;
                row >> i >> j >> k >> x >> y >> z >> rho;
                sum += rho;
                ++rows;
            }
            EXPECT_EQ(rows, 8u * 8u * 8u);
            EXPECT_EQ(header["snapshot_kind"], "interaction_start");
            EXPECT_EQ(header["global_step"], "4");
            EXPECT_EQ(header["coordinate_frame"], "reference");
            EXPECT_EQ(header["particle_total_num"], "256");
            EXPECT_EQ(header["particle_total_charge"], "-1e-12");
            EXPECT_EQ(header["interaction_point_local_z"], "0.002");
            EXPECT_EQ(header["field_stage"], "normalized_primary_rho_before_solve");
            EXPECT_EQ(header.count("interaction_point_s"), 0u);

            // Before the solve rho is (1/epsilon_0) Q / (gamma h^3) summed over the cells: the
            // whole charge of the one bin, which the potential the solve leaves would not give.
            const auto& spacing = run.domain.spacing();
            std::istringstream hText(header["mesh_spacing"]);
            std::string open, comma;
            double hx = 0, hy = 0, hz = 0;
            hText >> open >> hx >> comma >> hy >> comma >> hz;
            EXPECT_NEAR(hx, spacing[0], 1e-11 * spacing[0]);
            const double charge = sum * hx * hy * hz * source.gamma * Physics::epsilon_0;
            EXPECT_NEAR(charge, source.charge, 1e-9 * std::abs(source.charge));
        }

        // A sink that writes no snapshot (neither HDF5 nor ASCIIDUMP) costs a labelled request no
        // copy of the charge density: the solve makes as many deep copies as one without the
        // label. A sink with ASCIIDUMP makes the solve copy it.
        TEST_F(MirrorSourcePassTest, NoDensityCopyForASinkThatWritesNone) {
            GaussianBunch source;
            source.sigma           = Vector(1.0e-3);
            source.charge          = -1.0e-12;
            source.gamma           = 2.0;
            auto labelled          = mirrorRequest(Vector(0.0, 0.0, 2.0e-3));
            labelled.snapshotLabel = "interaction_start";
            const auto unlabelled  = mirrorRequest(Vector(0.0, 0.0, 2.0e-3));
            const std::string stem = OpalData::getInstance()->getInputBasename();

            Kokkos::Tools::Experimental::set_begin_deep_copy_callback(countDeepCopy);
            Run quiet(binnedConfig({8, 8, 8}), source, 256);
            (void)quiet.solve({}, unlabelled, 0);
            deepCopies = 0;
            (void)quiet.solve({}, unlabelled, 1);
            const std::size_t withoutLabel = deepCopies;
            deepCopies                     = 0;
            (void)quiet.solve({}, labelled, 2);
            const std::size_t quietLabel = deepCopies;

            Run writing(binnedConfig({8, 8, 8}), source, 256, {}, {}, {.asciiDump = true});
            (void)writing.solve({}, unlabelled, 0);
            deepCopies = 0;
            (void)writing.solve({}, labelled, 3);
            const std::size_t writingLabel = deepCopies;
            Kokkos::Tools::Experimental::set_begin_deep_copy_callback(nullptr);

            EXPECT_GT(withoutLabel, 0u);
            EXPECT_EQ(quietLabel, withoutLabel);
            EXPECT_GT(writingLabel, withoutLabel);
            EXPECT_FALSE(std::filesystem::exists(stem + "-RHO_scalar-collwin_vis-000002.dat"));
            EXPECT_TRUE(std::filesystem::exists(stem + "-RHO_scalar-collwin_vis-000003.dat"));
        }

        TEST_F(MirrorSourcePassTest, DISABLED_AccuracyScan) {
            struct Case {
                std::array<std::size_t, 3> mesh;
                std::size_t particles;
            };
            const GaussianBunch source = experimentBunch();
            std::printf(
                    "| mesh | particles | distance [mm] | mirror E | mirror B | direct E | "
                    "direct B | max gamma hz/hx | rest shift [m] | non-finite | mirror E_perp | "
                    "mirror E_z | mirror E error / direct E |\n"
                    "|---|---|---|---|---|---|---|---|---|---|---|---|---|\n");
            for (const Case& scan :
                 {Case{{32, 32, 64}, 100000}, Case{{64, 64, 128}, 100000},
                  Case{{64, 64, 128}, 400000}}) {
                for (const double distance : {0.0, 0.3e-3, 1.0e-3, 3.0e-3, 10.0e-3}) {
                    const auto measured = measureMirror(
                            binnedConfig(scan.mesh), source, scan.particles, distance);
                    // The mirror error on the scale of the bunch's own field: far from the
                    // plane the mirror field is small, so its relative error says little.
                    const double errorOnDirectScale =
                            measured.mirror.electricError / measured.direct.electricNorm;
                    std::printf(
                            "| %zux%zux%zu | %zu | %.1f | %.3e | %.3e | %.3e | %.3e | %.3e | "
                            "%.4e | %zu | %.3e | %.3e | %.3e |\n",
                            scan.mesh[0], scan.mesh[1], scan.mesh[2], scan.particles,
                            1.0e3 * distance, measured.mirror.electric, measured.mirror.magnetic,
                            measured.direct.electric, measured.direct.magnetic,
                            measured.largestAspect, measured.restFrameShift,
                            measured.mirror.nonFinite + measured.direct.nonFinite,
                            measured.mirror.transverseE, measured.mirror.longitudinalE,
                            errorOnDirectScale);
                    std::fflush(stdout);
                }
            }
        }

    }  // namespace
}  // namespace opalx::spacecharge
