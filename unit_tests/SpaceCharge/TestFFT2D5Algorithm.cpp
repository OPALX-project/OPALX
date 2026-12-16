#include <gtest/gtest.h>

#include "../TemporaryDirectory.h"
#include "Algorithms/CoordinateSystemTrafo.h"
#include "Algorithms/Quaternion.hpp"
#include "PartBunch/BunchStateHandler.h"
#include "Physics/Physics.h"
#include "SpaceCharge/FFT2D5/FFT2D5Algorithm.h"
#include "Utilities/OpalException.h"
#include "Utilities/Options.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <memory>
#include <vector>

namespace opalx::spacecharge {
    namespace {

        using Vector    = FFT2D5Algorithm::Vector;
        using Vectors   = std::vector<Vector>;
        using Particles = FFT2D5Algorithm::ParticleContainer;
        using Mode      = FFT2D5LongitudinalFieldMode;

        /// E_x at x = 2 m of two unit line charges at x = +-2 m on 0.5 m cells, from CIC weights.
        double twoParticleField() {
            double result = 0.0;
            for (const double tx : {1.75, 2.25})
                for (const double ty : {-0.25, 0.25})
                    for (const double center : {-2.0, 2.0})
                        for (const double sx : {center - 0.25, center + 0.25})
                            for (const double sy : {-0.25, 0.25})
                                result += (SlicePoisson::cellAveragedGreensFunction(
                                                   tx - sx - 0.5, ty - sy, 0.5, 0.5)
                                           - SlicePoisson::cellAveragedGreensFunction(
                                                   tx - sx + 0.5, ty - sy, 0.5, 0.5))
                                          / (16.0 * Physics::epsilon_0);
            return result;
        }

        class FFT2D5AlgorithmTest : public ::testing::Test {
        protected:
            static void SetUpTestSuite() {
                int argc    = 0;
                char** argv = nullptr;
                ippl::initialize(argc, argv);
            }
            static void TearDownTestSuite() { ippl::finalize(); }

            void SetUp() override {
                if (ippl::Comm->size() != 1) GTEST_SKIP() << "TestFFT2D5Parallel covers ranks.";
                path_m = directory_m.create("opalx-fft2d5-algorithm", MPI_COMM_WORLD) / "path.dat";
                writePath({{0, 0, 0}, {0, 0, 6}});
                const ippl::NDIndex<3> domain{4, 4, 4};
                mesh_m   = std::make_unique<Mesh_t<3>>(domain, Vector(0.25), Vector(-0.5));
                layout_m = std::make_unique<FieldLayout_t<3>>(
                        MPI_COMM_WORLD, domain, std::array{false, false, false}, false);
                state_m     = std::make_shared<BunchStateHandler>();
                particles_m = makeContainer(false);
            }

            /// The charge storage mode is read from Options::useQMAttributes at construction.
            std::unique_ptr<Particles> makeContainer(bool perParticleCharge) const {
                const bool previous      = Options::useQMAttributes;
                Options::useQMAttributes = perParticleCharge;
                auto container           = std::make_unique<Particles>(
                        *mesh_m, *layout_m, false, Particles::LayoutType::Spatial, 0.0,
                        ippl::BC::PERIODIC);
                Options::useQMAttributes = previous;
                container->setBunchStateHandler(state_m);
                return container;
            }

            void writePath(const Vectors& points) const {
                std::ofstream file(path_m);
                file << std::setprecision(17) << "s rx ry rz px py pz ex ey ez bx by bz ke t\n";
                for (const auto& p : points)
                    file << "0 " << p[0] << " " << p[1] << " " << p[2]
                         << " 0 0 1 0 0 0 0 0 0 0 0\n";
            }

            FFT2D5Config config(
                    std::array<std::size_t, 3> cells = {12, 12, 12}, double pipe = 6,
                    Mode mode = Mode::Open, bool closed = false) const {
                FFT2D5Config values;
                values.grid.meshSize         = cells;
                values.grid.decomposition    = {false, false, false};
                values.pipeSizeX             = pipe;
                values.pipeSizeY             = pipe;
                values.beamRadius            = 0.5;
                values.closedRing            = closed;
                values.longitudinalFieldMode = mode;
                values.referencePathFile     = path_m.string();
                return values;
            }

            /// Lab positions and momenta stored in the reference frame of @p referenceToLab.
            static void setSource(
                    Particles& particles, const Vectors& lab, const Vectors& momenta,
                    const CoordinateSystemTrafo& referenceToLab = CoordinateSystemTrafo(),
                    double charge = 1.0, const std::vector<bool>& invalid = {}) {
                if (particles.getLocalNum() < lab.size())
                    particles.createParticles(lab.size() - particles.getLocalNum());
                particles.setQ(charge);
                particles.setM(Physics::m_e);
                particles.setToLabTrafo(referenceToLab);
                auto r    = particles.R.getHostMirror();
                auto p    = particles.P.getHostMirror();
                auto mask = particles.InvalidMask.getHostMirror();
                for (std::size_t n = 0; n < lab.size(); ++n) {
                    r(n)    = referenceToLab.transformFrom(lab[n]);
                    p(n)    = referenceToLab.rotateFrom(momenta[n % momenta.size()]);
                    mask(n) = n < invalid.size() && invalid[n];
                }
                Kokkos::deep_copy(particles.R.getView(), r);
                Kokkos::deep_copy(particles.P.getView(), p);
                Kokkos::deep_copy(particles.InvalidMask.getView(), mask);
                Kokkos::deep_copy(particles.dt.getView(), TimeStep);
            }

            SpaceChargeSolveContext context(std::size_t containers = 1) {
                activity_m.assign(containers, 1);
                SpaceChargeStepState step;
                step.timeStep = TimeStep;
                return {activity_m, step};
            }

            static Vectors labFields(const Particles& particles, bool electric) {
                const auto fields = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(),
                        electric ? particles.E.getView() : particles.B.getView());
                Vectors result;
                for (std::size_t n = 0; n < particles.getLocalNum(); ++n)
                    result.push_back(particles.getToLabTrafo().rotateTo(fields(n)));
                return result;
            }

            static double depositedCharge(const FFT2D5Algorithm& solver) {
                const auto rho = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), solver.grid().chargeDensity().getView());
                const auto& h = solver.grid().spacing();
                double sum    = 0.0;
                for (std::size_t i = 1; i + 1 < rho.extent(0); ++i)
                    for (std::size_t j = 1; j + 1 < rho.extent(1); ++j)
                        for (std::size_t k = 1; k + 1 < rho.extent(2); ++k)
                            sum += rho(i, j, k);
                return sum * h[0] * h[1] * h[2];
            }

            static void expectNear(const Vector& actual, const Vector& expected, double tolerance) {
                for (unsigned d = 0; d < 3; ++d)
                    EXPECT_NEAR(actual[d], expected[d], tolerance) << "component " << d;
            }

            static constexpr double TimeStep = 0.5 / 12;
            opalx::test::TemporaryDirectory directory_m;
            std::filesystem::path path_m;
            std::unique_ptr<Mesh_t<3>> mesh_m;
            std::unique_ptr<FieldLayout_t<3>> layout_m;
            std::shared_ptr<BunchStateHandler> state_m;
            std::unique_ptr<Particles> particles_m;
            std::vector<std::uint8_t> activity_m;
        };

        TEST_F(FFT2D5AlgorithmTest, InitializesOnFirstUseAndRejectsInvalidSetups) {
            FFT2D5Algorithm solver(config({8, 9, 10}, 1), std::array{particles_m.get()}, state_m);
            EXPECT_FALSE(solver.initialized());
            EXPECT_THROW((void)solver.grid(), OpalException);
            solver.initialize();
            EXPECT_TRUE(solver.initialized());
            EXPECT_EQ(solver.grid().cells()[2], 10u);
            EXPECT_DOUBLE_EQ(solver.grid().spacing()[0], 0.125);
            EXPECT_DOUBLE_EQ(solver.grid().spacing()[2], 0.6);
            EXPECT_EQ(solver.path().pointCount(), 2u);
            // The path is read on first use: the default design path is written after setup.
            auto missing              = config();
            missing.referencePathFile = path_m.string() + ".missing";
            FFT2D5Algorithm unread(missing, std::array{particles_m.get()}, state_m);
            EXPECT_THROW(unread.initialize(), OpalException);
            EXPECT_FALSE(unread.initialized());
            auto unbatched           = config();
            unbatched.sliceBatchSize = 0;
            EXPECT_THROW(
                    FFT2D5Algorithm(unbatched, std::array{particles_m.get()}, state_m),
                    OpalException);
            setSource(*particles_m, {}, {Vector(0, 0, 1)});
            EXPECT_EQ(solver.solve(context()).backendSolves, 0u);  // no charged slice
            const std::array<std::uint8_t, 2> twoActive{1, 1};
            EXPECT_THROW((void)solver.solve({twoActive, SpaceChargeStepState()}), OpalException);
            SpaceChargeSolveContext noTimeStep(activity_m, SpaceChargeStepState());
            EXPECT_THROW((void)solver.solve(noTimeStep), OpalException);
            state_m->setFixedCartesianDomain({-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0});
            EXPECT_THROW((void)solver.solve(context()), OpalException);
        }

        TEST_F(FFT2D5AlgorithmTest, DepositsChargeTimesTimeStepPerCellVolumeInBothChargeModes) {
            for (const bool perParticle : {false, true}) {
                SCOPED_TRACE(perParticle);
                auto particles = makeContainer(perParticle);
                setSource(*particles, {{0, 0, 3}, {0, 0, 3}}, {Vector(0, 0, 0)}, {}, 2.0);
                if (perParticle) Kokkos::deep_copy(Kokkos::subview(particles->getQView(), 1), 6.0);
                FFT2D5Algorithm solver(config(), std::array{particles.get()}, state_m);
                (void)solver.solve(context());
                const auto rho = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), solver.grid().chargeDensity().getView());
                // Weights 1/8 of q dt / (dt 0.125 m^3) per cell; the closed form is exact.
                const double expected = perParticle ? 8.0 : 4.0;
                for (std::size_t i : {6, 7})
                    for (std::size_t j : {6, 7})
                        for (std::size_t k : {6, 7})
                            EXPECT_DOUBLE_EQ(rho(i, j, k), expected);
                EXPECT_EQ(rho(8, 7, 7), 0.0);
                EXPECT_NEAR(depositedCharge(solver), perParticle ? 8.0 : 4.0, 1e-13);
            }
            setSource(*particles_m, {{0, 0, 3}}, {Vector(0, 0, 0)}, {}, 0.0);
            FFT2D5Algorithm solver(config(), std::array{particles_m.get()}, state_m);
            EXPECT_THROW((void)solver.solve(context()), OpalException);
        }

        TEST_F(FFT2D5AlgorithmTest, TwoParticleForceMagneticFieldAndInvalidParticles) {
            const double field = twoParticleField();
            for (const Mode mode : {Mode::Open, Mode::Cylindrical, Mode::Plates}) {
                for (const double ps : {0.0, 1.0}) {
                    SCOPED_TRACE(::testing::Message() << "mode " << int(mode) << ", ps " << ps);
                    setSource(
                            *particles_m, {{2, 0, 3}, {-2, 0, 3}, {-2, 0, 3}}, {Vector(0, 0, ps)},
                            {}, 1.0, {false, false, true});
                    FFT2D5Algorithm solver(
                            config({12, 12, 12}, 6, mode), std::array{particles_m.get()}, state_m);
                    (void)solver.solve(context());
                    const double beta = ps / std::sqrt(1 + ps * ps);
                    const auto e      = labFields(*particles_m, true),
                               b      = labFields(*particles_m, false);
                    for (int n : {0, 1}) {
                        const double sign = n == 0 ? 1.0 : -1.0;
                        expectNear(e[n], Vector(sign * field, 0, 0), 1e3);
                        expectNear(b[n], Vector(0, sign * beta * field / Physics::c, 0), 1e-4);
                    }
                    expectNear(e[2], Vector(0.0), 0.0);
                    expectNear(b[2], Vector(0.0), 0.0);
                }
            }
        }

        // A single particle feels no transverse self-force at its own position.
        TEST_F(FFT2D5AlgorithmTest, SingleParticleHasNoTransverseSelfForce) {
            setSource(*particles_m, {{0.1, 0, 3}}, {Vector(0, 0, 0)});
            FFT2D5Algorithm solver(config(), std::array{particles_m.get()}, state_m);
            (void)solver.solve(context());
            expectNear(labFields(*particles_m, true)[0], Vector(0.0), 1e3);
        }

        TEST_F(FFT2D5AlgorithmTest, TransverseFieldIsLabFrameAndMagneticForceCancelsBetaSquared) {
            Vectors staticE;
            for (const double ps : {0.0, 0.4, 1.0}) {
                SCOPED_TRACE(ps);
                setSource(*particles_m, {{2, 0, 3}, {-2, 0, 3}}, {Vector(0, 0, ps)});
                FFT2D5Algorithm solver(
                        config({12, 12, 12}, 6, Mode::None), std::array{particles_m.get()},
                        state_m);
                (void)solver.solve(context());
                const auto e = labFields(*particles_m, true), b = labFields(*particles_m, false);
                const double gamma = std::sqrt(1.0 + ps * ps), beta = ps / gamma;
                if (ps == 0.0) staticE = e;
                for (std::size_t n = 0; n < 2; ++n) {
                    for (unsigned d = 0; d < 2; ++d)
                        EXPECT_NEAR(e[n][d], staticE[n][d], 1e-10 * std::abs(staticE[n][0]));
                    EXPECT_NEAR(b[n][0], -beta * e[n][1] / Physics::c, 1e-10);
                    EXPECT_NEAR(b[n][1], beta * e[n][0] / Physics::c, 1e-10);
                    EXPECT_NEAR(
                            e[n][0] - beta * Physics::c * b[n][1], staticE[n][0] / (gamma * gamma),
                            1e-10 * std::abs(staticE[n][0]));
                }
            }
        }

        TEST_F(FFT2D5AlgorithmTest, UniformCylinderMatchesGaussLaw) {
            constexpr double radius = 0.5;
            constexpr int rings = 32, angles = 128, slices = 12;
            Vectors positions;
            for (int k = 0; k < slices; ++k)
                for (int j = 0; j < rings; ++j)
                    for (int i = 0; i < angles; ++i) {
                        const double r   = radius * std::sqrt((j + 0.5) / rings);
                        const double phi = 2 * Physics::pi * (i + 0.5) / angles;
                        positions.emplace_back(
                                r * std::cos(phi), r * std::sin(phi), (k + 0.5) * 0.5);
                    }
            setSource(*particles_m, positions, {Vector(0, 0, 0.4)});
            FFT2D5Algorithm solver(
                    config({128, 128, 12}, 2, Mode::None), std::array{particles_m.get()}, state_m);
            (void)solver.solve(context());
            const auto e = labFields(*particles_m, true), b = labFields(*particles_m, false);
            const double lambda = positions.size() / 6.0;
            const double slope  = lambda / (2 * Physics::pi * Physics::epsilon_0 * radius * radius);
            const double beta   = 0.4 / std::sqrt(1.16);
            double radiusSquared = 0, electricMoment = 0, forceMoment = 0;
            for (std::size_t i = 0; i < positions.size(); ++i) {
                const auto& r   = positions[i];
                const double r2 = r[0] * r[0] + r[1] * r[1];
                if (r[2] < 2 || r[2] > 4 || r2 > 0.16) continue;
                radiusSquared += r2;
                electricMoment += r[0] * e[i][0] + r[1] * e[i][1];
                forceMoment += r[0] * (e[i][0] - beta * Physics::c * b[i][1])
                               + r[1] * (e[i][1] + beta * Physics::c * b[i][0]);
            }
            ASSERT_GT(radiusSquared, 0);
            // 2% allows CIC and finite-ring discretisation at 32 cells per edge radius.
            EXPECT_NEAR(electricMoment / (slope * radiusSquared), 1.0, 0.02);
            EXPECT_NEAR(forceMoment / (slope * radiusSquared / 1.16), 1.0, 0.02);
        }

        /// Replaces the deposited charge density, ghosts included, by @p density(i, j, k).
        template <class Density>
        void fillChargeDensity(FFT2D5Algorithm& solver, Density density) {
            solver.initialize();
            const auto view = solver.grid().chargeDensity().getView();
            auto host       = Kokkos::create_mirror_view(view);
            for (std::size_t i = 0; i < host.extent(0); ++i)
                for (std::size_t j = 0; j < host.extent(1); ++j)
                    for (std::size_t k = 0; k < host.extent(2); ++k)
                        host(i, j, k) = density(i, j, k);
            Kokkos::deep_copy(view, host);
            Kokkos::deep_copy(solver.grid().chargedPlanes(), 1);
        }

        // Analytic density removes particle noise; straight and circular paths, mesh convergence.
        TEST_F(FFT2D5AlgorithmTest, SmoothGaussianSlicesConvergeWithoutParticleNoise) {
            constexpr double sigma = 1e-3, lambda = 1e-9, ps = 0.4;
            constexpr double box = 12 * sigma, centerZ = 0.2, halfPath = 0.1;
            const double beta      = ps / std::sqrt(1 + ps * ps);
            const double fieldUnit = lambda / (4 * Physics::pi * Physics::epsilon_0 * sigma);
            for (const double radius : {0.0, 1.0, 10.0, 100.0}) {
                double previousError = 1;
                Vectors path;
                for (int j = 0, segments = radius == 0 ? 2 : 2000; j <= segments; ++j) {
                    const double s     = -halfPath + 2 * halfPath * j / segments;
                    const double theta = radius == 0 ? 0 : s / radius;
                    path.emplace_back(
                            radius == 0 ? 0 : radius * (std::cos(theta) - 1), 0,
                            centerZ + (radius == 0 ? s : radius * std::sin(theta)));
                }
                writePath(path);
                for (const int cells : {64, 128, 256, 512}) {
                    SCOPED_TRACE(::testing::Message() << "mesh=" << cells << ", R=" << radius);
                    Vectors probes;
                    for (int j = -12; j <= 12; ++j)
                        probes.emplace_back(j * 0.25 * sigma, 0.0, centerZ);
                    setSource(*particles_m, probes, {Vector(0, 0, ps)});
                    FFT2D5Algorithm solver(
                            config({std::size_t(cells), std::size_t(cells), 4}, box, Mode::None),
                            std::array{particles_m.get()}, state_m);
                    const double h = box / cells;
                    fillChargeDensity(solver, [&](std::size_t i, std::size_t j, std::size_t k) {
                        const double x = -box / 2 + (i - 0.5) * h, y = -box / 2 + (j - 0.5) * h;
                        const bool physical = i > 0 && j > 0 && i <= std::size_t(cells)
                                              && j <= std::size_t(cells) && k > 0 && k <= 4;
                        return physical ? lambda / (2 * Physics::pi * sigma * sigma)
                                                  * std::exp(-(x * x + y * y) / (2 * sigma * sigma))
                                        : 0.0;
                    });
                    solver.projectParticles(context());
                    solver.solveFields();
                    solver.gatherFields(context());
                    const auto e  = labFields(*particles_m, true),
                               b  = labFields(*particles_m, false);
                    double error2 = 0, reference2 = 0;
                    for (std::size_t i = 0; i < probes.size(); ++i) {
                        const double x = probes[i][0] / sigma;
                        const double reference =
                                x == 0 ? 0 : 2 * fieldUnit * -std::expm1(-x * x / 2) / x;
                        if (std::abs(x) <= 2) {
                            error2 += std::pow(e[i][0] - reference, 2);
                            reference2 += reference * reference;
                        }
                        EXPECT_NEAR(
                                e[i][0] - beta * Physics::c * b[i][1], e[i][0] / (1 + ps * ps),
                                1e-7 * fieldUnit);
                        EXPECT_NEAR(e[i][2], 0.0, 1e-3 * fieldUnit);
                    }
                    const double error = std::sqrt(error2 / reference2);
                    // About second order: 6.92/1.86/0.50% at 64/128/256 cells.
                    if (cells > 64) EXPECT_LT(error, 0.35 * previousError);
                    if (cells == 512) EXPECT_LT(error, 0.002);
                    previousError = error;
                }
            }
        }

        TEST_F(FFT2D5AlgorithmTest, ParabolicLineDensityHasCentredLongitudinalForce) {
            constexpr double lambda0 = 1e-9, halfLength = 3.0, dz = 0.5;
            for (const bool cic : {false, true}) {
                for (const double ps : {0.0, 0.4, 1.0}) {
                    SCOPED_TRACE(::testing::Message() << "CIC=" << cic << ", ps=" << ps);
                    const Vectors probes =
                            cic ? Vectors{{0, 0, 2.1}, {0, 0, 3}, {0, 0, 3.9}}
                                : Vectors{{0, 0, 2.25}, {0, 0, 2.75}, {0, 0, 3.25}, {0, 0, 3.75}};
                    const auto particles = makeContainer(false);
                    setSource(*particles, probes, {Vector(0, 0, ps)});
                    auto values                  = config({4, 4, 12}, 2);
                    values.scatterLongitudinally = cic;
                    FFT2D5Algorithm solver(values, std::array{particles.get()}, state_m);
                    // One transverse cell of 0.5 m x 0.5 m per slice carries lambda(s).
                    fillChargeDensity(solver, [&](std::size_t i, std::size_t j, std::size_t k) {
                        const double zeta = (k - 0.5) * dz - halfLength;
                        return i == 1 && j == 1 && k > 0 && k <= 12
                                       ? lambda0 * (1 - zeta * zeta / (halfLength * halfLength))
                                                 / 0.25
                                       : 0.0;
                    });
                    solver.projectParticles(context());
                    solver.solveFields();
                    solver.gatherFields(context());
                    const auto e             = labFields(*particles, true);
                    const double coefficient = 6.36 * lambda0
                                               / (2 * Physics::pi * Physics::epsilon_0
                                                  * (1 + ps * ps) * halfLength * halfLength);
                    double total = 0;
                    for (std::size_t i = 0; i < probes.size(); ++i) {
                        EXPECT_NEAR(e[i][2], coefficient * (probes[i][2] - halfLength), 1e-9);
                        total += e[i][2];
                    }
                    EXPECT_NEAR(total, 0.0, 1e-9);
                }
            }
        }

        // Without longitudinal scatter, charge symmetric about a slice centre gives a line
        // density symmetric about that slice and longitudinal fields that cancel on average.
        TEST_F(FFT2D5AlgorithmTest, SliceModeKeepsSymmetricChargeCentred) {
            constexpr double dz = 0.25, centre = (12 + 0.5) * dz;
            Vectors probes;
            for (const double offset : {0.2, 0.4, 1.3, 2.1})
                for (const double sign : {-1.0, 1.0})
                    probes.emplace_back(0, 0, centre + sign * offset * dz);
            setSource(*particles_m, probes, {Vector(0, 0, 0.4)});
            auto values                  = config({4, 4, 24}, 2);
            values.scatterLongitudinally = false;
            FFT2D5Algorithm solver(values, std::array{particles_m.get()}, state_m);
            (void)solver.solve(context());
            const auto e = labFields(*particles_m, true);
            double sum = 0.0, largest = 0.0;
            for (const auto& field : e) {
                sum += field[2];
                largest = std::max(largest, std::abs(field[2]));
            }
            ASSERT_GT(largest, 0.0);
            EXPECT_LE(std::abs(sum), 1e-12 * largest);
        }

        TEST_F(FFT2D5AlgorithmTest, LongitudinalFieldAcrossTheRingSeamAndAtOpenEnds) {
            const double field = twoParticleField();
            for (const bool closed : {true, false}) {
                SCOPED_TRACE(closed);
                setSource(*particles_m, {{2, 0, 5}, {-2, 0, 5}, {0, 0, 0}}, {Vector(0, 0, 1)});
                FFT2D5Algorithm solver(
                        config({12, 12, 12}, 6, Mode::Open, closed), std::array{particles_m.get()},
                        state_m);
                (void)solver.solve(context());
                const auto e = labFields(*particles_m, true), b = labFields(*particles_m, false);
                const double pair = closed ? -6.36 / (16 * Physics::pi * Physics::epsilon_0) : 0.0;
                expectNear(e[0], Vector(field, 0, pair), 1e6);
                expectNear(e[1], Vector(-field, 0, pair), 1e6);
                expectNear(e[2], Vector(0, 0, closed ? 28.580515699e9 : 0.0), 1e6);
                expectNear(b[0], Vector(0, field / (std::sqrt(2.0) * Physics::c), 0), 1e-4);
                expectNear(b[1], Vector(0, -field / (std::sqrt(2.0) * Physics::c), 0), 1e-4);
                expectNear(b[2], Vector(0.0), 1e-4);
            }
        }

        TEST_F(FFT2D5AlgorithmTest, ParticlesOutsideTheTransverseBoxGetOnlyTheLongitudinalField) {
            // The box is [-3, 3) m; x = 3.2 m is less than one cell outside it.
            setSource(
                    *particles_m, {{0.4, 0.3, 2.6}, {-0.3, 0.2, 3.1}, {3.2, 0, 3.1}, {0, -4, 3.1}},
                    {Vector(0, 0, 1)});
            FFT2D5Algorithm solver(config(), std::array{particles_m.get()}, state_m);
            (void)solver.solve(context());
            EXPECT_NEAR(depositedCharge(solver), 2.0, 1e-13);
            const auto e = labFields(*particles_m, true), b = labFields(*particles_m, false);
            ASSERT_NE(e[1][2], 0.0);
            for (int n : {2, 3}) {
                expectNear(e[n], Vector(0, 0, e[1][2]), 0.0);
                expectNear(b[n], Vector(0.0), 0.0);
            }
        }

        TEST_F(FFT2D5AlgorithmTest, OpenPathEndsRejectParticlesAndLeaveThemUntouched) {
            for (const double z : {-0.1, 6.1}) {
                SCOPED_TRACE(z);
                const Vectors lab{{0.1, 0, 3}, {0, 0, z}};
                const CoordinateSystemTrafo referenceToLab(
                        Vector(0.1, 0.0, -0.2), Quaternion(std::cos(0.3), 0.0, std::sin(0.3), 0.0));
                setSource(*particles_m, lab, {Vector(0, 0, 0.4)}, referenceToLab);
                auto before = Kokkos::create_mirror(particles_m->R.getView());
                Kokkos::deep_copy(before, particles_m->R.getView());
                FFT2D5Algorithm solver(config(), std::array{particles_m.get()}, state_m);
                EXPECT_THROW((void)solver.solve(context()), OpalException);
                const auto after = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), particles_m->R.getView());
                for (std::size_t n = 0; n < 2; ++n)
                    for (unsigned d = 0; d < 3; ++d)
                        EXPECT_EQ(after(n)[d], before(n)[d]);
            }
        }

        /// Eight particles inside a 1 m x 1 m box along the path from (0,0,0) to (0,0,1).
        Vectors sourcePositions() {
            return {{-0.12, 0.03, 0.25},  {0.08, -0.04, 0.25}, {-0.06, -0.07, 0.40},
                    {0.10, 0.05, 0.40},   {-0.09, 0.06, 0.55}, {0.07, -0.05, 0.55},
                    {-0.04, -0.02, 0.70}, {0.11, 0.04, 0.70}};
        }

        TEST_F(FFT2D5AlgorithmTest, FieldsFollowRigidMotionsOfPathAndBunch) {
            const Vectors source = sourcePositions();
            Vectors expectedE, expectedB;
            // Pose: rotate path and bunch together; frame: only the reference frame changes.
            for (const bool movePath : {true, false}) {
                for (const double angle : {0.0, 0.45, 1.1}) {
                    SCOPED_TRACE(
                            ::testing::Message()
                            << "move path " << movePath << ", angle " << angle);
                    const CoordinateSystemTrafo rotation(
                            Vector(0.0),
                            Quaternion(std::cos(angle / 2), 0.0, std::sin(angle / 2), 0.0));
                    const CoordinateSystemTrafo pose =
                            movePath ? rotation : CoordinateSystemTrafo();
                    writePath(
                            {pose.transformTo(Vector(0, 0, 0)), pose.transformTo(Vector(0, 0, 1))});
                    Vectors lab;
                    for (const auto& r : source)
                        lab.push_back(pose.transformTo(r));
                    const CoordinateSystemTrafo referenceToLab =
                            movePath ? rotation
                                               * CoordinateSystemTrafo(
                                                       Vector(0, 0, -0.5), Quaternion())
                                     : CoordinateSystemTrafo(
                                               Vector(0.2, 0.0, -0.3), rotation.getRotation());
                    setSource(
                            *particles_m, lab, {pose.rotateTo(Vector(0, 0, 0.4))}, referenceToLab,
                            1e-12);
                    FFT2D5Algorithm solver(
                            config({16, 16, 16}, 1), std::array{particles_m.get()}, state_m);
                    (void)solver.solve(context());
                    EXPECT_NEAR(depositedCharge(solver), 8e-12, 8e-25);
                    const auto e = labFields(*particles_m, true),
                               b = labFields(*particles_m, false);
                    for (std::size_t n = 0; n < source.size(); ++n) {
                        const Vector localE = pose.rotateFrom(e[n]), localB = pose.rotateFrom(b[n]);
                        if (angle == 0.0 && movePath) {
                            expectedE.push_back(localE);
                            expectedB.push_back(localB);
                        }
                        expectNear(localE, expectedE[n], 1e-10);
                        expectNear(localB, expectedB[n], 1e-18);
                    }
                }
            }
            double norm = 0.0;
            for (const auto& e : expectedE)
                norm += e.dot(e);
            EXPECT_GT(norm, 0.0);
        }

        TEST_F(FFT2D5AlgorithmTest, ContainersInDifferentFramesShareOneSource) {
            const Vectors lab = sourcePositions();
            writePath({{0, 0, 0}, {0, 0, 1}});
            setSource(*particles_m, lab, {Vector(0, 0, 0.4)}, {}, 2e-12);
            Vectors expectedE, expectedB;
            {
                FFT2D5Algorithm solver(
                        config({16, 16, 16}, 1), std::array{particles_m.get()}, state_m);
                (void)solver.solve(context());
                expectedE = labFields(*particles_m, true);
                expectedB = labFields(*particles_m, false);
            }
            auto secondary = makeContainer(false);
            setSource(
                    *particles_m, lab, {Vector(0, 0, 0.4)},
                    CoordinateSystemTrafo(Vector(0, 0, -0.1), Quaternion()), 1e-12);
            setSource(
                    *secondary, lab, {Vector(0, 0, 0.4)},
                    CoordinateSystemTrafo(
                            Vector(0.2, 0.0, -0.4),
                            Quaternion(std::cos(0.3), 0.0, std::sin(0.3), 0.0)),
                    1e-12);
            FFT2D5Algorithm solver(
                    config({16, 16, 16}, 1), std::array{particles_m.get(), secondary.get()},
                    state_m);
            const auto copy = [](const auto& view) {
                auto host = Kokkos::create_mirror(Kokkos::HostSpace(), view);
                Kokkos::deep_copy(host, view);
                return host;
            };
            const auto positions = copy(secondary->R.getView());
            const auto momenta   = copy(secondary->P.getView());
            const auto steps     = copy(secondary->dt.getView());
            (void)solver.solve(context(2));
            const auto r = copy(secondary->R.getView()), p = copy(secondary->P.getView());
            const auto t = copy(secondary->dt.getView());
            for (std::size_t n = 0; n < lab.size(); ++n) {
                EXPECT_EQ(t(n), steps(n));
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_EQ(r(n)[d], positions(n)[d]);
                    EXPECT_EQ(p(n)[d], momenta(n)[d]);
                }
            }
            EXPECT_NEAR(depositedCharge(solver), 16e-12, 16e-25);
            for (const Particles* container : {particles_m.get(), secondary.get()}) {
                const auto e = labFields(*container, true), b = labFields(*container, false);
                for (std::size_t n = 0; n < lab.size(); ++n) {
                    expectNear(e[n], expectedE[n], 1e-10);
                    expectNear(b[n], expectedB[n], 1e-18);
                }
            }
        }

        TEST_F(FFT2D5AlgorithmTest, RepeatedSolvesReplaceFieldsAndSkipInactiveContainers) {
            writePath({{0, 0, 0}, {0, 0, 1}});
            setSource(
                    *particles_m, {{-0.1, 0, 0.25}, {0.1, 0, 0.75}}, {Vector(0, 0, 0.1)}, {},
                    1e-15);
            auto inactive = makeContainer(false);
            setSource(*inactive, {{100, 100, 100}}, {Vector(0, 0, 1)});
            Kokkos::deep_copy(inactive->E.getView(), Vector(7.0));
            Kokkos::deep_copy(inactive->B.getView(), Vector(9.0));
            FFT2D5Algorithm solver(
                    config({4, 4, 4}, 1), std::array{particles_m.get(), inactive.get()}, state_m);
            activity_m = {1, 0};
            SpaceChargeStepState step;
            step.timeStep = TimeStep;
            const SpaceChargeSolveContext partial(activity_m, step);
            // Each particle sits halfway between two slice centres and charges both slices.
            EXPECT_EQ(solver.solve(partial).backendSolves, 4u);
            const auto firstE      = labFields(*particles_m, true),
                       firstB      = labFields(*particles_m, false);
            const auto* allocation = particles_m->E.getView().data();
            Kokkos::deep_copy(particles_m->E.getView(), Vector(123.0));
            Kokkos::deep_copy(particles_m->B.getView(), Vector(456.0));
            EXPECT_EQ(solver.solve(partial).backendSolves, 4u);
            EXPECT_EQ(particles_m->E.getView().data(), allocation);
            const auto e = labFields(*particles_m, true), b = labFields(*particles_m, false);
            for (std::size_t n = 0; n < 2; ++n) {
                expectNear(e[n], firstE[n], 0.0);
                expectNear(b[n], firstB[n], 0.0);
            }
            expectNear(labFields(*inactive, true)[0], Vector(7.0), 0.0);
            expectNear(labFields(*inactive, false)[0], Vector(9.0), 0.0);
        }

        // Exact comparisons: at most two deposits share a cell and two additions commute, so the
        // fields do not depend on the order of the atomic adds.
        TEST_F(FFT2D5AlgorithmTest, ReusedSolverEqualsFreshSolverAfterTheBunchMoves) {
            const Vectors seam{{0.5, 0, 0.05}, {-0.5, 0.2, 5.98}, {0.1, -0.3, 0.2}};
            const Vectors middle{{0.5, 0, 2.9}, {-0.5, 0.2, 3.3}, {0.1, -0.3, 3.1}};
            for (const bool closed : {true, false}) {
                for (const bool seamFirst : {true, false}) {
                    SCOPED_TRACE(
                            ::testing::Message()
                            << "closed " << closed << ", seam first " << seamFirst);
                    const auto values = config({12, 12, 12}, 6, Mode::Open, closed);
                    FFT2D5Algorithm reused(values, std::array{particles_m.get()}, state_m);
                    setSource(*particles_m, seamFirst ? seam : middle, {Vector(0, 0, 0.4)});
                    (void)reused.solve(context());
                    setSource(*particles_m, seamFirst ? middle : seam, {Vector(0, 0, 0.4)});
                    (void)reused.solve(context());
                    const auto e = labFields(*particles_m, true),
                               b = labFields(*particles_m, false);
                    FFT2D5Algorithm fresh(values, std::array{particles_m.get()}, state_m);
                    (void)fresh.solve(context());
                    const auto freshE = labFields(*particles_m, true),
                               freshB = labFields(*particles_m, false);
                    for (std::size_t n = 0; n < e.size(); ++n) {
                        expectNear(e[n], freshE[n], 0.0);
                        expectNear(b[n], freshB[n], 0.0);
                    }
                    const auto grid = Kokkos::create_mirror_view_and_copy(
                            Kokkos::HostSpace(), reused.grid().electricField().getView());
                    const auto freshGrid = Kokkos::create_mirror_view_and_copy(
                            Kokkos::HostSpace(), fresh.grid().electricField().getView());
                    std::size_t differing = 0;
                    for (std::size_t i = 0; i < grid.extent(0); ++i)
                        for (std::size_t j = 0; j < grid.extent(1); ++j)
                            for (std::size_t k = 0; k < grid.extent(2); ++k)
                                for (unsigned c = 0; c < 3; ++c)
                                    differing += grid(i, j, k)[c] != freshGrid(i, j, k)[c];
                    EXPECT_EQ(differing, 0u);
                }
            }
        }

        // Exact comparisons, as above: at most two deposits share a cell.
        TEST_F(FFT2D5AlgorithmTest, BatchSizesGiveIdenticalFields) {
            writePath({{0, 0, 0}, {0, 0, 1}});
            setSource(*particles_m, sourcePositions(), {Vector(0, 0, 0.4)}, {}, 1e-12);
            for (const bool closed : {false, true}) {
                Vectors expected;
                for (const int batch : {64, 1, 3}) {
                    SCOPED_TRACE(
                            ::testing::Message() << "closed " << closed << ", batch " << batch);
                    auto values           = config({16, 12, 11}, 1, Mode::Open, closed);
                    values.sliceBatchSize = batch;
                    FFT2D5Algorithm solver(values, std::array{particles_m.get()}, state_m);
                    (void)solver.solve(context());
                    const auto e = labFields(*particles_m, true);
                    if (batch == 64) expected = e;
                    for (std::size_t n = 0; n < e.size(); ++n)
                        expectNear(e[n], expected[n], 0.0);
                }
            }
        }

    }  // namespace
}  // namespace opalx::spacecharge
