#include <gtest/gtest.h>

#include "Ippl.h"
#include "Physics/Physics.h"
#include "SpaceCharge/FFT2D5/FFT2D5Poisson.h"
#include "SpaceCharge/FFT2D5/SlicePoisson.h"
#include "Utilities/OpalException.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <random>
#include <vector>

namespace opalx::spacecharge {
    namespace {

        /// Cell average of -log(r) / (2 pi) by 32x32 Gauss-Legendre quadrature, closed form at 0.
        double referenceCellPotential(double x, double y, double hx, double hy) {
            if (x == 0.0 && y == 0.0) {
                const double a = hx / 2.0, b = hy / 2.0;
                const double averageLog = std::log(std::hypot(a, b)) - 1.5
                                          + a / (2 * b) * std::atan(b / a)
                                          + b / (2 * a) * std::atan(a / b);
                return -averageLog / (2 * Physics::pi);
            }
            static const auto quadrature = [] {
                std::array<std::array<double, 2>, 32> values{};
                for (unsigned i = 0; i < values.size(); ++i) {
                    double node       = std::cos(Physics::pi * (i + 0.75) / (values.size() + 0.5));
                    double derivative = 0.0;
                    for (unsigned iteration = 0; iteration < 20; ++iteration) {
                        double p = 1.0, previous = 0.0;
                        for (unsigned degree = 1; degree <= values.size(); ++degree) {
                            const double old = p;
                            p = ((2 * degree - 1) * node * p - (degree - 1) * previous) / degree;
                            previous = old;
                        }
                        derivative = values.size() * (node * p - previous) / (node * node - 1);
                        const double step = p / derivative;
                        node -= step;
                        if (std::abs(step) < 1e-15) break;
                    }
                    values[i] = {node, 2.0 / ((1 - node * node) * derivative * derivative)};
                }
                return values;
            }();
            double averageLog = 0.0;
            for (const auto& u : quadrature)
                for (const auto& v : quadrature)
                    averageLog += 0.25 * u[1] * v[1]
                                  * std::log(std::hypot(x + 0.5 * hx * u[0], y + 0.5 * hy * v[0]));
            return -averageLog / (2 * Physics::pi);
        }

        /// Doubled planes on the host after convolve(); sources are nx x ny per plane, i fastest.
        class HostConvolution {
        public:
            HostConvolution(
                    SlicePoisson& poisson, std::size_t nx, std::size_t ny,
                    const std::vector<double>& sources, int count)
                : nx2_m(2 * nx), ny2_m(2 * ny) {
                auto planes = Kokkos::create_mirror_view(poisson.planes());
                Kokkos::deep_copy(planes, 0.0);
                for (int b = 0; b < count; ++b)
                    for (std::size_t j = 0; j < ny; ++j)
                        for (std::size_t i = 0; i < nx; ++i)
                            planes(b * nx2_m * ny2_m + i + nx2_m * j) =
                                    sources[b * nx * ny + i + nx * j];
                Kokkos::deep_copy(poisson.planes(), planes);
                poisson.convolve(count);
                values_m = Kokkos::create_mirror(Kokkos::HostSpace(), poisson.planes());
                Kokkos::deep_copy(values_m, poisson.planes());
            }

            /// Potential at cell (i, j) of plane b; i = -1 and j = -1 wrap to the doubled end.
            double phi(int b, int i, int j) const {
                const std::size_t x = (i + nx2_m) % nx2_m, y = (j + ny2_m) % ny2_m;
                return values_m(b * nx2_m * ny2_m + x + nx2_m * y);
            }

            /// Centred-difference field -grad(phi), using the potential one cell outside the plane.
            std::array<double, 2> field(int b, int i, int j, double dx, double dy) const {
                return {-(phi(b, i + 1, j) - phi(b, i - 1, j)) / (2 * dx),
                        -(phi(b, i, j + 1) - phi(b, i, j - 1)) / (2 * dy)};
            }

        private:
            std::size_t nx2_m, ny2_m;
            Kokkos::View<double*, Kokkos::HostSpace> values_m;
        };

        class SlicePoissonTest : public ::testing::Test {
        protected:
            static void SetUpTestSuite() {
                int argc    = 0;
                char** argv = nullptr;
                ippl::initialize(argc, argv);
            }
            static void TearDownTestSuite() { ippl::finalize(); }
        };

        TEST_F(SlicePoissonTest, KernelSelfTermAnisotropyAndFarField) {
            for (const auto& widths : std::array<std::array<double, 2>, 4>{
                         {{1.0, 1.0}, {0.000375, 0.00009375}, {0.02, 0.001}, {0.001, 0.02}}}) {
                const auto hx = widths[0], hy = widths[1];
                EXPECT_NEAR(
                        SlicePoisson::cellAveragedGreensFunction(0, 0, hx, hy),
                        referenceCellPotential(0, 0, hx, hy), 3e-15);
                // {8, 0} and {10000, -3000} use the Gauss branch.
                for (const auto& offset : std::array<std::array<double, 2>, 4>{
                             {{2.0, 1.0}, {-2.0, 1.0}, {8.0, 0.0}, {10000.0, -3000.0}}}) {
                    const auto scale = std::max(hx, hy);
                    const auto x = offset[0] * scale, y = offset[1] * scale;
                    EXPECT_NEAR(
                            SlicePoisson::cellAveragedGreensFunction(x, y, hx, hy),
                            referenceCellPotential(x, y, hx, hy), 3e-13);
                    EXPECT_NEAR(
                            SlicePoisson::cellAveragedGreensFunction(x, y, hx, hy),
                            SlicePoisson::cellAveragedGreensFunction(y, x, hy, hx), 3e-13);
                }
            }
        }

        TEST_F(SlicePoissonTest, KernelLengthUnitChangesOnlyPotentialGauge) {
            for (const auto& offset : std::array<std::array<double, 2>, 4>{
                         {{0.0, 0.0}, {1.0, 0.0}, {2.0, 3.0}, {10000.0, 0.0}}}) {
                const auto original =
                        SlicePoisson::cellAveragedGreensFunction(offset[0], offset[1], 0.5, 0.125);
                for (const double scale : {1e-6, 1e-3, 10.0, 1e6}) {
                    EXPECT_NEAR(
                            SlicePoisson::cellAveragedGreensFunction(
                                    scale * offset[0], scale * offset[1], scale * 0.5,
                                    scale * 0.125),
                            original - std::log(scale) / (2 * Physics::pi), 3e-14);
                }
            }
        }

        TEST_F(SlicePoissonTest, UnitSourcePotentialAndFieldMatchQuadrature) {
            SlicePoisson poisson(6, 6, 1.0, 1.0, 2);
            std::vector<double> source(36, 0.0);
            source[0] = 1.0;
            const HostConvolution result(poisson, 6, 6, source, 1);
            for (int i = 0; i < 12; ++i)
                for (int j = 0; j < 12; ++j)
                    EXPECT_NEAR(
                            result.phi(0, i, j),
                            referenceCellPotential(std::min(i, 12 - i), std::min(j, 12 - j), 1, 1),
                            1e-12)
                            << i << " " << j;
            for (int i = 0; i < 6; ++i)
                for (int j = 0; j < 6; ++j) {
                    EXPECT_NEAR(result.phi(0, i, j), referenceCellPotential(i, j, 1, 1), 2e-13);
                    const auto field = result.field(0, i, j, 1.0, 1.0);
                    EXPECT_NEAR(
                            field[0],
                            (referenceCellPotential(i - 1, j, 1, 1)
                             - referenceCellPotential(i + 1, j, 1, 1))
                                    / 2,
                            2e-13);
                    EXPECT_NEAR(
                            field[1],
                            (referenceCellPotential(i, j - 1, 1, 1)
                             - referenceCellPotential(i, j + 1, 1, 1))
                                    / 2,
                            2e-13);
                }
        }

        TEST_F(SlicePoissonTest, EllipticalDiscPotentialMatchesQuadrature) {
            constexpr std::size_t n = 10;
            constexpr double h = 0.002, coupling = 1 / Physics::epsilon_0;
            std::vector<double> source(n * n, 0.0);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) {
                    const double x = (i + 0.5) * h - 0.01, y = (j + 0.5) * h - 0.01;
                    if (x * x / 49e-6 + y * y / 25e-6 <= 1) source[i + n * j] = 3e-4 * coupling;
                }
            SlicePoisson poisson(n, n, h, h, 1);
            const HostConvolution result(poisson, n, n, source, 1);
            for (const auto& point :
                 std::array<std::array<int, 2>, 4>{{{5, 5}, {5, 6}, {4, 6}, {6, 7}}}) {
                double expected = 0.0;
                for (std::size_t sx = 0; sx < n; ++sx)
                    for (std::size_t sy = 0; sy < n; ++sy)
                        if (source[sx + n * sy] != 0.0)
                            expected += source[sx + n * sy] * h * h
                                        * referenceCellPotential(
                                                (point[0] - double(sx)) * h,
                                                (point[1] - double(sy)) * h, h, h);
                EXPECT_NEAR(
                        result.phi(0, point[0], point[1]), expected, std::abs(expected) * 1e-12);
            }
        }

        TEST_F(SlicePoissonTest, BoundaryCellsHaveNoSelfForce) {
            constexpr double dx = 0.3, dy = 0.1;
            SlicePoisson poisson(6, 8, dx, dy, 1);
            for (const auto& cell :
                 std::array<std::array<int, 2>, 5>{{{0, 0}, {5, 0}, {0, 7}, {5, 7}, {3, 4}}}) {
                SCOPED_TRACE(::testing::Message() << "source cell=" << cell[0] << "," << cell[1]);
                std::vector<double> source(48, 0.0);
                source[cell[0] + 6 * cell[1]] = 1.0;
                const HostConvolution result(poisson, 6, 8, source, 1);
                const auto self = result.field(0, cell[0], cell[1], dx, dy);
                EXPECT_NEAR(self[0], 0.0, 1e-13);
                EXPECT_NEAR(self[1], 0.0, 1e-13);
                // The nearest interior probe sees the same free-space field as in the interior.
                const int direction   = cell[0] == 5 ? -1 : 1;
                const double expected = direction * dy / 2
                                        * (referenceCellPotential(0, 0, dx, dy)
                                           - referenceCellPotential(2 * dx, 0, dx, dy));
                EXPECT_NEAR(
                        result.field(0, cell[0] + direction, cell[1], dx, dy)[0], expected, 1e-13);
            }
        }

        TEST_F(SlicePoissonTest, SmallGridsHaveFiniteFieldsAndNoSelfForce) {
            for (const auto& size :
                 std::array<std::array<std::size_t, 2>, 4>{{{1, 1}, {1, 2}, {2, 1}, {2, 2}}}) {
                SCOPED_TRACE(::testing::Message() << "grid=" << size[0] << "x" << size[1]);
                SlicePoisson poisson(size[0], size[1], 0.3, 0.1, 1);
                std::vector<double> source(size[0] * size[1], 0.0);
                source[0] = 1.0;
                const HostConvolution result(poisson, size[0], size[1], source, 1);
                EXPECT_NEAR(result.field(0, 0, 0, 0.3, 0.1)[0], 0.0, 1e-13);
                EXPECT_NEAR(result.field(0, 0, 0, 0.3, 0.1)[1], 0.0, 1e-13);
                for (unsigned i = 0; i < size[0]; ++i)
                    for (unsigned j = 0; j < size[1]; ++j)
                        for (double component : result.field(0, i, j, 0.3, 0.1))
                            EXPECT_TRUE(std::isfinite(component));
            }
        }

        /// Largest relative field error inside 0.2 < r/sigma < 2.5 of a round unit Gaussian.
        double gaussianForceError(std::size_t nx, std::size_t ny, double sigma) {
            const double length = 12.0 * sigma, dx = length / nx, dy = length / ny;
            std::vector<double> source(nx * ny);
            for (std::size_t i = 0; i < nx; ++i)
                for (std::size_t j = 0; j < ny; ++j) {
                    const double x = (i + 0.5) * dx - length / 2, y = (j + 0.5) * dy - length / 2;
                    source[i + nx * j] = std::exp(-(x * x + y * y) / (2 * sigma * sigma))
                                         / (2 * Physics::pi * sigma * sigma);
                }
            SlicePoisson poisson(nx, ny, dx, dy, 1);
            const HostConvolution result(poisson, nx, ny, source, 1);
            double maxRelativeError = 0.0;
            for (std::size_t i = 0; i < nx; ++i)
                for (std::size_t j = 0; j < ny; ++j) {
                    const double x = (i + 0.5) * dx - length / 2, y = (j + 0.5) * dy - length / 2;
                    const double r2 = x * x + y * y;
                    if (r2 < 0.04 * sigma * sigma || r2 > 6.25 * sigma * sigma) continue;
                    const double coefficient =
                            -std::expm1(-r2 / (2 * sigma * sigma)) / (2 * Physics::pi * r2);
                    const auto field = result.field(0, i, j, dx, dy);
                    maxRelativeError = std::max(
                            maxRelativeError,
                            std::hypot(field[0] - coefficient * x, field[1] - coefficient * y)
                                    / std::hypot(coefficient * x, coefficient * y));
                }
            return maxRelativeError;
        }

        TEST_F(SlicePoissonTest, ForceConvergesAndIsIndependentOfLengthUnit) {
            const auto coarse = gaussianForceError(64, 128, 0.001);
            const auto fine   = gaussianForceError(128, 256, 0.001);
            EXPECT_LT(fine, 0.0035);
            EXPECT_LT(fine, coarse / 3.5);
            EXPECT_NEAR(fine, gaussianForceError(128, 256, 1.0), 2e-11);
        }

        TEST_F(SlicePoissonTest, BatchedPlanesEqualSinglePlanesAcrossPlanChanges) {
            constexpr std::size_t nx = 8, ny = 10;
            constexpr int capacity = 16;
            std::vector<double> sources(capacity * nx * ny);
            std::mt19937 generator(20261201);
            std::uniform_real_distribution<double> uniform(-1.0, 1.0);
            for (double& value : sources)
                value = uniform(generator);
            SlicePoisson single(nx, ny, 0.2, 0.3, 1);
            std::vector<HostConvolution> expected;
            for (int b = 0; b < capacity; ++b)
                expected.emplace_back(
                        single, nx, ny,
                        std::vector<double>(
                                sources.begin() + b * nx * ny, sources.begin() + (b + 1) * nx * ny),
                        1);
            SlicePoisson batched(nx, ny, 0.2, 0.3, capacity);
            for (int count : {16, 3, 4, 5, 6, 16, 1, 2, 16}) {
                SCOPED_TRACE(count);
                const HostConvolution result(batched, nx, ny, sources, count);
                for (int b = 0; b < count; ++b)
                    for (int i = -1; i <= int(nx); ++i)
                        for (int j = -1; j <= int(ny); ++j)
                            ASSERT_EQ(result.phi(b, i, j), expected[b].phi(0, i, j));
                EXPECT_LE(batched.cachedPlanCount(), SlicePoisson::MaxPlanPairs);
                EXPECT_TRUE(batched.hasPlans(capacity));
            }
        }

        TEST_F(SlicePoissonTest, PlanCacheKeepsFullBatchAndReplacesLeastRecentlyUsed) {
            SlicePoisson poisson(8, 10, 0.2, 0.3, 16);
            for (int count : {16, 1, 2, 3, 1, 4})
                poisson.convolve(count);
            EXPECT_EQ(poisson.cachedPlanCount(), 4u);
            EXPECT_TRUE(poisson.hasPlans(16));
            EXPECT_TRUE(poisson.hasPlans(1));
            EXPECT_FALSE(poisson.hasPlans(2));
            for (int count = 1; count < 16; ++count) {
                poisson.convolve(count);
                EXPECT_LE(poisson.cachedPlanCount(), SlicePoisson::MaxPlanPairs);
                EXPECT_TRUE(poisson.hasPlans(16));
            }
            EXPECT_THROW(poisson.convolve(0), OpalException);
            EXPECT_THROW(poisson.convolve(17), OpalException);
            EXPECT_THROW(SlicePoisson(0, 4, 0.1, 0.1, 1), OpalException);
            EXPECT_THROW(SlicePoisson(4, 4, 0.0, 0.1, 1), OpalException);
            EXPECT_THROW(SlicePoisson(4, 4, 0.1, 0.1, 0), OpalException);
        }

        // Temporary: removed with the old implementation.
        TEST_F(SlicePoissonTest, CrossCheckAgainstOldBatchedSolver) {
            if (ippl::Comm->size() != 1) GTEST_SKIP() << "The old one-rank path needs one rank.";
            for (const auto shape : {std::array<int, 2>{6, 8}, std::array<int, 2>{8, 6}}) {
                const double dx = shape[0] == 6 ? 0.3 : 0.17, dy = shape[0] == 6 ? 0.1 : 0.29;
                constexpr int slices = 11;
                const ippl::NDIndex<3> domain3{shape[0], shape[1], slices};
                FFT2D5Poisson::Mesh3_t mesh3(domain3, {dx, dy, 0.25}, {0., 0., 0.});
                ippl::FieldLayout<3> layout3(MPI_COMM_WORLD, domain3, {false, false, false});
                FFT2D5Poisson::ScalarField3_t density(mesh3, layout3), potential(mesh3, layout3);
                FFT2D5Poisson::VectorField3_t field(mesh3, layout3);
                const FFT2D5Poisson::NDIndex2_t domain2{shape[0], shape[1]};
                FFT2D5Poisson::Mesh2_t mesh2(domain2, {dx, dy}, {0., 0.});
                FFT2D5Poisson::Layout2_t layout2(MPI_COMM_WORLD, domain2, {false, false});
                FFT2D5Poisson::ScalarField2_t slice(mesh2, layout2);
                FFT2D5Poisson old;
                old.initialiseViews(slice);
                const std::size_t nx = shape[0], ny = shape[1];
                std::vector<double> sources(slices * nx * ny);
                std::mt19937 generator(7);
                std::uniform_real_distribution<double> uniform(-1.0, 1.0);
                auto host = density.getHostMirror();
                Kokkos::deep_copy(host, 0.0);
                for (int z = 0; z < slices; ++z)
                    for (std::size_t j = 0; j < ny; ++j)
                        for (std::size_t i = 0; i < nx; ++i) {
                            const double value                = uniform(generator);
                            host(i + 1, j + 1, z + 1)         = value;
                            sources[z * nx * ny + i + nx * j] = value * 1.7;
                        }
                Kokkos::deep_copy(density.getView(), host);
                std::vector<size_t> active(slices);
                std::iota(active.begin(), active.end(), 0);
                old.solveBatched(density, field, active, slices, 1.7, &potential);
                const auto oldPhi = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), potential.getView());
                SlicePoisson poisson(nx, ny, dx, dy, slices);
                const HostConvolution result(poisson, nx, ny, sources, slices);
                double scale = 0.0, difference = 0.0;
                for (int z = 0; z < slices; ++z)
                    for (int i = -1; i <= int(nx); ++i)
                        for (int j = -1; j <= int(ny); ++j) {
                            const double expected = oldPhi(i + 1, j + 1, z + 1);
                            scale                 = std::max(scale, std::abs(expected));
                            difference =
                                    std::max(difference, std::abs(result.phi(z, i, j) - expected));
                        }
                std::cout << "SlicePoisson vs FFT2D5Poisson: max |difference| / max |phi| = "
                          << difference / scale << std::endl;
                EXPECT_LE(difference, 1e-13 * scale);
            }
        }

    }  // namespace
}  // namespace opalx::spacecharge
