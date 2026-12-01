#include <gtest/gtest.h>

#include "PartBunch/BunchStateHandler.h"
#include "Physics/Physics.h"
#include "SpaceCharge/FFT2D5/LineDensity.h"
#include "SpaceCharge/FFT2D5/SlabMigration.h"
#include "SpaceCharge/FFT2D5/SliceGrid.h"
#include "SpaceCharge/FFT2D5/SliceKernels.h"
#include "SpaceCharge/FFT2D5/SlicePoisson.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <random>
#include <vector>

namespace opalx::spacecharge {
    namespace {

        using Vector  = ippl::Vector<double, 3>;
        using Vectors = Kokkos::View<Vector*>;
        using Mode    = FFT2D5LongitudinalFieldMode;

        FFT2D5Config gridConfig(
                std::array<std::size_t, 3> cells, double width, double height, bool closed,
                Mode mode = Mode::Open) {
            FFT2D5Config config;
            config.grid.meshSize         = cells;
            config.grid.decomposition    = {false, false, true};
            config.pipeSizeX             = width;
            config.pipeSizeY             = height;
            config.beamRadius            = 0.1;
            config.closedRing            = closed;
            config.longitudinalFieldMode = mode;
            return config;
        }

        Vectors toDevice(const std::vector<Vector>& values) {
            Vectors view("values", values.size());
            auto host = Kokkos::create_mirror_view(view);
            for (std::size_t n = 0; n < values.size(); ++n)
                host(n) = values[n];
            Kokkos::deep_copy(view, host);
            return view;
        }

        // Kernel launch sites are free functions: CUDA cannot launch lambdas from a TestBody.
        template <bool Longitudinal>
        void depositAll(SliceGrid& grid, const Vectors& local, double weight) {
            const auto geometry = grid.geometry();
            const auto rho      = grid.chargeDensity().getView();
            const auto flags    = grid.chargedPlanes();
            Kokkos::parallel_for(
                    "depositAll", local.extent(0), KOKKOS_LAMBDA(std::size_t n) {
                        CicStencil stencil;
                        if (!cicStencil(geometry, local(n), stencil)) return;
                        depositWeight<Longitudinal>(rho, stencil, weight);
                        markDepositPlanes<Longitudinal>(flags, stencil);
                    });
        }

        template <bool Longitudinal>
        std::vector<Vector> gatherAll(SliceGrid& grid, const Vectors& local) {
            const auto geometry = grid.geometry();
            const auto field    = grid.electricField().getView();
            Vectors gathered("gathered", local.extent(0));
            Kokkos::parallel_for(
                    "gatherAll", local.extent(0), KOKKOS_LAMBDA(std::size_t n) {
                        CicStencil stencil;
                        gathered(n) = cicStencil(geometry, local(n), stencil)
                                              ? gatherField<Longitudinal>(field, stencil)
                                              : Vector(0.0);
                    });
            const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), gathered);
            return std::vector<Vector>(host.data(), host.data() + host.extent(0));
        }

        template <bool Longitudinal>
        std::vector<double> sampleAll(
                const Kokkos::View<double*>& profile, const SliceGridGeometry& geometry,
                const std::vector<double>& s, bool closed) {
            Kokkos::View<double*> positions("s", s.size()), values("values", s.size());
            Kokkos::deep_copy(
                    positions, Kokkos::View<const double*, Kokkos::HostSpace>(s.data(), s.size()));
            Kokkos::parallel_for(
                    "sampleAll", s.size(), KOKKOS_LAMBDA(std::size_t n) {
                        values(n) = sampleProfile<Longitudinal>(
                                profile, geometry, positions(n), closed);
                    });
            const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), values);
            return std::vector<double>(host.data(), host.data() + host.extent(0));
        }

        int validStencils(const SliceGridGeometry& geometry, const Vectors& local) {
            int valid = 0;
            Kokkos::parallel_reduce(
                    "validStencils", local.extent(0),
                    KOKKOS_LAMBDA(std::size_t n, int& count) {
                        CicStencil stencil;
                        count += cicStencil(geometry, local(n), stencil);
                    },
                    valid);
            return valid;
        }

        /// Transverse ghost cells have i or j at the first or last index of the view.
        bool transverseGhost(std::size_t i, std::size_t j, std::size_t nx, std::size_t ny) {
            return i == 0 || j == 0 || i == nx + 1 || j == ny + 1;
        }

        class SliceGridTest : public ::testing::Test {
        protected:
            static void SetUpTestSuite() {
                int argc    = 0;
                char** argv = nullptr;
                ippl::initialize(argc, argv);
            }
            static void TearDownTestSuite() { ippl::finalize(); }
        };

        TEST_F(SliceGridTest, DepositMatchesHandValuesAndFoldsOnTheRing) {
            if (ippl::Comm->size() != 1) GTEST_SKIP() << "Hand values of one slab.";
            // 0.5 m cells; weight 8 = one particle of unit charge times dt in a 0.125 m^3 cell.
            for (const bool closed : {false, true}) {
                SliceGrid grid(gridConfig({12, 12, 12}, 6, 6, closed), 6);
                for (const double s : {3.0, 0.0, 6.0}) {
                    if (!closed && s != 3.0) continue;
                    grid.clear();
                    depositAll<true>(grid, toDevice({Vector(0, 0, s)}), 8.0);
                    grid.foldOrExchangeChargeHalos();
                    const auto rho = Kokkos::create_mirror_view_and_copy(
                            Kokkos::HostSpace(), grid.chargeDensity().getView());
                    const std::array<std::size_t, 2> planes =
                            s == 3.0 ? std::array<std::size_t, 2>{6, 7}
                                     : std::array<std::size_t, 2>{1, 12};
                    for (std::size_t i : {6, 7})
                        for (std::size_t j : {6, 7})
                            for (std::size_t k : planes)
                                EXPECT_EQ(rho(i, j, k), 1.0) << s << " " << i << j << k;
                    EXPECT_EQ(rho(8, 7, planes[1]), 0.0);
                    EXPECT_EQ(rho(6, 6, 0), 0.0);
                    EXPECT_EQ(rho(6, 6, 13), 0.0);
                }
            }
            // Without longitudinal scatter the weight goes to the slice containing s: s = 3 lies
            // in slice 6 (plane 7), s = 2.875 = (5 + 0.75) dz in slice 5 (plane 6).
            SliceGrid grid(gridConfig({12, 12, 12}, 6, 6, false), 6);
            for (const double s : {3.0, 2.875}) {
                grid.clear();
                depositAll<false>(grid, toDevice({Vector(0, 0, s)}), 8.0);
                const auto rho = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), grid.chargeDensity().getView());
                const std::size_t plane = s == 3.0 ? 7 : 6;
                for (std::size_t i : {6, 7})
                    for (std::size_t j : {6, 7}) {
                        EXPECT_EQ(rho(i, j, plane), 2.0) << s;
                        EXPECT_EQ(rho(i, j, 13 - plane), 0.0) << s;
                    }
            }
        }

        TEST_F(SliceGridTest, StencilRejectsParticlesOutsideTheTransverseBox) {
            SliceGrid grid(gridConfig({8, 6, 16}, 2, 1, false), 4);
            const auto geometry = grid.geometry();
            const double s      = 0.25 * (grid.firstLocalSlice() + 0.5);
            const double below  = std::nextafter(-1.0, -2.0);
            EXPECT_EQ(
                    validStencils(
                            geometry, toDevice({Vector(-1, -0.5, s), Vector(0.999, 0.499, s)})),
                    2);
            EXPECT_EQ(
                    validStencils(
                            geometry,
                            toDevice(
                                    {Vector(1, 0, s), Vector(below, 0, s), Vector(0, 0.5, s),
                                     Vector(0, -0.5000001, s), Vector(0, 0, 100.0)})),
                    0);
        }

        TEST_F(SliceGridTest, GatherInterpolatesLinearFieldsExactly) {
            SliceGrid grid(gridConfig({8, 6, 16}, 2, 1, false), 4);
            const auto geometry = grid.geometry();
            const auto linear   = [](double i, double j, double k) {
                return Vector(2 * i + 3 * j - k, i - j + 0.5 * k, 0.25 * k);
            };
            auto field = grid.electricField().getHostMirror();
            for (std::size_t i = 0; i < field.extent(0); ++i)
                for (std::size_t j = 0; j < field.extent(1); ++j)
                    for (std::size_t k = 0; k < field.extent(2); ++k)
                        field(i, j, k) = linear(i, j, k);
            Kokkos::deep_copy(grid.electricField().getView(), field);
            std::vector<Vector> probes;
            std::mt19937 generator(3);
            std::uniform_real_distribution<double> unit(0.0, 1.0);
            const double s0 = 0.25 * (grid.firstLocalSlice() + 1);
            for (int n = 0; n < 64; ++n)
                probes.emplace_back(
                        -1 + 2 * unit(generator), -0.5 + unit(generator),
                        s0 + 0.2 * unit(generator));
            const auto cic = gatherAll<true>(grid, toDevice(probes));
            const auto ngp = gatherAll<false>(grid, toDevice(probes));
            for (std::size_t n = 0; n < probes.size(); ++n) {
                Vector u;
                for (unsigned d = 0; d < 3; ++d)
                    u[d] = (probes[n][d] - geometry.origin[d]) * geometry.inverseSpacing[d] + 0.5
                           - geometry.offset[d] - 1;
                const Vector expected = linear(u[0], u[1], u[2]);
                const Vector plane    = linear(u[0], u[1], std::floor(u[2] + 0.5));
                for (unsigned d = 0; d < 3; ++d) {
                    EXPECT_NEAR(cic[n][d], expected[d], 1e-12);
                    EXPECT_NEAR(ngp[n][d], plane[d], 1e-12);
                }
            }
        }

        TEST_F(SliceGridTest, ProfileSamplingWrapsOnRingsAndClampsOnPaths) {
            if (ippl::Comm->size() != 1) GTEST_SKIP() << "Uses the whole profile on one rank.";
            Kokkos::View<double*> gradient("gradient", 12);
            auto host = Kokkos::create_mirror_view(gradient);
            for (std::size_t k = 0; k < 12; ++k)
                host(k) = (k + 1) * 1e-9;
            Kokkos::deep_copy(gradient, host);
            SliceGrid grid(gridConfig({4, 4, 12}, 2, 2, true), 6);
            const auto ring = sampleAll<true>(gradient, grid.geometry(), {0.0, 6.0, 0.5}, true);
            EXPECT_DOUBLE_EQ(ring[0], 6.5e-9);
            EXPECT_DOUBLE_EQ(ring[1], 6.5e-9);
            EXPECT_DOUBLE_EQ(ring[2], 1.5e-9);
            const auto path = sampleAll<true>(gradient, grid.geometry(), {0.0, 6.0}, false);
            EXPECT_DOUBLE_EQ(path[0], 1e-9);
            EXPECT_DOUBLE_EQ(path[1], 12e-9);
            const auto cell = sampleAll<false>(gradient, grid.geometry(), {0.25, 0.74, 5.9}, false);
            EXPECT_DOUBLE_EQ(cell[0], 1e-9);
            EXPECT_DOUBLE_EQ(cell[1], 2e-9);
            EXPECT_DOUBLE_EQ(cell[2], 12e-9);
        }

        TEST_F(SliceGridTest, LineDensityOfOneParticle) {
            if (ippl::Comm->size() != 1) GTEST_SKIP() << "Hand values of one slab.";
            struct Case {
                double s;
                bool closed;
                std::vector<double> lambda;
            };
            for (const auto& c : std::vector<Case>{
                         {3.0, false, {0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0}},
                         {5.0, false, {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0}},
                         {5.5, true, {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0}},
                         {0.0, true, {1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1}}}) {
                SCOPED_TRACE(c.s);
                SliceGrid grid(gridConfig({12, 12, 12}, 6, 6, c.closed), 6);
                LineDensity density(grid, Mode::Open);
                depositAll<true>(grid, toDevice({Vector(0, 0, c.s)}), 8.0);
                density.update(grid);
                const auto lambda = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), density.lineDensity());
                const auto gradient = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), density.gradient());
                for (std::size_t k = 0; k < 14; ++k)
                    EXPECT_EQ(lambda(k), c.lambda[k]) << k;
                for (std::size_t k = 0; k < 12; ++k)
                    EXPECT_EQ(gradient(k), c.lambda[k + 2] - c.lambda[k]) << k;
            }
        }

        TEST_F(SliceGridTest, CouplingOfEachPipeModeAndNoneDoesNothing) {
            auto config                  = gridConfig({4, 4, 12}, 0.03, 0.02, false);
            config.beamRadius            = 0.004;
            const double unit            = 1 / (4 * Physics::pi * Physics::epsilon_0);
            config.longitudinalFieldMode = Mode::Open;
            EXPECT_DOUBLE_EQ(LineDensity::coupling(config), 6.36 * unit);
            config.longitudinalFieldMode = Mode::Cylindrical;
            // Pipe radius and half gap 0.01 m: half the smaller full width.
            EXPECT_DOUBLE_EQ(LineDensity::coupling(config), (0.67 + 2 * std::log(2.5)) * unit);
            config.longitudinalFieldMode = Mode::Plates;
            EXPECT_DOUBLE_EQ(
                    LineDensity::coupling(config), (0.67 + 2 * std::log(10 / Physics::pi)) * unit);
            SliceGrid grid(gridConfig({4, 4, 12}, 2, 2, false), 6);
            LineDensity none(grid, Mode::None);
            Kokkos::deep_copy(grid.chargeDensity().getView(), 1.0);
            none.update(grid);
            const auto gradient =
                    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), none.gradient());
            for (std::size_t k = 0; k < gradient.extent(0); ++k)
                EXPECT_EQ(gradient(k), 0.0);
        }

        TEST_F(SliceGridTest, NeutralSlicesAreSolvedAndVacatedSlicesCleared) {
            if (ippl::Comm->size() != 1) GTEST_SKIP() << "Hand-placed sources of one slab.";
            for (int capacity : {1, 8}) {
                SCOPED_TRACE(capacity);
                SliceGrid grid(gridConfig({12, 12, 12}, 6, 6, false), 6);
                SlicePoisson poisson(12, 12, 0.5, 0.5, capacity);
                const auto solveWithDipoleIn = [&](int plane) {
                    auto rho = grid.chargeDensity().getHostMirror();
                    Kokkos::deep_copy(rho, 0.0);
                    if (plane > 0) {
                        rho(3, 3, plane) = 1.0;  // zero net charge, nonzero field
                        rho(8, 7, plane) = -1.0;
                    }
                    Kokkos::deep_copy(grid.chargeDensity().getView(), rho);
                    Kokkos::deep_copy(grid.chargedPlanes(), 0);
                    if (plane > 0)
                        Kokkos::deep_copy(Kokkos::subview(grid.chargedPlanes(), plane), 1);
                    grid.solveTransverse(poisson, 1.0);
                    auto field = Kokkos::create_mirror(grid.electricField().getView());
                    Kokkos::deep_copy(field, grid.electricField().getView());
                    return field;
                };
                const auto first  = solveWithDipoleIn(4);
                const auto active = grid.activeSlices();
                ASSERT_EQ(active.count, 1);
                EXPECT_EQ(
                        Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), active.indices)(0),
                        3);
                double maximum = 0.0;
                for (std::size_t i = 0; i < first.extent(0); ++i)
                    for (std::size_t j = 0; j < first.extent(1); ++j)
                        for (unsigned d = 0; d < 3; ++d)
                            maximum = std::max(maximum, std::abs(first(i, j, 4)[d]));
                EXPECT_GT(maximum, 0.0);
                const auto moved = solveWithDipoleIn(9);
                const auto empty = solveWithDipoleIn(0);
                EXPECT_EQ(grid.activeSlices().count, 0);
                for (std::size_t i = 0; i < moved.extent(0); ++i)
                    for (std::size_t j = 0; j < moved.extent(1); ++j)
                        for (std::size_t k = 0; k < moved.extent(2); ++k)
                            for (unsigned d = 0; d < 3; ++d) {
                                if (k != 4 || d == 2 || transverseGhost(i, j, 12, 12))
                                    EXPECT_EQ(first(i, j, k)[d], 0.0);
                                if (k == 9)
                                    EXPECT_NEAR(
                                            moved(i, j, k)[d], first(i, j, 4)[d], maximum * 1e-13);
                                else
                                    EXPECT_EQ(moved(i, j, k)[d], 0.0);
                                EXPECT_EQ(empty(i, j, k)[d], 0.0);
                            }
            }
        }

        TEST_F(SliceGridTest, TransverseFieldMatchesDirectConvolutionInEveryBatch) {
            if (ippl::Comm->size() != 1) GTEST_SKIP() << "Direct sums over one slab.";
            constexpr std::size_t nx = 10, ny = 8, nz = 7;
            const double dx = 0.002, dy = 0.0015, coupling = 1 / Physics::epsilon_0;
            SliceGrid grid(gridConfig({nx, ny, nz}, nx * dx, ny * dy, false), 0.07);
            auto rho = grid.chargeDensity().getHostMirror();
            Kokkos::deep_copy(rho, 0.0);
            std::mt19937 generator(11);
            std::uniform_real_distribution<double> uniform(-1e-6, 1e-6);
            for (std::size_t k : {1, 2, 4, 5, 7})
                for (std::size_t i = 1; i <= nx; ++i)
                    for (std::size_t j = 1; j <= ny; ++j)
                        rho(i, j, k) = (i + j) % 3 == 0 ? 0.0 : uniform(generator);
            Kokkos::deep_copy(grid.chargeDensity().getView(), rho);
            Kokkos::deep_copy(grid.chargedPlanes(), 1);
            const auto potential = [&](int i, int j, std::size_t k) {
                double sum = 0.0;
                for (std::size_t a = 1; a <= nx; ++a)
                    for (std::size_t b = 1; b <= ny; ++b)
                        sum += rho(a, b, k) * coupling * dx * dy
                               * SlicePoisson::cellAveragedGreensFunction(
                                       (i - int(a)) * dx, (j - int(b)) * dy, dx, dy);
                return sum;
            };
            SlicePoisson full(nx, ny, dx, dy, 64), partial(nx, ny, dx, dy, 2);
            grid.solveTransverse(full, coupling);
            auto reference = Kokkos::create_mirror(grid.electricField().getView());
            Kokkos::deep_copy(reference, grid.electricField().getView());
            grid.solveTransverse(partial, coupling);
            const auto field = Kokkos::create_mirror_view_and_copy(
                    Kokkos::HostSpace(), grid.electricField().getView());
            double scale = 0.0, difference = 0.0;
            for (std::size_t k : {1, 2, 4, 5, 7})
                for (int i = 1; i <= int(nx); ++i)
                    for (int j = 1; j <= int(ny); ++j) {
                        const double ex =
                                -(potential(i + 1, j, k) - potential(i - 1, j, k)) / (2 * dx);
                        const double ey =
                                -(potential(i, j + 1, k) - potential(i, j - 1, k)) / (2 * dy);
                        scale      = std::max({scale, std::abs(ex), std::abs(ey)});
                        difference = std::max(
                                {difference, std::abs(field(i, j, k)[0] - ex),
                                 std::abs(field(i, j, k)[1] - ey)});
                    }
            EXPECT_LE(difference, 1e-12 * scale);
            for (std::size_t i = 0; i < field.extent(0); ++i)
                for (std::size_t j = 0; j < field.extent(1); ++j)
                    for (std::size_t k = 0; k < field.extent(2); ++k)
                        for (unsigned d = 0; d < 3; ++d)
                            ASSERT_EQ(field(i, j, k)[d], reference(i, j, k)[d]);
        }

        /// Global slice of local plane k on this rank, or -1 beyond the ends of an open path.
        int globalSlice(int k, int first, int slices, bool closed) {
            const int slice = first + k - 1;
            if (closed) return (slice + slices) % slices;
            return slice >= 0 && slice < slices ? slice : -1;
        }

        TEST_F(SliceGridTest, ChargeHalosAndFieldGhostsOnAnyRankCount) {
            constexpr std::size_t nx = 5, ny = 4, slices = 12;
            const std::size_t ranks = ippl::Comm->size();
            if (ranks > 1) {
                EXPECT_THROW(
                        SliceGrid(gridConfig({nx, ny, 2 * ranks - 1}, 1, 1, true), 1),
                        OpalException);
                auto serial               = gridConfig({nx, ny, slices}, 1, 1, false);
                serial.grid.decomposition = {false, false, false};
                EXPECT_THROW(SliceGrid(serial, 1), OpalException);
            }
            for (const bool closed : {false, true}) {
                SCOPED_TRACE(closed);
                SliceGrid grid(gridConfig({nx, ny, slices}, 1, 1, closed), 1);
                const int first = grid.firstLocalSlice(), local = int(grid.localSlices());
                std::vector<int> ghostsInto(slices, 0);
                const auto domains = grid.layout().getHostLocalDomains();
                for (std::size_t r = 0; r < domains.extent(0); ++r) {
                    for (const int k : {0, int(domains(r)[2].length()) + 1}) {
                        const int slice = globalSlice(k, domains(r)[2].first(), slices, closed);
                        if (slice >= 0) ++ghostsInto[slice];
                    }
                }
                auto rho = grid.chargeDensity().getHostMirror();
                for (std::size_t i = 0; i < rho.extent(0); ++i)
                    for (std::size_t j = 0; j < rho.extent(1); ++j)
                        for (int k = 0; k < local + 2; ++k)
                            rho(i, j, k) = transverseGhost(i, j, nx, ny) ? 1e6
                                           : k == 0 || k == local + 1    ? 1000.0 * (1 + i + 7 * j)
                                                                         : 1.0 + i + 7 * j;
                Kokkos::deep_copy(grid.chargeDensity().getView(), rho);
                Kokkos::deep_copy(grid.chargedPlanes(), 1);
                grid.foldOrExchangeChargeHalos();
                Kokkos::deep_copy(rho, grid.chargeDensity().getView());
                for (std::size_t i = 1; i <= nx; ++i)
                    for (std::size_t j = 1; j <= ny; ++j)
                        for (int k = 1; k <= local; ++k)
                            EXPECT_EQ(
                                    rho(i, j, k),
                                    (1.0 + i + 7 * j) * (1 + 1000 * ghostsInto[first + k - 1]))
                                    << i << " " << j << " " << k;
                auto field = grid.electricField().getHostMirror();
                Kokkos::deep_copy(field, Vector(0.0));
                for (std::size_t i = 1; i <= nx; ++i)
                    for (std::size_t j = 1; j <= ny; ++j)
                        for (int k = 1; k <= local; ++k)
                            field(i, j, k) = Vector(1.0 + i + 7 * j, first + k - 1, 0.0);
                Kokkos::deep_copy(grid.electricField().getView(), field);
                grid.fillFieldGhosts();
                Kokkos::deep_copy(field, grid.electricField().getView());
                for (std::size_t i = 0; i < field.extent(0); ++i)
                    for (std::size_t j = 0; j < field.extent(1); ++j)
                        for (int k = 0; k < local + 2; ++k) {
                            const int slice = globalSlice(k, first, slices, closed);
                            const bool zero = transverseGhost(i, j, nx, ny) || slice < 0;
                            const Vector expected =
                                    zero ? Vector(0.0) : Vector(1.0 + i + 7 * j, slice, 0.0);
                            for (unsigned d = 0; d < 3; ++d)
                                EXPECT_EQ(field(i, j, k)[d], expected[d])
                                        << i << " " << j << " " << k;
                        }
            }
        }

        template <class View>
        auto hostCopy(const View& view) {
            auto host = Kokkos::create_mirror(Kokkos::HostSpace(), view);
            Kokkos::deep_copy(host, view);
            return host;
        }

        template <class Host>
        bool planeHoldsCharge(const Host& rho, std::size_t k) {
            for (std::size_t i = 0; i < rho.extent(0); ++i)
                for (std::size_t j = 0; j < rho.extent(1); ++j)
                    if (rho(i, j, k) != 0.0) return true;
            return false;
        }

        /// Grid work is limited to charged planes: a reused grid must equal a fresh one.
        TEST_F(SliceGridTest, ReusedGridEqualsFreshGridAndFlagsChargedPlanes) {
            constexpr std::size_t slices = 12;
            constexpr double dz          = 1.0 / slices;
            // The first and last deposits reach the ghost planes before 0 and after the length.
            const std::vector<std::vector<Vector>> deposits{
                    {{0.1, -0.05, 0.2 * dz}, {-0.2, 0.15, 0.6 * dz}},
                    {{0.1, -0.05, 0.45}, {-0.2, 0.15, 0.52}},
                    {{0.1, -0.05, 1 - 0.2 * dz}, {0.3, 0.2, 1 - 0.7 * dz}},
                    {{0.4, 0.4, 0.3}}};
            for (const bool closed : {false, true}) {
                const auto config = gridConfig({6, 5, slices}, 1, 1, closed);
                SliceGrid reused(config, 1);
                SlicePoisson poisson(6, 5, 1.0 / 6, 1.0 / 5, 4);
                for (std::size_t d = 0; d < deposits.size(); ++d) {
                    SCOPED_TRACE(::testing::Message() << "closed " << closed << ", deposit " << d);
                    SliceGrid fresh(config, 1);
                    for (SliceGrid* grid : {&reused, &fresh}) {
                        grid->clear();
                        depositAll<true>(*grid, toDevice(deposits[d]), 1.0);
                        const auto before = hostCopy(grid->chargeDensity().getView());
                        grid->foldOrExchangeChargeHalos();
                        const auto after = hostCopy(grid->chargeDensity().getView());
                        const auto flags = hostCopy(grid->chargedPlanes());
                        for (std::size_t k = 0; k < flags.extent(0); ++k)
                            EXPECT_EQ(
                                    flags(k) != 0,
                                    planeHoldsCharge(before, k) || planeHoldsCharge(after, k))
                                    << "plane " << k;
                        grid->solveTransverse(poisson, 1.0);
                        grid->fillFieldGhosts();
                    }
                    // At most two deposits share a cell and two additions commute, so the
                    // comparison does not depend on the order of the atomic adds.
                    const auto rho        = hostCopy(reused.chargeDensity().getView());
                    const auto freshRho   = hostCopy(fresh.chargeDensity().getView());
                    const auto field      = hostCopy(reused.electricField().getView());
                    const auto freshField = hostCopy(fresh.electricField().getView());
                    std::size_t differing = 0;
                    for (std::size_t i = 0; i < rho.extent(0); ++i)
                        for (std::size_t j = 0; j < rho.extent(1); ++j)
                            for (std::size_t k = 0; k < rho.extent(2); ++k) {
                                differing += rho(i, j, k) != freshRho(i, j, k);
                                for (unsigned c = 0; c < 3; ++c)
                                    differing += field(i, j, k)[c] != freshField(i, j, k)[c];
                            }
                    EXPECT_EQ(differing, 0u);
                }
            }
        }

        TEST_F(SliceGridTest, LineDensityCountsEveryDepositOnceOnAnyRankCount) {
            const int ranks = ippl::Comm->size();
            for (const bool closed : {false, true}) {
                for (int slices : {2 * ranks, 2 * ranks + 1, 2 * ranks + 3}) {
                    SCOPED_TRACE(
                            ::testing::Message() << "slices=" << slices << " closed=" << closed);
                    SliceGrid grid(gridConfig({5, 7, std::size_t(slices)}, 1, 1, closed), 1);
                    LineDensity density(grid, Mode::Open);
                    const int first = grid.firstLocalSlice();
                    auto rho        = grid.chargeDensity().getHostMirror();
                    std::vector<double> sums(slices + 2, 0.0);
                    for (std::size_t k = 0; k < rho.extent(2); ++k) {
                        double sum = 0.0;
                        for (std::size_t i = 0; i < rho.extent(0); ++i)
                            for (std::size_t j = 0; j < rho.extent(1); ++j) {
                                rho(i, j, k) =
                                        .031
                                                * (int((3 * i + 5 * j + 7 * k + ippl::Comm->rank())
                                                       % 13)
                                                   - 6)
                                        + std::sin(.13 * i - .27 * j + .37 * k);
                                sum += rho(i, j, k);
                            }
                        const int slice = globalSlice(int(k), first, slices, closed);
                        if (slice >= 0) sums[slice + 1] += sum;
                    }
                    Kokkos::deep_copy(grid.chargeDensity().getView(), rho);
                    Kokkos::deep_copy(grid.chargedPlanes(), 1);
                    std::vector<double> global(sums.size(), 0.0);
                    MPI_Allreduce(
                            sums.data(), global.data(), int(sums.size()), MPI_DOUBLE, MPI_SUM,
                            MPI_COMM_WORLD);
                    if (closed) {
                        global[0]          = global[slices];
                        global[slices + 1] = global[1];
                    }
                    const double area = 0.2 / 7, dz = 1.0 / slices;
                    double densityScale = 0.0;
                    for (double& value : global) {
                        value *= area;
                        densityScale = std::max(densityScale, std::abs(value));
                    }
                    density.update(grid);
                    const auto lambda = Kokkos::create_mirror_view_and_copy(
                            Kokkos::HostSpace(), density.lineDensity());
                    const auto gradient = Kokkos::create_mirror_view_and_copy(
                            Kokkos::HostSpace(), density.gradient());
                    // Plane sums depend on the reduction order of the backend, so two equal line
                    // densities may differ in the last bit; the gradient is compared on the scale
                    // lambda / dz even where it vanishes.
                    for (int k = 0; k < slices + 2; ++k)
                        EXPECT_NEAR(lambda(k), global[k], densityScale * 1e-12);
                    for (int k = 0; k < slices; ++k)
                        EXPECT_NEAR(
                                gradient(k), (global[k + 2] - global[k]) / (2 * dz),
                                densityScale / dz * 1e-12);
                }
            }
        }

        struct Source {
            Vector position;
            bool invalid;
        };

        /// Path coordinate that decides ownership: clamped box, seam wrapped, invalid at 0.
        double ownershipSlice(const Source& source, double length, bool closed) {
            if (source.invalid) return 0.0;
            if (source.position[2] < length) return source.position[2];
            return closed ? 0.0 : length * (1 - 1e-15);
        }

        TEST_F(SliceGridTest, MigrationMovesParticlesToTheirSlabsAndRestoresPositions) {
            const std::vector<Source> sources{
                    {Vector(0.1, 0.2, 0.0001), false},  {Vector(-0.2, 0.1, 0.2499), false},
                    {Vector(0.3, -0.4, 0.2501), false}, {Vector(2.0, -3.0, 0.5), false},
                    {Vector(-0.1, 0.4, 0.7501), false}, {Vector(0.0, 0.0, 0.9999), false},
                    {Vector(0.2, 0.2, 1.0), false},     {Vector(0.4, 0.3, 0.6), true}};
            for (const bool closed : {false, true}) {
                SCOPED_TRACE(closed);
                SliceGrid grid(gridConfig({8, 8, 16}, 1, 1, closed), 1);
                auto state = std::make_shared<BunchStateHandler>();
                ::ParticleContainer<double> particles(grid.mesh(), grid.layout());
                particles.setBunchStateHandler(state);
                particles.createParticles(ippl::Comm->rank() == 0 ? sources.size() : 0);
                auto positions = particles.R.getHostMirror();
                auto invalid   = particles.InvalidMask.getHostMirror();
                auto ids       = particles.ID.getHostMirror();
                for (std::size_t n = 0; n < particles.getLocalNum(); ++n) {
                    positions(n) = sources[n].position;
                    invalid(n)   = sources[n].invalid;
                    ids(n)       = n;
                }
                Kokkos::deep_copy(particles.R.getView(), positions);
                Kokkos::deep_copy(particles.InvalidMask.getView(), invalid);
                Kokkos::deep_copy(particles.ID.getView(), ids);
                Vectors local("local", particles.getLocalNum());
                Kokkos::deep_copy(
                        local, Kokkos::subview(
                                       particles.R.getView(),
                                       std::make_pair(std::size_t(0), particles.getLocalNum())));
                migrateToSlabs(particles, local, grid);
                const auto r = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), particles.R.getView());
                const auto id = Kokkos::create_mirror_view_and_copy(
                        Kokkos::HostSpace(), particles.ID.getView());
                std::size_t count = particles.getLocalNum(), total = 0;
                ippl::Comm->allreduce(count, total, 1, std::plus<std::size_t>());
                EXPECT_EQ(total, sources.size());
                const double dz = 1.0 / 16, lower = grid.firstLocalSlice() * dz;
                const double upper = lower + grid.localSlices() * dz;
                for (std::size_t n = 0; n < count; ++n) {
                    ASSERT_LT(std::size_t(id(n)), sources.size());
                    const Source& source = sources[id(n)];
                    for (unsigned d = 0; d < 3; ++d)
                        EXPECT_EQ(r(n)[d], source.position[d]);
                    const double s = ownershipSlice(source, 1.0, closed);
                    EXPECT_TRUE(s >= lower && s <= upper) << id(n) << " s=" << s;
                }
            }
        }

    }  // namespace
}  // namespace opalx::spacecharge
