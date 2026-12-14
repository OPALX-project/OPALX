#include <gtest/gtest.h>

#include "Physics/Physics.h"
#include "SpaceCharge/AxisymmetricRZ/AnnularPoissonSolver.h"

#include <algorithm>
#include <cmath>

namespace opalx::spacecharge {
    namespace {
        class AnnularPoissonSolverTest : public ::testing::Test {
        protected:
            static void SetUpTestSuite() { Kokkos::initialize(); }
            static void TearDownTestSuite() { Kokkos::finalize(); }

            static auto snapshot(AnnularPoissonSolver::FieldView fields) {
                // A later solve may reuse the allocation, including on host backends.
                Kokkos::View<
                        AnnularPoissonSolver::Field*, AnnularPoissonSolver::FieldView::array_layout,
                        Kokkos::HostSpace>
                        mirror("annular test fields", fields.extent(0));
                Kokkos::deep_copy(mirror, fields);
                return mirror;
            }

            static double diskAreaIntegral(double squaredRadius, double lower, double upper) {
                // Integral of (squaredRadius - z^2)_+ over the cell in z, omitting pi.
                if (squaredRadius <= 0.0) return 0.0;
                const double edge = std::sqrt(squaredRadius);
                lower             = std::max(lower, -edge);
                upper             = std::min(upper, edge);
                if (lower >= upper) return 0.0;
                return (upper - lower)
                       * (squaredRadius - (upper * upper + upper * lower + lower * lower) / 3);
            }

            static void expectUniformSphere(std::size_t nr, std::size_t nz) {
                constexpr double radius  = 4e-3;
                constexpr double density = 1e-3;
                constexpr double zLower  = -1.25 * radius;
                const double dr          = 1.25 * radius / nr;
                const double dz          = 2.5 * radius / nz;
                Kokkos::View<double*> charges("sphere cell charges", nr * nz);
                auto host = Kokkos::create_mirror(charges);
                for (std::size_t z = 0; z < nz; ++z) {
                    const double lower = zLower + z * dz;
                    const double upper = lower + dz;
                    for (std::size_t r = 0; r < nr; ++r) {
                        const double inner = r * dr;
                        const double outer = inner + dr;
                        host(z * nr + r) =
                                density * Physics::pi
                                * (diskAreaIntegral(radius * radius - inner * inner, lower, upper)
                                   - diskAreaIntegral(
                                           radius * radius - outer * outer, lower, upper));
                    }
                }
                Kokkos::deep_copy(charges, host);

                AnnularPoissonSolver solver;
                const auto fields = snapshot(solver.solve(nr, nz, dr, dz, 0, nz, charges));
                for (std::size_t z = 0; z < nz; ++z) {
                    const double axial = zLower + (z + 0.5) * dz;
                    for (std::size_t r = 0; r < nr; ++r) {
                        const double radial = (r + 0.5) * dr;
                        if (radial * radial + axial * axial > radius * radius / 4) continue;
                        SCOPED_TRACE(
                                ::testing::Message()
                                << "nr=" << nr << ", nz=" << nz << ", r=" << r << ", z=" << z);
                        const double er = density * radial / (3 * Physics::epsilon_0);
                        const double ez = density * axial / (3 * Physics::epsilon_0);
                        // The sphere edge is represented by piecewise-constant cell averages.
                        // Allow the resulting finite-resolution error in the interior field.
                        EXPECT_NEAR(fields(z * nr + r).er, er, 2e-3 * er);
                        EXPECT_NEAR(fields(z * nr + r).ez, ez, 2e-3 * std::abs(ez));
                    }
                }
            }
        };

        TEST_F(AnnularPoissonSolverTest, UniformSphereInteriorOnIsotropicAndThinGrids) {
            expectUniformSphere(16, 32);
            expectUniformSphere(20, 80);
        }

        TEST_F(AnnularPoissonSolverTest, CathodeImageAndLocalAxialRows) {
            constexpr std::size_t nr = 12, nz = 18, sourceR = 3, sourceZ = 6, planeZ = 2;
            constexpr double dr = 1e-3, dz = 1e-3;
            constexpr double cathodeDistance = -(planeZ + 0.5) * dz;
            Kokkos::View<double*> charges("annular cell charges", nr * nz);
            auto host = Kokkos::create_mirror(charges);
            Kokkos::deep_copy(host, 0.0);
            host(sourceZ * nr + sourceR) = 1e-12;
            Kokkos::deep_copy(charges, host);

            AnnularPoissonSolver solver;
            const auto full =
                    snapshot(solver.solve(nr, nz, dr, dz, 0, nz, charges, cathodeDistance));
            for (std::size_t r = 0; r < nr; ++r) {
                const auto& field = full(planeZ * nr + r);
                EXPECT_NEAR(
                        field.er + field.imageEr, 0.0, 5e-12 * std::max(1.0, std::abs(field.er)));
                EXPECT_NEAR(
                        field.ez - field.imageEz, 0.0, 5e-12 * std::max(1.0, std::abs(field.ez)));
            }
            EXPECT_GT(std::abs(full(planeZ * nr + sourceR).imageEz), 1.0);

            constexpr std::size_t begin = sourceZ - 1, end = sourceZ + 2;
            const auto local =
                    snapshot(solver.solve(nr, nz, dr, dz, begin, end, charges, cathodeDistance));
            ASSERT_EQ(local.extent(0), (end - begin) * nr);
            for (std::size_t index = 0; index < local.extent(0); ++index) {
                const auto& reference = full(begin * nr + index);
                EXPECT_DOUBLE_EQ(local(index).er, reference.er);
                EXPECT_DOUBLE_EQ(local(index).ez, reference.ez);
                EXPECT_DOUBLE_EQ(local(index).imageEr, reference.imageEr);
                EXPECT_DOUBLE_EQ(local(index).imageEz, reference.imageEz);
            }
            const auto empty = solver.solve(nr, nz, dr, dz, end, end, charges);
            EXPECT_EQ(empty.extent(0), 0u);
        }
    }  // namespace
}  // namespace opalx::spacecharge
