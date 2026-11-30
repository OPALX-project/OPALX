#include <algorithm>
#include <array>
#include <numeric>
#include <vector>
#include "Ippl.h"
#include "SpaceCharge/FFT2D5/FFT2D5Poisson.h"
#include "Utilities/OpalException.h"
#include "gtest/gtest.h"

class FFT2D5PlanCacheTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        int argc    = 0;
        char** argv = nullptr;
        ippl::initialize(argc, argv);
    }
    static void TearDownTestSuite() { ippl::finalize(); }
};

TEST_F(FFT2D5PlanCacheTest, ArbitraryRemaindersUseBoundedLRUAndInvalidateOnResize) {
    const FFT2D5Poisson::NDIndex2_t domain{8, 10};
    FFT2D5Poisson::Mesh2_t mesh(domain, {.2, .3}, {0., 0.});
    FFT2D5Poisson::Layout2_t layout(MPI_COMM_SELF, domain, {false, false});
    FFT2D5Poisson::ScalarField2_t slice(mesh, layout);
    FFT2D5Poisson solver;
    const ippl::NDIndex<3> domain3{8, 10, 19};
    FFT2D5Poisson::Mesh3_t mesh3(domain3, {.2, .3, .4}, {0., 0., 0.});
    ippl::FieldLayout<3> layout3(MPI_COMM_SELF, domain3, {false, false, false});
    FFT2D5Poisson::ScalarField3_t density(mesh3, layout3);
    if (ippl::Comm->size() == 1)
        solver.initialiseViews(slice);
    else
        solver.validateBatchGeometry(density, {}, 16);
    solver.prepareBatchBuffers(16);
    for (int n : {16, 1, 2, 3, 1, 4})
        solver.prepareRowExecutors(n);
    EXPECT_EQ(solver.cachedRowPlanCount(), 4u);
    EXPECT_TRUE(solver.hasCachedRowPlan(16));
    EXPECT_TRUE(solver.hasCachedRowPlan(1));
    EXPECT_FALSE(solver.hasCachedRowPlan(2));
    for (int n = 1; n < 16; ++n) {
        solver.prepareRowExecutors(n);
        EXPECT_LE(solver.cachedRowPlanCount(), FFT2D5Poisson::MaxCachedRowPlans);
        EXPECT_TRUE(solver.hasCachedRowPlan(16));
    }
    EXPECT_THROW(solver.prepareRowExecutors(0), OpalException);
    EXPECT_THROW(solver.prepareRowExecutors(17), OpalException);
    solver.prepareBatchBuffers(8);
    EXPECT_EQ(solver.cachedRowPlanCount(), 0u);
    solver.prepareRowExecutors(8);
    solver.prepareRowExecutors(7);
    const FFT2D5Poisson::NDIndex2_t nextDomain{10, 6};
    FFT2D5Poisson::Mesh2_t nextMesh(nextDomain, {.17, .29}, {0., 0.});
    FFT2D5Poisson::Layout2_t nextLayout(MPI_COMM_SELF, nextDomain, {false, false});
    FFT2D5Poisson::ScalarField2_t nextSlice(nextMesh, nextLayout);
    const ippl::NDIndex<3> next3{10, 6, 19};
    FFT2D5Poisson::Mesh3_t nextMesh3(next3, {.17, .29, .4}, {0., 0., 0.});
    ippl::FieldLayout<3> nextLayout3(MPI_COMM_SELF, next3, {false, false, false});
    FFT2D5Poisson::ScalarField3_t nextDensity(nextMesh3, nextLayout3);
    if (ippl::Comm->size() == 1)
        solver.initialiseViews(nextSlice);
    else
        solver.validateBatchGeometry(nextDensity, {}, 8);
    solver.prepareBatchBuffers(8);
    EXPECT_EQ(solver.cachedRowPlanCount(), 0u);
    solver.prepareRowExecutors(8);
    EXPECT_TRUE(solver.hasCachedRowPlan(8));
}

TEST_F(FFT2D5PlanCacheTest, WarmAndEvictedPlansMatchFreshFieldsAndResetEmptySlices) {
    const ippl::NDIndex<3> domain{8, 10, 19};
    FFT2D5Poisson::Mesh3_t mesh(domain, {.2, .3, .4}, {0., 0., 0.});
    ippl::FieldLayout<3> layout(MPI_COMM_SELF, domain, {false, false, false});
    FFT2D5Poisson::ScalarField3_t rho(mesh, layout), phi(mesh, layout), freshPhi(mesh, layout);
    FFT2D5Poisson::VectorField3_t field(mesh, layout), freshField(mesh, layout);
    const FFT2D5Poisson::NDIndex2_t d2{8, 10};
    FFT2D5Poisson::Mesh2_t m2(d2, {.2, .3}, {0., 0.});
    FFT2D5Poisson::Layout2_t l2(MPI_COMM_SELF, d2, {false, false});
    FFT2D5Poisson::ScalarField2_t slice(m2, l2);
    auto source = rho.getHostMirror();
    Kokkos::deep_copy(source, 0.);
    const auto ghost = rho.getNghost();
    for (size_t z = 0; z < 19; ++z)
        for (size_t i = 0; i < 8; ++i)
            for (size_t j = 0; j < 10; ++j)
                source(i + ghost, j + ghost, z + ghost) = .03 * (1. + z) * (int(i) - int(j) + .4);
    Kokkos::deep_copy(rho.getView(), source);
    FFT2D5Poisson cached;
    if (ippl::Comm->size() == 1)
        cached.initialiseViews(slice);
    else
        cached.validateBatchGeometry(rho, {}, 16);
    for (int count : {17, 18, 17, 18, 3, 4, 5, 6, 17, 18, 0}) {
        std::vector<size_t> active(count);
        std::iota(active.begin(), active.end(), 0);
        FFT2D5Poisson fresh;
        if (ippl::Comm->size() == 1)
            fresh.initialiseViews(slice);
        else
            fresh.validateBatchGeometry(rho, {}, 16);
        Kokkos::deep_copy(field.getView(), FFT2D5Poisson::Vector3_t(123.));
        Kokkos::deep_copy(phi.getView(), 123.);
        cached.solveBatched(rho, field, active, 16, 1.7, &phi);
        fresh.solveBatched(rho, freshField, active, 16, 1.7, &freshPhi);
        auto a  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), field.getView());
        auto b  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), freshField.getView());
        auto pa = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), phi.getView());
        auto pb = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), freshPhi.getView());
        for (size_t i = 0; i < a.extent(0); ++i)
            for (size_t j = 0; j < a.extent(1); ++j)
                for (size_t k = 0; k < a.extent(2); ++k) {
                    for (unsigned d = 0; d < 3; ++d)
                        EXPECT_DOUBLE_EQ(a(i, j, k)[d], b(i, j, k)[d]);
                    EXPECT_DOUBLE_EQ(pa(i, j, k), pb(i, j, k));
                }
        EXPECT_LE(cached.cachedRowPlanCount(), FFT2D5Poisson::MaxCachedRowPlans);
    }
    auto after = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), rho.getView());
    for (size_t i = 0; i < after.extent(0); ++i)
        for (size_t j = 0; j < after.extent(1); ++j)
            for (size_t k = 0; k < after.extent(2); ++k)
                EXPECT_DOUBLE_EQ(after(i, j, k), source(i, j, k));
}
