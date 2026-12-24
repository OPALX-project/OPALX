#include <gtest/gtest.h>

#include "Distribution/Kv.h"
#include "PartBunch/BunchStateHandler.h"

#include <array>
#include <cmath>
#include <functional>

class KvTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        int argc    = 0;
        char** argv = nullptr;
        ippl::initialize(argc, argv);
    }

    static void TearDownTestSuite() { ippl::finalize(); }

    void SetUp() override {
        const Vector_t<int, 3> nr(16);
        const Vector_t<double, 3> rmin(-1.0);
        const Vector_t<double, 3> hr(2.0 / 16.0);
        ippl::NDIndex<3> domain;
        for (unsigned d = 0; d < 3; ++d) {
            domain[d] = ippl::Index(nr[d]);
        }
        std::array<bool, 3> decomp{true, true, true};
        Mesh_t<3> mesh(domain, hr, rmin);
        FieldLayout_t<3> layout(MPI_COMM_WORLD, domain, decomp, false);
        pc = std::make_shared<ParticleContainer_t>(mesh, layout);
        pc->setBunchStateHandler(std::make_shared<BunchStateHandler>());
    }

    std::shared_ptr<ParticleContainer_t> pc;
};

// Every particle is on the surface of the ellipsoid in x, px, y, py, the covariance is diagonal
// with the given sigmas, and the projection on x, y fills its ellipse evenly.
TEST_F(KvTest, SurfaceOfAnEllipsoid) {
    constexpr size_t total = 100000;
    const Vector_t<double, 3> sigmaR(1.0, 2.0, 3.0), sigmaP(0.1, 0.4, 0.05);
    constexpr double pz = 2.0;
    pc->allocateParticles(total + 1);
    Kv sampler(pc, 5, sigmaR, sigmaP, pz);
    size_t n = total;
    sampler.generateParticles(n, Vector_t<double, 3>(16));

    const auto R = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
    const auto P = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->P.getView());
    // Sums of the coordinates over their sigma, of their products, and the number of particles
    // inside the ellipses with 1/4 and 1/2 of the area.
    std::array<double, 6> sum{};
    std::array<double, 36> sum2{};
    std::array<double, 2> inside{};
    for (size_t i = 0; i < pc->getLocalNum(); ++i) {
        const std::array<double, 6> u{R(i)(0) / sigmaR(0), P(i)(0) / sigmaP(0),
                                      R(i)(1) / sigmaR(1), P(i)(1) / sigmaP(1),
                                      R(i)(2) / sigmaR(2), (P(i)(2) - pz) / sigmaP(2)};
        ASSERT_NEAR(u[0] * u[0] + u[1] * u[1] + u[2] * u[2] + u[3] * u[3], 4.0, 1e-12);
        ASSERT_LE(std::max(std::abs(u[4]), std::abs(u[5])), std::sqrt(3.0));
        const double radius2 = u[0] * u[0] + u[2] * u[2];
        inside[0] += radius2 < 1.0;
        inside[1] += radius2 < 2.0;
        for (size_t k = 0; k < 6; ++k) {
            sum[k] += u[k];
            for (size_t l = 0; l < 6; ++l)
                sum2[6 * k + l] += u[k] * u[l];
        }
    }
    ippl::Comm->allreduce(sum.data(), sum.size(), std::plus<double>());
    ippl::Comm->allreduce(sum2.data(), sum2.size(), std::plus<double>());
    ippl::Comm->allreduce(inside.data(), inside.size(), std::plus<double>());

    // Four times the statistical error of 1e5 particles.
    const double tolerance = 4.0 / std::sqrt(static_cast<double>(total));
    EXPECT_NEAR(inside[0] / total, 0.25, tolerance);
    EXPECT_NEAR(inside[1] / total, 0.5, tolerance);
    for (size_t k = 0; k < 6; ++k) {
        EXPECT_NEAR(sum[k] / total, 0.0, tolerance) << k;
        for (size_t l = 0; l < 6; ++l)
            EXPECT_NEAR(sum2[6 * k + l] / total, k == l ? 1.0 : 0.0, tolerance) << k << l;
    }
}
