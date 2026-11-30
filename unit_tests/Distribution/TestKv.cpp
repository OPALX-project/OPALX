#include <gtest/gtest.h>
#include <cmath>
#include <iomanip>
#include <iostream>
#include "Distribution/Kv.h"
#include "Moments/BeamMoments.h"
#include "PartBunch/BunchStateHandler.h"
#include "Physics/Physics.h"
#include "SpaceCharge/Analytic3D/CoastingKvAlgorithm.h"
#include "SpaceCharge/SpaceChargeSolver.h"
#include "Utilities/Options.h"

namespace {
    using V          = Vector_t<double, 3>;
    using Projection = Kokkos::Array<Kokkos::Array<double, 6>, 6>;

    // NVCC requires an accessible enclosing function for extended lambdas.
    // Keep these kernels outside GoogleTest's private TestBody methods.
    double localShellError(
            const ParticleContainer_t& pc, Projection g, const OneTurnMap::Matrix& sigma) {
        const auto r = pc.R.getView(), p = pc.P.getView();
        const double sx = std::sqrt(sigma[0][0]), sy = std::sqrt(sigma[2][2]);
        const double ax = sigma[1][0] / sx, bx = std::sqrt(sigma[1][1] - ax * ax);
        const double ay = sigma[3][2] / sy, by = std::sqrt(sigma[3][3] - ay * ay);
        double error = 0;
        Kokkos::parallel_reduce(
                "KV::checkShell", pc.getLocalNum(),
                KOKKOS_LAMBDA(std::size_t i, double& worst) {
                    const Kokkos::Array<double, 6> sample{r(i)[0], p(i)[0], r(i)[1],
                                                          p(i)[1], r(i)[2], p(i)[2]};
                    Kokkos::Array<double, 4> q{};
                    for (unsigned a = 0; a < 4; ++a)
                        for (unsigned b = 0; b < 6; ++b)
                            q[a] += g[a][b] * sample[b];
                    const double x = q[0] / sx, px = (q[1] - ax * x) / bx, y = q[2] / sy,
                                 py = (q[3] - ay * y) / by;
                    worst = Kokkos::max(worst, Kokkos::abs(x * x + px * px + y * y + py * py - 4));
                },
                Kokkos::Max<double>(error));
        return error;
    }

    std::size_t localSpatialRadiusCount(
            const ParticleContainer_t& pc, double sx, double sy, unsigned bin) {
        const auto r      = pc.R.getView();
        std::size_t count = 0;
        Kokkos::parallel_reduce(
                "KV::spatialRadius", pc.getLocalNum(),
                KOKKOS_LAMBDA(std::size_t i, std::size_t& sum) {
                    const double radius =
                            (r(i)[0] * r(i)[0] / (sx * sx) + r(i)[1] * r(i)[1] / (sy * sy)) / 4;
                    if (radius >= double(bin) / 10 && radius < double(bin + 1) / 10) ++sum;
                },
                count);
        return count;
    }

    class KvTest : public ::testing::Test {
    protected:
        static void SetUpTestSuite() {
            int argc    = 0;
            char** argv = nullptr;
            ippl::initialize(argc, argv);
        }
        static void TearDownTestSuite() { ippl::finalize(); }
        std::shared_ptr<ParticleContainer_t> makeParticles(bool spin = false) {
            ippl::NDIndex<3> domain;
            for (unsigned d = 0; d < 3; ++d)
                domain[d] = ippl::Index(16);
            Mesh_t<3> mesh(domain, V(.125), V(-1));
            FieldLayout_t<3> layout(MPI_COMM_WORLD, domain, std::array{true, true, true}, false);
            auto result = std::make_shared<ParticleContainer_t>(mesh, layout, spin);
            result->setBunchStateHandler(std::make_shared<BunchStateHandler>());
            result->setReference(&reference);
            return result;
        }
        void SetUp() override {
            pc = makeParticles();
            reference.setM(Physics::m_e * 1e9);
            reference.setQ(-1);
            reference.setP(4 * reference.getM());
            pc->setReference(&reference);
            source.launch.massEV           = reference.getM();
            source.launch.chargeE          = reference.getQ();
            source.launch.momentum         = V(0, 0, 4);
            source.transverseMagneticField = {0, .2};
            sigma[0][0]                    = 4e-8;
            sigma[1][1]                    = 9e-8;
            sigma[0][1] = sigma[1][0] = -2e-8;
            sigma[2][2]               = 1e-8;
            sigma[3][3]               = 16e-8;
            sigma[2][3] = sigma[3][2] = 1e-8;
            savedSeed                 = Options::seed;
            Options::seed             = 123456;
        }
        void TearDown() override {
            Options::seed = savedSeed;
            pc.reset();
        }
        PartData reference;
        ClosedOrbitOptics source;
        OneTurnMap::Matrix sigma{};
        std::shared_ptr<ParticleContainer_t> pc;
        int savedSeed;
    };
}  // namespace

TEST_F(KvTest, PopulationMomentsConvergeStatisticallyWithoutSampleWhitening) {
    const auto expected = MatchedDistributionCovariance::compute(source, sigma, 1e-5, 2e-5);
    double first = 0, last = 0;
    for (std::size_t total : {256u, 4096u, 65536u}) {
        double sum = 0;
        for (int trial = 0; trial < 4; ++trial) {
            pc = makeParticles();
            pc->allocateParticles(total + 1);
            Options::seed = 20261130 + 7919 * trial;
            Kv sampler(pc, MatchedDistributionCovariance::prepare(source, sigma, 1e-5, 2e-5));
            auto n = total;
            sampler.generateParticles(n, V(16));
            const auto measured = opalx::moments::compute(*pc, opalx::moments::Moment::Spread);
            double error        = 0;
            for (unsigned i = 0; i < 4; ++i)
                for (unsigned j = 0; j < 4; ++j)
                    error = std::hypot(
                            error, (measured.covariance(i, j) - expected[i][j])
                                           / std::sqrt(expected[i][i] * expected[j][j]));
            sum += error * error / 4;
        }
        const double rms = std::sqrt(sum) / 2;
        EXPECT_LT(rms, 6 / std::sqrt(double(total)));  // Sampling bound, no exact sample rescaling.
        if (total == 256) first = rms;
        last = rms;
        std::cout << std::setprecision(17) << "KV_SAMPLING N=" << total
                  << " trials=4 rms_error=" << rms << '\n';
    }
    EXPECT_GT(first / last, 5);  // N grows by256; asymptotic RMS error shrinks by16.
}

TEST_F(KvTest, PreparedFactorIsValidatedBeforeAllocationAndOwnsItsInputs) {
    EXPECT_EQ(pc->getLocalNum(), 0u);
    EXPECT_THROW(MatchedDistributionCovariance::prepare(source, sigma, 0, 2e-5), OpalException);
    auto invalid  = sigma;
    invalid[0][0] = -1;
    EXPECT_THROW(
            MatchedDistributionCovariance::prepare(source, invalid, 1e-5, 2e-5), OpalException);
    EXPECT_EQ(pc->getLocalNum(), 0u);
    const auto original   = sigma;
    const auto prepared   = MatchedDistributionCovariance::prepare(source, sigma, 1e-5, 2e-5);
    const auto projection = prepared.projection();
    source.transverseMagneticField = {3, 4};
    sigma[0][0] *= 2;
    pc->allocateParticles(9);
    Kv sampler(pc, prepared);
    std::size_t n = 8;
    sampler.generateParticles(n, V(16));
    EXPECT_EQ(prepared.projection(), projection);
    Projection g{};
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j)
            g[i][j] = projection[i][j];
    EXPECT_LT(localShellError(*pc, g, original), 2e-12);
}

TEST_F(KvTest, ShellUniformSpatialDensityAndSectionMoments) {
    constexpr std::size_t total = 100000;
    pc->allocateParticles(total + 1);
    Kv sampler(pc, MatchedDistributionCovariance::prepare(source, sigma, 1e-5, 2e-5));
    std::size_t n = total;
    sampler.generateParticles(n, V(16));
    const auto projection = MatchedDistributionCovariance::sectionProjection(source);
    Kokkos::Array<Kokkos::Array<double, 6>, 6> g{};
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j)
            g[i][j] = projection[i][j];
    const double sx = std::sqrt(sigma[0][0]), sy = std::sqrt(sigma[2][2]);
    double shellError = localShellError(*pc, g, sigma);
    ippl::Comm->allreduce(shellError, 1, std::greater<double>());
    EXPECT_LT(shellError, 1e-12);
    const auto expected = MatchedDistributionCovariance::compute(source, sigma, 1e-5, 2e-5);
    const auto measured = opalx::moments::compute(*pc, opalx::moments::Moment::Spread);
    EXPECT_EQ(measured.count(), total);
    EXPECT_NEAR(measured.meanP()[2], 4, 5e-7);
    double error = 0;
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j)
            error = std::hypot(
                    error, (measured.covariance(i, j) - expected[i][j])
                                   / std::sqrt(expected[i][i] * expected[j][j]));
    EXPECT_LT(error, .06);  // Joint sampling fluctuations, O(N^-1/2), not numerical acceptance.
    for (unsigned bin = 0; bin < 10; ++bin) {
        std::size_t count = localSpatialRadiusCount(*pc, sx, sy, bin);
        ippl::Comm->allreduce(count, 1, std::plus<std::size_t>());
        EXPECT_NEAR(
                double(count) / total, .1, .004);  // More than four binomial standard deviations.
    }
    EXPECT_THROW(sampler.generateParticles(n, V(16)), OpalException);
    EXPECT_THROW((MatchedDistributionCovariance::prepare(source, sigma, 0, 2e-5)), OpalException);
    auto bad  = sigma;
    bad[0][0] = -1;
    EXPECT_THROW((MatchedDistributionCovariance::prepare(source, bad, 1e-5, 2e-5)), OpalException);
}

TEST_F(KvTest, DefaultSeedSeparatesRanksAndCapacityFailureCreatesNothing) {
    Options::seed = -1;
    pc->allocateParticles(1);
    Kv sampler(pc, MatchedDistributionCovariance::prepare(source, sigma, 1e-5, 2e-5));
    std::size_t number = 10 * static_cast<std::size_t>(ippl::Comm->size());
    EXPECT_THROW(sampler.generateParticles(number, V(16)), OpalException);
    EXPECT_EQ(pc->getLocalNum(), 0u);
    number = static_cast<std::size_t>(ippl::Comm->size());
    sampler.generateParticles(number, V(16));
    ASSERT_EQ(pc->getLocalNum(), 1u);
    const auto r       = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
    const double value = r(0)[0];
    std::vector<double> samples(ippl::Comm->size());
    MPI_Allgather(&value, 1, MPI_DOUBLE, samples.data(), 1, MPI_DOUBLE, MPI_COMM_WORLD);
    for (std::size_t a = 0; a < samples.size(); ++a)
        for (std::size_t b = 0; b < a; ++b)
            EXPECT_NE(samples[a], samples[b]);
}

TEST_F(KvTest, AnalyticFieldsHaveKvNormalizationAndRestoreFramesIncludingEmptyRanks) {
    // Four symmetric samples, all on rank zero: exercise globally empty MPI ranks.
    pc->allocateParticles(4);
    pc->createParticles(ippl::Comm->rank() == 0 ? 4 : 0);
    auto r = Kokkos::create_mirror_view(pc->R.getView()),
         p = Kokkos::create_mirror_view(pc->P.getView());
    for (std::size_t i = 0; i < pc->getLocalNum(); ++i) {
        r(i) = V(i & 1 ? 2e-4 : -2e-4, i & 2 ? 1e-4 : -1e-4, 0);
        p(i) = V(0, 0, 4);
    }
    Kokkos::deep_copy(pc->R.getView(), r);
    Kokkos::deep_copy(pc->P.getView(), p);
    using namespace opalx::spacecharge;
    CoastingKvConfig config;
    config.current           = 10;
    const auto spinParticles = makeParticles(true);
    EXPECT_THROW((CoastingKvAlgorithm(config, *spinParticles)), OpalException);
    SpaceChargeSolver solver(std::make_unique<CoastingKvAlgorithm>(config, *pc), 1);
    const std::array<std::uint8_t, 1> active{1};
    SpaceChargeStepState state;
    state.mpiSize = ippl::Comm->size();
    // Use the same population-gated dispatch as ParallelTracker. Four particles
    // are below the default emission threshold, but prescribed KV current must
    // still produce the independently calculated nonzero force below.
    const auto solve = [&] {
        return solver.solveForPopulation(4, 10, [&] {
            return SpaceChargeSolveContext(active, state);
        });
    };
    EXPECT_TRUE(solve());
    const auto e = Kokkos::create_mirror(pc->E.getView());
    Kokkos::deep_copy(e, pc->E.getView());
    const auto b       = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->B.getView());
    const double gamma = std::sqrt(17.), beta = 4 / gamma;
    const double factor =
            -config.current
            / (4 * Physics::pi * Physics::epsilon_0 * beta * Physics::c * gamma * gamma);
    for (std::size_t i = 0; i < pc->getLocalNum(); ++i) {
        const double ex = factor * r(i)[0] / (2e-4 * 3e-4), ey = factor * r(i)[1] / (1e-4 * 3e-4);
        EXPECT_NEAR(e(i)[0] / ex, 1, 1e-13);
        EXPECT_NEAR(e(i)[1] / ey, 1, 1e-13);
        EXPECT_DOUBLE_EQ(e(i)[2], 0);
        EXPECT_DOUBLE_EQ(b(i)[0], 0);
        EXPECT_DOUBLE_EQ(b(i)[1], 0);
        EXPECT_DOUBLE_EQ(b(i)[2], 0);
        // Independent envelope normalization: d(pi_x)/ds = U*Sx*x.
        const double ia = 4 * Physics::pi * Physics::epsilon_0 * reference.getM() * Physics::c;
        const double k  = 2 * config.current / (ia * 4 * 4 * 4);
        EXPECT_NEAR(
                (-ex / (reference.getM() * beta)) / (4 * k * r(i)[0] / (2 * 2e-4 * 3e-4)), 1,
                1e-13);
    }
    const CoordinateSystemTrafo rotate(V(.2, .3, .4), Quaternion(std::cos(.2), 0, 0, std::sin(.2)));
    // Put the same physical distribution in rotated tracker coordinates.
    rotate.transformBunchFrom(pc->R.getView(), pc->getLocalNum());
    rotate.rotateBunchFrom(pc->P.getView(), pc->getLocalNum());
    const auto beforeR = Kokkos::create_mirror(pc->R.getView());
    const auto beforeP = Kokkos::create_mirror(pc->P.getView());
    Kokkos::deep_copy(beforeR, pc->R.getView());
    Kokkos::deep_copy(beforeP, pc->P.getView());
    state.frames = {rotate, rotate.inverted()};
    EXPECT_TRUE(solve());
    const auto afterR = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
    const auto afterP = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->P.getView());
    const auto afterE = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->E.getView());
    for (std::size_t i = 0; i < pc->getLocalNum(); ++i)
        for (unsigned d = 0; d < 3; ++d) {
            EXPECT_NEAR(afterR(i)[d], beforeR(i)[d], 1e-15);
            EXPECT_NEAR(afterP(i)[d], beforeP(i)[d], 1e-15);
            const auto expected = rotate.rotateFrom(e(i));
            EXPECT_NEAR(afterE(i)[d], expected[d], 1e-8 * std::max(1., std::abs(expected[d])));
        }
    state.emissionActive = true;
    EXPECT_THROW((void)solve(), OpalException);
    config.current = -1;
    EXPECT_THROW((CoastingKvAlgorithm(config, *pc)), OpalException);
    config.current = 0;
    CoastingKvAlgorithm zero(config, *pc);
    state.emissionActive = false;
    (void)zero.solve(SpaceChargeSolveContext(active, state));
    const auto cleared = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->E.getView());
    for (std::size_t i = 0; i < pc->getLocalNum(); ++i)
        for (unsigned d = 0; d < 3; ++d)
            EXPECT_DOUBLE_EQ(cleared(i)[d], 0);
}

TEST_F(KvTest, PositiveCurrentRejectsUnresolvedSmallPopulationInsteadOfSkippingTheForce) {
    using namespace opalx::spacecharge;
    const std::array<std::uint8_t, 1> active{1};
    for (std::size_t count : {0u, 1u, 2u, 3u}) {
        pc = makeParticles();
        pc->allocateParticles(4);
        pc->createParticles(ippl::Comm->rank() == 0 ? count : 0);
        auto r = Kokkos::create_mirror_view(pc->R.getView());
        auto p = Kokkos::create_mirror_view(pc->P.getView());
        for (std::size_t i = 0; i < pc->getLocalNum(); ++i) {
            // Even three samples cannot resolve a 2D covariance when collinear.
            r(i) = V(double(i) * .001, 0, 0);
            p(i) = V(0, 0, 4);
        }
        Kokkos::deep_copy(pc->R.getView(), r);
        Kokkos::deep_copy(pc->P.getView(), p);
        CoastingKvConfig config;
        config.current = 10;
        SpaceChargeSolver solver(std::make_unique<CoastingKvAlgorithm>(config, *pc), 1);
        try {
            (void)solver.solveForPopulation(count, 10, [&] {
                return SpaceChargeSolveContext(active, {});
            });
            ADD_FAILURE() << "Unresolved positive-current covariance was silently accepted";
        } catch (const OpalException& error) {
            EXPECT_NE(
                    error.what().find("resolved positive transverse covariance"),
                    std::string::npos);
        }
    }
}
