//
// Tests of the arithmetic of the closed orbit search: linear solve, landing on a plane, Newton's
// method and the optics read from transfer matrices.
//
#include <gtest/gtest.h>

#include "Algorithms/ClosedOrbitFinder.h"
#include "Physics/Physics.h"
#include "Utilities/OpalException.h"

#include <cmath>
#include <optional>
#include <string>
#include <vector>

using namespace closed_orbit;

namespace {
    /// The 2x2 one-turn matrix with phase advance @p mu and Twiss beta, alpha.
    std::array<std::array<double, 2>, 2> twiss(double mu, double beta, double alpha) {
        const double gamma = (1.0 + alpha * alpha) / beta;
        return {
                {{std::cos(mu) + alpha * std::sin(mu), beta * std::sin(mu)},
                 {-gamma * std::sin(mu), std::cos(mu) - alpha * std::sin(mu)}}};
    }

    /// A 6x6 matrix with blocks @p x and @p y and t, delta unchanged.
    Matrix6 blocks(
            const std::array<std::array<double, 2>, 2>& x,
            const std::array<std::array<double, 2>, 2>& y) {
        Matrix6 m{};
        for (size_t i = 0; i < 2; ++i)
            for (size_t j = 0; j < 2; ++j) {
                m[i][j]         = x[i][j];
                m[i + 2][j + 2] = y[i][j];
            }
        m[4][4] = m[5][5] = 1.0;
        return m;
    }

    Matrix6 unit() { return blocks({{{1, 0}, {0, 1}}}, {{{1, 0}, {0, 1}}}); }

    Matrix4 part4(const Matrix6& m) {
        Matrix4 r;
        for (size_t i = 0; i < 4; ++i)
            for (size_t j = 0; j < 4; ++j)
                r[i][j] = m[i][j];
        return r;
    }

    /// The linear map u -> a u + c.
    OneTurn linearTurn(const Matrix4& a, const Vector4& c) {
        return [a, c](const Vector4& u) -> std::optional<Vector4> {
            Vector4 end = c;
            for (size_t i = 0; i < 4; ++i)
                for (size_t j = 0; j < 4; ++j)
                    end[i] += a[i][j] * u[j];
            return end;
        };
    }
}  // namespace

TEST(ClosedOrbitFinder, SolveLinearWithPivoting) {
    // The first pivot is 0: without row swaps the elimination would divide by it.
    const Matrix4 a{{{0, 2, 1, 0}, {1, 1, 0, 0}, {0, 0, 3, 1}, {2, 0, 0, 1}}};
    const Vector4 x{0.5, -1.0, 2.0, 0.25};
    Vector4 b{};
    for (size_t i = 0; i < 4; ++i)
        for (size_t j = 0; j < 4; ++j)
            b[i] += a[i][j] * x[j];
    const auto solved = solveLinear(a, b);
    ASSERT_TRUE(solved);
    for (size_t i = 0; i < 4; ++i)
        EXPECT_NEAR((*solved)[i], x[i], 1e-14) << i;

    const Matrix4 singular{{{1, 2, 0, 0}, {2, 4, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}}};
    EXPECT_FALSE(solveLinear(singular, b));
    Matrix4 notANumber = a;
    notANumber[1][1]   = std::nan("");
    EXPECT_FALSE(solveLinear(notANumber, b));
}

TEST(ClosedOrbitFinder, SecantLandsOnThePlaneInFewTrials) {
    // The curve of the drawing on the plan page: d(h) = -0.6 + h + h^2 / 2.
    int trials          = 0;
    const auto distance = [&](double h) {
        ++trials;
        return -0.6 + h + 0.5 * h * h;
    };
    const double end = distance(1.0);
    trials           = 0;
    const double h   = findPlaneCrossing(distance, 1.0, -0.6, end, 1e-12);
    EXPECT_LE(trials, 6);
    EXPECT_NEAR(h, -1.0 + std::sqrt(2.2), 1e-12);
    EXPECT_LT(std::abs(distance(h)), 1e-12);

    // Without the curvature, the first secant is on the plane.
    trials = 0;
    EXPECT_NEAR(
            findPlaneCrossing(
                    [&](double t) {
                        return ++trials, -0.25 + t;
                    },
                    1.0, -0.25, 0.75, 1e-12),
            0.25, 1e-15);
    EXPECT_EQ(trials, 1);

    // A step that ends on the plane needs no trial.
    trials = 0;
    EXPECT_EQ(
            findPlaneCrossing(
                    [&](double t) {
                        return ++trials, t;
                    },
                    1.0, -1.0, 0.0, 1e-12),
            1.0);
    EXPECT_EQ(trials, 0);
}

TEST(ClosedOrbitFinder, SecantNeedsFewerTrialsThanBisection) {
    // A step of a particle in a curved path: d(h) = sin(h) - 0.3 on (0, 1].
    int trials          = 0;
    const auto distance = [&](double h) {
        ++trials;
        return std::sin(h) - 0.3;
    };
    const double h = findPlaneCrossing(distance, 1.0, -0.3, std::sin(1.0) - 0.3, 1e-12);
    EXPECT_NEAR(h, std::asin(0.3), 1e-12);
    EXPECT_LE(trials, 6);  // bisection needs about 40 to 1e-12
}

TEST(ClosedOrbitFinder, NewtonSolvesALinearMapInOneStep) {
    const Matrix4 a = part4(blocks(
            twiss(Physics::two_pi * 0.2, 2.0, 0.5), twiss(Physics::two_pi * 0.3, 1.0, -0.2)));
    const Vector4 c{1e-3, -2e-4, 5e-4, 1e-4};
    int turns          = 0;
    const OneTurn turn = [&, linear = linearTurn(a, c)](const Vector4& u) {
        ++turns;
        return linear(u);
    };
    const NewtonResult result = findFixedPoint(turn, {0, 0, 0, 0});
    EXPECT_EQ(result.iterations, 1u);
    EXPECT_LT(result.residual, 1e-15);
    // 1 start, 8 differences, 1 step.
    EXPECT_EQ(turns, 10);
    const auto end = turn(result.orbit);
    for (size_t i = 0; i < 4; ++i)
        EXPECT_NEAR((*end)[i], result.orbit[i], 1e-15) << i;
}

TEST(ClosedOrbitFinder, NewtonConvergesQuadraticallyOnANonlinearMap) {
    const Matrix4 a = part4(blocks(
            twiss(Physics::two_pi * 0.27, 3.0, 0.0), twiss(Physics::two_pi * 0.41, 2.0, 0.0)));
    const Vector4 c{2e-3, 0.0, -1e-3, 0.0};
    std::vector<double> residuals;
    const OneTurn turn = [&](const Vector4& u) -> std::optional<Vector4> {
        Vector4 end = *linearTurn(a, c)(u);
        end[1] += 50.0 * u[0] * u[0] - 30.0 * u[2] * u[2];  // a sextupole kick
        end[3] += -100.0 * u[0] * u[2];
        return end;
    };
    const NewtonResult result = findFixedPoint(turn, {0, 0, 0, 0});
    EXPECT_LT(result.residual, tolerance);
    EXPECT_LE(result.iterations, 5u);
    const Vector4 end = *turn(result.orbit);
    for (size_t i = 0; i < 4; ++i)
        EXPECT_NEAR(end[i], result.orbit[i], tolerance) << i;
}

TEST(ClosedOrbitFinder, NewtonHalvesAStepIntoForbiddenGround) {
    // The particle is lost for x > 4e-3, which the full first step would reach.
    const Matrix4 a    = part4(blocks(
            twiss(Physics::two_pi * 0.25, 1.0, 0.0), twiss(Physics::two_pi * 0.3, 1.0, 0.0)));
    const OneTurn turn = [&](const Vector4& u) -> std::optional<Vector4> {
        if (u[0] > 4e-3) return std::nullopt;
        Vector4 end = *linearTurn(a, {1e-2, 0, 0, 0})(u);
        end[0] -= 300.0 * u[0] * u[0];
        return end;
    };
    const NewtonResult result = findFixedPoint(turn, {0, 0, 0, 0});
    EXPECT_LT(result.residual, tolerance);
    EXPECT_LE(result.orbit[0], 4e-3);
}

TEST(ClosedOrbitFinder, NewtonRefusesATuneAtAnInteger) {
    // x: a drift, whose tune is 0; the kick c has no closed orbit.
    Matrix4 a      = part4(blocks({{{1, 2}, {0, 1}}}, twiss(1.0, 1.0, 0.0)));
    const auto run = [&] {
        findFixedPoint(linearTurn(a, {0, 1e-4, 0, 0}), {0, 0, 0, 0});
    };
    try {
        run();
        FAIL() << "no exception";
    } catch (const OpalException& error) {
        EXPECT_NE(error.what().find("singular"), std::string::npos) << error.what();
    }
}

TEST(ClosedOrbitFinder, NewtonEndsWhereAJumpStopsIt) {
    // A linear map plus a jump of 1e-8 in x at x = 1e-3, next to the closed orbit at x = 1e-3:
    // T(u) - u cannot get below the jump, which is below 1e-6.
    const Matrix4 a = part4(
            blocks(twiss(Physics::two_pi * 0.2, 1.0, 0.0), twiss(Physics::two_pi * 0.3, 1.0, 0.0)));
    Vector4 c{};
    for (size_t i = 0; i < 4; ++i)
        c[i] = (i == 0 ? 1e-3 : 0.0) - a[i][0] * 1e-3;
    const OneTurn turn = [&](const Vector4& u) -> std::optional<Vector4> {
        Vector4 end = *linearTurn(a, c)(u);
        if (u[0] > 1e-3) end[0] += 1e-8;
        return end;
    };
    const NewtonResult result = findFixedPoint(turn, {0, 0, 0, 0});
    EXPECT_NEAR(result.orbit[0], 1e-3, 1e-7);
    EXPECT_LT(result.residual, stalledTolerance);
    if (!result.converged) EXPECT_GE(result.residual, tolerance);
}

TEST(ClosedOrbitFinder, NewtonStopsIfTheStartDoesNotReturn) {
    const OneTurn lost = [](const Vector4&) -> std::optional<Vector4> {
        return std::nullopt;
    };
    EXPECT_THROW(findFixedPoint(lost, {0, 0, 0, 0}), OpalException);
}

TEST(ClosedOrbitFinder, NewtonStopsWithoutAClosedOrbit) {
    // T(u) - u is at least 5e-4 in x: there is no closed orbit.
    const OneTurn turn = [](const Vector4& u) -> std::optional<Vector4> {
        Vector4 end = u;
        end[0] += 1e-3 * (1.5 + std::sin(1e3 * u[0]));
        end[1] = 0.5 * u[1];
        end[2] = 0.5 * u[2];
        end[3] = 0.5 * u[3];
        return end;
    };
    EXPECT_THROW(findFixedPoint(turn, {0, 0, 0, 0}), OpalException);
}

TEST(ClosedOrbitFinder, OpticsOfAnUncoupledRing) {
    const double muX = Physics::two_pi * 0.31, muY = Physics::two_pi * 0.17;
    const double betaX = 4.5, alphaX = 1.27, betaY = 3.1, alphaY = -0.88;
    Matrix6 m = blocks(twiss(muX, betaX, alphaX), twiss(muY, betaY, alphaY));
    // Dispersion: a delta column chosen so that D0 = (0.7, -0.2).
    const Vector4 d0{0.7, -0.2, 0.0, 0.0};
    for (size_t i = 0; i < 2; ++i) {
        m[i][5] = d0[i];
        for (size_t j = 0; j < 2; ++j)
            m[i][5] -= m[i][j] * d0[j];
    }
    m[4][5] = 2e-8;

    // A drift of 0.8 m after the launch plane.
    const double s = 0.8;
    Matrix6 drift  = unit();
    drift[0][1] = drift[2][3] = s;

    const Optics optics = computeOptics({unit(), drift, m}, 1e-7, 2.0);
    EXPECT_TRUE(optics.stable);
    EXPECT_FALSE(optics.coupled);
    EXPECT_NEAR(optics.tunes[0], 0.31, 1e-14);
    EXPECT_NEAR(optics.tunes[1], 0.17, 1e-14);
    EXPECT_NEAR(optics.fullTunes[0], 0.31, 1e-14);
    EXPECT_NEAR(optics.fullTunes[1], 0.17, 1e-14);
    ASSERT_EQ(optics.planes.size(), 3u);
    EXPECT_NEAR(optics.planes[0].beta[0], betaX, 1e-13);
    EXPECT_NEAR(optics.planes[0].alpha[0], alphaX, 1e-13);
    EXPECT_NEAR(optics.planes[0].beta[1], betaY, 1e-13);
    EXPECT_NEAR(optics.planes[0].alpha[1], alphaY, 1e-13);
    // beta(s) = beta0 - 2 alpha0 s + gamma0 s^2, alpha(s) = alpha0 - gamma0 s.
    const double gammaX = (1 + alphaX * alphaX) / betaX;
    EXPECT_NEAR(optics.planes[1].beta[0], betaX - 2 * alphaX * s + gammaX * s * s, 1e-13);
    EXPECT_NEAR(optics.planes[1].alpha[0], alphaX - gammaX * s, 1e-13);
    EXPECT_NEAR(optics.planes[1].phase[0], std::atan2(s, betaX - s * alphaX), 1e-14);
    // Back at the launch plane after one turn.
    EXPECT_NEAR(optics.planes[2].beta[0], betaX, 1e-12);
    EXPECT_NEAR(optics.planes[2].alpha[1], alphaY, 1e-12);
    for (size_t i = 0; i < 4; ++i) {
        EXPECT_NEAR(optics.planes[0].dispersion[i], d0[i], 1e-13) << i;
        EXPECT_NEAR(optics.planes[2].dispersion[i], d0[i], 1e-13) << i;
    }
    EXPECT_NEAR(optics.planes[1].dispersion[0], d0[0] + s * d0[1], 1e-13);
    EXPECT_NEAR(optics.slipFactor, 0.2, 1e-15);
    EXPECT_NEAR(optics.momentumCompaction, 0.45, 1e-15);
}

TEST(ClosedOrbitFinder, TunesGoToThePlaneOfTheirBlock) {
    // The larger root of the quadratic belongs to y here.
    const Matrix6 m =
            blocks(twiss(Physics::two_pi * 0.4, 1.0, 0.0), twiss(Physics::two_pi * 0.1, 1.0, 0.0));
    const Optics optics = computeOptics({unit(), m}, 1.0, 1.0);
    EXPECT_NEAR(optics.tunes[0], 0.4, 1e-14);
    EXPECT_NEAR(optics.tunes[1], 0.1, 1e-14);
    // The sign of M12 tells nu from 1 - nu.
    const Matrix6 above =
            blocks(twiss(Physics::two_pi * 0.6, 1.0, 0.0), twiss(Physics::two_pi * 0.9, 1.0, 0.0));
    const Optics high = computeOptics({unit(), above}, 1.0, 1.0);
    EXPECT_NEAR(high.tunes[0], 0.6, 1e-14);
    EXPECT_NEAR(high.tunes[1], 0.9, 1e-14);
}

TEST(ClosedOrbitFinder, FullTuneFromThePhaseAlongTheRing) {
    // Ten equal cells with nu = 1.69 in y and 0.77 in x: the y phase passes 2 pi once.
    const double nuX = 0.7701, nuY = 1.6895;
    std::vector<Matrix6> matrices;
    for (int k = 0; k <= 10; ++k)
        matrices.push_back(
                blocks(twiss(Physics::two_pi * nuX * k / 10, 4.0, 0.0),
                       twiss(Physics::two_pi * nuY * k / 10, 2.0, 0.0)));
    const Optics optics = computeOptics(matrices, 1.0, 1.0);
    EXPECT_NEAR(optics.tunes[0], nuX, 1e-12);
    EXPECT_NEAR(optics.tunes[1], nuY - 1.0, 1e-12);
    EXPECT_NEAR(optics.fullTunes[0], nuX, 1e-12);
    EXPECT_NEAR(optics.fullTunes[1], nuY, 1e-12);
    for (int k = 0; k <= 10; ++k)
        EXPECT_NEAR(optics.planes[k].phase[1], Physics::two_pi * nuY * k / 10, 1e-12) << k;
}

TEST(ClosedOrbitFinder, CoupledAndUnstableRings) {
    Matrix6 coupled =
            blocks(twiss(Physics::two_pi * 0.2, 1.0, 0.0), twiss(Physics::two_pi * 0.35, 1.0, 0.0));
    // Entries as small as the rounding of many steps do not count.
    coupled[0][2] = coupled[3][1] = 1e-5;
    EXPECT_FALSE(computeOptics({unit(), coupled}, 1.0, 1.0).coupled);
    coupled[0][2] = coupled[3][1] = 1e-3;
    const Optics withCoupling     = computeOptics({unit(), coupled}, 1.0, 1.0);
    EXPECT_TRUE(withCoupling.coupled);
    EXPECT_TRUE(withCoupling.stable);
    EXPECT_NEAR(withCoupling.tunes[0], 0.2, 1e-4);
    EXPECT_NEAR(withCoupling.tunes[1], 0.35, 1e-4);
    EXPECT_TRUE(std::isnan(withCoupling.fullTunes[0]));
    EXPECT_TRUE(std::isnan(withCoupling.planes[1].beta[1]));

    // trace 3 in x: the x eigenvalues are real.
    const Matrix6 unstable = blocks({{{2, 1}, {1, 1}}}, twiss(1.0, 1.0, 0.0));
    const Optics noTunes   = computeOptics({unit(), unstable}, 1.0, 1.0);
    EXPECT_FALSE(noTunes.stable);
    EXPECT_TRUE(std::isnan(noTunes.tunes[0]));
    EXPECT_TRUE(std::isnan(noTunes.tunes[1]));
    EXPECT_TRUE(std::isnan(noTunes.planes[0].beta[0]));
}
