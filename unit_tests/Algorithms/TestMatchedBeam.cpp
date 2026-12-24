//
// Tests of the arithmetic of BEAM MATCH: the covariance that one turn leaves unchanged and the
// linear map that gives particles a wanted covariance. BunchReference tests use them on rings.
//
#include <gtest/gtest.h>

#include "Algorithms/ClosedOrbitFinder.h"
#include "Algorithms/MatchedBeam.h"
#include "Utilities/OpalException.h"

#include <array>
#include <cmath>
#include <string>

using namespace matched_beam;

namespace {
    using closed_orbit::Matrix;

    constexpr std::array<double, 2> emittances{2e-6, 7e-6};

    template <std::size_t N>
    Matrix<N> unit() {
        Matrix<N> m{};
        for (std::size_t i = 0; i < N; ++i)
            m[i][i] = 1.0;
        return m;
    }

    template <std::size_t N>
    Matrix<N> product(const Matrix<N>& a, const Matrix<N>& b) {
        Matrix<N> c{};
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t j = 0; j < N; ++j)
                for (std::size_t k = 0; k < N; ++k)
                    c[i][j] += a[i][k] * b[k][j];
        return c;
    }

    /// One turn with phase advances @p mu, beta x, y = 3, 8 m and alpha x, y = 0.4, -1.1; t and
    /// delta unchanged.
    Matrix6 uncoupledTurn(const std::array<double, 2>& mu) {
        const std::array<double, 2> beta{3.0, 8.0}, alpha{0.4, -1.1};
        Matrix6 m = unit<6>();
        for (std::size_t p = 0; p < 2; ++p) {
            const double c = std::cos(mu[p]), s = std::sin(mu[p]);
            m[2 * p][2 * p]         = c + alpha[p] * s;
            m[2 * p][2 * p + 1]     = beta[p] * s;
            m[2 * p + 1][2 * p]     = -(1 + alpha[p] * alpha[p]) / beta[p] * s;
            m[2 * p + 1][2 * p + 1] = c - alpha[p] * s;
        }
        return m;
    }

    /// A kick a += k y, b += k x: a thin skew quadrupole. Its inverse is the one of -k.
    Matrix6 skewKick(const double k) {
        Matrix6 m = unit<6>();
        m[1][2] = m[3][0] = k;
        return m;
    }

    /// From canonical to kinetic momenta in a field along the orbit: a += k y / 2, b -= k x / 2.
    Matrix6 toKinetic(const double k) {
        Matrix6 m = unit<6>();
        m[1][2]   = 0.5 * k;
        m[3][0]   = -0.5 * k;
        return m;
    }

    closed_orbit::Optics opticsOf(const Matrix6& m) {
        return closed_orbit::computeOptics({unit<6>(), m}, 1e-7, 1.5);
    }

    /// M C M^T, by hand.
    Matrix4 afterTurn(const Matrix6& m, const Matrix4& c) {
        Matrix4 out{};
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j)
                for (std::size_t k = 0; k < 4; ++k)
                    for (std::size_t l = 0; l < 4; ++l)
                        out[i][j] += m[i][k] * c[k][l] * m[j][l];
        return out;
    }

    void expectNear(const Matrix4& a, const Matrix4& b, const double tolerance) {
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j)
                EXPECT_NEAR(a[i][j], b[i][j], tolerance) << i << j;
    }

    /// The message of the exception @p action throws; empty if it throws none.
    template <class Action>
    std::string messageOf(const Action& action) {
        try {
            action();
        } catch (const OpalException& error) {
            return error.what();
        }
        return "";
    }
}  // namespace

TEST(MatchedBeam, UncoupledRing) {
    // The second tune is above 1/2: sin mu < 0.
    const Matrix6 m      = uncoupledTurn({1.3, 4.0});
    const Matrix4 sizes  = periodicCovariance(m, opticsOf(m), emittances, 0.0);
    const Matrix4 expect = {
            {{2e-6 * 3.0, -2e-6 * 0.4, 0, 0},
             {-2e-6 * 0.4, 2e-6 * 1.16 / 3.0, 0, 0},
             {0, 0, 7e-6 * 8.0, 7e-6 * 1.1},
             {0, 0, 7e-6 * 1.1, 7e-6 * 2.21 / 8.0}}};
    expectNear(sizes, expect, 1e-18);
    expectNear(afterTurn(m, sizes), sizes, 1e-18);
}

// A ring with a thin skew quadrupole, and the same ring seen from a plane inside a solenoid,
// where the kinetic momenta a and b have the bracket {a, b} = k. Along the motion of the modes
// the covariance has the two emittances: with J = C S^-1, det C = (e1 e2)^2 and
// tr J^2 = -2 (e1^2 + e2^2).
TEST(MatchedBeam, CoupledRing) {
    const Matrix6 m = product(skewKick(0.05), product(uncoupledTurn({1.3, 4.0}), skewKick(-0.02)));
    const closed_orbit::Optics optics = opticsOf(m);
    ASSERT_TRUE(optics.coupled && optics.stable);
    const Matrix4 sizes = periodicCovariance(m, optics, emittances, 0.0);
    expectNear(afterTurn(m, sizes), sizes, 1e-17);
    EXPECT_GT(std::abs(sizes[0][2]), 1e-7);
    for (std::size_t i = 0; i < 4; ++i)
        EXPECT_GT(sizes[i][i], 0.0);

    // J = C S^-1: columns (x, a, y, b) of C S^-1 with S^-1 = -S.
    Matrix4 j{};
    for (std::size_t i = 0; i < 4; ++i) {
        j[i][0] = sizes[i][1];
        j[i][1] = -sizes[i][0];
        j[i][2] = sizes[i][3];
        j[i][3] = -sizes[i][2];
    }
    const Matrix4 j2 = product(j, j), j4 = product(j2, j2);
    double trace2 = 0.0, trace4 = 0.0;
    for (std::size_t i = 0; i < 4; ++i) {
        trace2 += j2[i][i];
        trace4 += j4[i][i];
    }
    const double e1 = emittances[0] * emittances[0], e2 = emittances[1] * emittances[1];
    EXPECT_NEAR(trace2, -2.0 * (e1 + e2), 1e-9 * e2);
    EXPECT_NEAR(trace4, 2.0 * (e1 * e1 + e2 * e2), 1e-9 * e2 * e2);

    // For a weak kick the coupled formula goes over into the uncoupled one; what is left is
    // the x-y part of the kick, about 2e-8.
    const Matrix6 nearly      = product(skewKick(2e-4), uncoupledTurn({1.3, 4.0}));
    const Matrix6 none        = uncoupledTurn({1.3, 4.0});
    closed_orbit::Optics weak = opticsOf(nearly);
    ASSERT_TRUE(weak.coupled);
    expectNear(
            periodicCovariance(nearly, weak, emittances, 0.0),
            periodicCovariance(none, opticsOf(none), emittances, 0.0), 3e-8);

    const double k        = 0.3;
    const Matrix6 kinetic = product(toKinetic(k), product(m, toKinetic(-k)));
    expectNear(
            periodicCovariance(kinetic, opticsOf(kinetic), emittances, k),
            afterTurn(toKinetic(k), sizes), 1e-16);
}

TEST(MatchedBeam, CovarianceAtAPlane) {
    const Matrix4 start = periodicCovariance(
            uncoupledTurn({1.3, 4.0}), opticsOf(uncoupledTurn({1.3, 4.0})), emittances, 0.0);
    Matrix6 drift = unit<6>();
    drift[0][1] = drift[2][3] = 2.0;
    const Vector4 dispersion{3.0, 0.5, 0.0, 0.0};
    const Matrix4 there = covarianceAt(drift, start, dispersion, 1e-3);
    // After a drift of L: <x^2> + 2 L <x a> + L^2 <a^2>, plus the part of the momentum spread.
    EXPECT_NEAR(there[0][0], start[0][0] + 4.0 * start[0][1] + 4.0 * start[1][1] + 9e-6, 1e-18);
    EXPECT_NEAR(there[0][1], start[0][1] + 2.0 * start[1][1] + 1.5e-6, 1e-18);
    EXPECT_NEAR(there[2][2], start[2][2] + 4.0 * start[2][3] + 4.0 * start[3][3], 1e-18);
    // Without a spread the dispersion does not matter, even if there is none (integer tune).
    const Vector4 none{std::nan(""), std::nan(""), std::nan(""), std::nan("")};
    expectNear(covarianceAt(drift, start, none, 0.0), afterTurn(drift, start), 1e-18);
}

TEST(MatchedBeam, RefusesRingsWithoutMatchedBeam) {
    Matrix6 m     = uncoupledTurn({1.3, 4.0});
    m[0][0]       = 5.0;  // |trace| > 2
    m[1][0]       = (m[0][0] * m[1][1] - 1.0) / m[0][1];
    std::string s = messageOf([&] {
        periodicCovariance(m, opticsOf(m), emittances, 0.0);
    });
    EXPECT_NE(s.find("The ring is unstable"), std::string::npos) << s;

    // The y motion loses 2 % of its area, then 0.5 %.
    m = uncoupledTurn({1.3, 4.0});
    for (const std::size_t j : {2, 3})
        m[3][j] *= 0.98;
    s = messageOf([&] {
        periodicCovariance(m, opticsOf(m), emittances, 0.0);
    });
    EXPECT_NE(s.find("One turn multiplies the phase-space area in y by 0.98"), std::string::npos)
            << s;
    for (const std::size_t j : {2, 3})
        m[3][j] *= 0.995 / 0.98;
    EXPECT_NO_THROW(periodicCovariance(m, opticsOf(m), emittances, 0.0));

    // The same tune in both modes, but coupled.
    closed_orbit::Optics equal = opticsOf(product(skewKick(0.05), uncoupledTurn({1.3, 4.0})));
    equal.tunes[1]             = equal.tunes[0];
    s                          = messageOf([&] {
        periodicCovariance(
                product(skewKick(0.05), uncoupledTurn({1.3, 4.0})), equal, emittances, 0.0);
    });
    EXPECT_NE(s.find("have the same tune"), std::string::npos) << s;
}

TEST(MatchedBeam, ParticleMapGivesTheWantedCovariance) {
    // A sampled covariance L L^T of (x, px, y, py, pz) with every pair correlated.
    const Matrix<5> l = {
            {{2, 0, 0, 0, 0},
             {0.3, 1.5, 0, 0, 0},
             {-0.4, 0.2, 1, 0, 0},
             {0.1, 0.7, -0.3, 0.8, 0},
             {0.5, -0.2, 0.6, 0.1, 0.9}}};
    Matrix<5> sampled{};
    for (std::size_t i = 0; i < 5; ++i)
        for (std::size_t j = 0; j < 5; ++j)
            for (std::size_t k = 0; k < 5; ++k)
                sampled[i][j] += l[i][k] * l[j][k];
    const Matrix4 target = {{{4, -1, 0.5, 0}, {-1, 2, 0, 0.1}, {0.5, 0, 3, 1}, {0, 0.1, 1, 1}}};
    const Vector4 perPz{2.0, -0.3, 0.7, 0.0};

    const ParticleMap map = particleMap(sampled, target, perPz);
    // The covariance of the mapped (x, px, y, py), and theirs with pz.
    for (std::size_t i = 0; i < 4; ++i) {
        double withPz = 0.0;
        for (std::size_t k = 0; k < 5; ++k)
            withPz += map[i][k] * sampled[k][4];
        EXPECT_NEAR(withPz, perPz[i] * sampled[4][4], 1e-13) << i;
        for (std::size_t j = 0; j < 4; ++j) {
            double mapped = 0.0;
            for (std::size_t k = 0; k < 5; ++k)
                for (std::size_t n = 0; n < 5; ++n)
                    mapped += map[i][k] * sampled[k][n] * map[j][n];
            EXPECT_NEAR(mapped, target[i][j] + perPz[i] * perPz[j] * sampled[4][4], 1e-13)
                    << i << j;
        }
    }

    // No spread of pz: only the target counts.
    for (std::size_t i = 0; i < 5; ++i)
        sampled[i][4] = sampled[4][i] = 0.0;
    EXPECT_NO_THROW(particleMap(sampled, target, perPz));

    // No spread of py, or py that follows from x.
    for (std::size_t i = 0; i < 5; ++i)
        sampled[i][3] = sampled[3][i] = 0.0;
    EXPECT_THROW(particleMap(sampled, target, perPz), OpalException);
    for (std::size_t i = 0; i < 5; ++i)
        sampled[i][3] = 2.0 * sampled[i][0];
    for (std::size_t i = 0; i < 5; ++i)
        sampled[3][i] = 2.0 * sampled[0][i];
    EXPECT_THROW(particleMap(sampled, target, perPz), OpalException);
}
