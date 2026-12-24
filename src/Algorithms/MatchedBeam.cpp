//
// MatchedBeam
//   The beam sizes that one turn of a RING leaves unchanged (BEAM MATCH), and the change of the
//   sampled particles to these sizes.
//
#include "Algorithms/MatchedBeam.h"

#include "Moments/BeamMoments.h"
#include "PartBunch/PartBunch.h"
#include "Physics/Physics.h"
#include "Utilities/OpalException.h"

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cstddef>
#include <optional>
#include <sstream>
#include <string>

namespace matched_beam {
    namespace {
        Matrix4 product(const Matrix4& a, const Matrix4& b) {
            Matrix4 c{};
            for (std::size_t i = 0; i < 4; ++i)
                for (std::size_t j = 0; j < 4; ++j)
                    for (std::size_t k = 0; k < 4; ++k)
                        c[i][j] += a[i][k] * b[k][j];
            return c;
        }

        Matrix4 transposed(const Matrix4& a) {
            Matrix4 t;
            for (std::size_t i = 0; i < 4; ++i)
                for (std::size_t j = 0; j < 4; ++j)
                    t[i][j] = a[j][i];
            return t;
        }

        /// The x, a, y, b part of a 6x6 matrix.
        Matrix4 transversePart(const Matrix6& r) {
            Matrix4 m;
            for (std::size_t i = 0; i < 4; ++i)
                for (std::size_t j = 0; j < 4; ++j)
                    m[i][j] = r[i][j];
            return m;
        }

        /// The inverse of @p a; empty if it is singular.
        std::optional<Matrix4> inverse(const Matrix4& a) {
            Matrix4 result;
            for (std::size_t j = 0; j < 4; ++j) {
                Vector4 unit{};
                unit[j]           = 1.0;
                const auto column = closed_orbit::solveLinear(a, unit);
                if (!column) return std::nullopt;
                for (std::size_t i = 0; i < 4; ++i)
                    result[i][j] = (*column)[i];
            }
            return result;
        }

        /**
         * @brief The lower triangular L with L L^T = @p a, for a symmetric @p a.
         * @return Empty if a pivot is not above 1e-12 of its diagonal entry: @p a is then not
         *         positive, or a coordinate follows from the others.
         */
        std::optional<Matrix4> cholesky(const Matrix4& a) {
            Matrix4 l{};
            for (std::size_t j = 0; j < 4; ++j) {
                double pivot = a[j][j];
                for (std::size_t k = 0; k < j; ++k)
                    pivot -= l[j][k] * l[j][k];
                if (!(a[j][j] > 0.0 && pivot > 1e-12 * a[j][j])) return std::nullopt;
                l[j][j] = std::sqrt(pivot);
                for (std::size_t i = j + 1; i < 4; ++i) {
                    double sum = a[i][j];
                    for (std::size_t k = 0; k < j; ++k)
                        sum -= l[i][k] * l[j][k];
                    l[i][j] = sum / l[j][j];
                }
            }
            return l;
        }
    }  // namespace

    Matrix4 periodicCovariance(
            const Matrix6& oneTurn, const closed_orbit::Optics& optics,
            const std::array<double, 2>& emittances, const double solenoid) {
        const std::string where = "matched_beam::periodicCovariance";
        if (!optics.stable) {
            throw OpalException(
                    where,
                    "The ring is unstable: small offsets from the closed orbit grow from "
                    "turn to turn, so no beam is matched to it.");
        }

        // The brackets {x, a} and {y, b} after one turn, M S M^T, must still be 1.
        const Matrix4 m = transversePart(oneTurn);
        Matrix4 s{};
        s[0][1] = s[2][3] = 1.0;
        s[1][0] = s[3][2]   = -1.0;
        s[1][3]             = solenoid;
        s[3][1]             = -solenoid;
        const Matrix4 after = product(product(m, s), transposed(m));
        for (const std::size_t i : {std::size_t(0), std::size_t(2)}) {
            if (std::abs(after[i][i + 1] - 1.0) < areaLimit) continue;
            std::ostringstream message;
            message << "One turn multiplies the phase-space area in " << (i == 0 ? "x" : "y")
                    << " by " << after[i][i + 1]
                    << " instead of 1, so the matched beam sizes would be wrong. Reduce DT; if "
                       "that does not help, the field map is too coarse for its interpolation.";
            throw OpalException(where, message.str());
        }

        Matrix4 covariance{};
        if (!optics.coupled) {
            for (std::size_t p = 0; p < 2; ++p) {
                const double beta        = optics.planes.front().beta[p];
                const double alpha       = optics.planes.front().alpha[p];
                const std::size_t i      = 2 * p;
                covariance[i][i]         = emittances[p] * beta;
                covariance[i][i + 1]     = -emittances[p] * alpha;
                covariance[i + 1][i]     = -emittances[p] * alpha;
                covariance[i + 1][i + 1] = emittances[p] * (1.0 + alpha * alpha) / beta;
            }
            return covariance;
        }

        const std::optional<Matrix4> back = inverse(m);
        const std::array<double, 2> tau{
                2.0 * std::cos(Physics::two_pi * optics.tunes[0]),
                2.0 * std::cos(Physics::two_pi * optics.tunes[1])};
        if (!back || std::abs(tau[0] - tau[1]) < 1e-6) {
            throw OpalException(
                    where,
                    "The two modes of this coupled ring have the same tune, so their "
                    "emittances do not give the beam sizes.");
        }
        for (std::size_t k = 0; k < 2; ++k) {
            // eps_k J_k S^T with J_k = (M - M^-1) P_k / (2 sin mu_k).
            const double other = tau[1 - k];
            Matrix4 difference, projection;
            for (std::size_t i = 0; i < 4; ++i)
                for (std::size_t j = 0; j < 4; ++j) {
                    difference[i][j] = m[i][j] - (*back)[i][j];
                    projection[i][j] =
                            (m[i][j] + (*back)[i][j] - (i == j ? other : 0.0)) / (tau[k] - other);
                }
            const Matrix4 mode    = product(product(difference, projection), transposed(s));
            const double sign     = mode[0][0] + mode[2][2] > 0.0 ? 1.0 : -1.0;
            const double twiceSin = std::sqrt(4.0 - tau[k] * tau[k]);
            for (std::size_t i = 0; i < 4; ++i)
                for (std::size_t j = 0; j < 4; ++j)
                    covariance[i][j] +=
                            emittances[k] * sign * 0.5 * (mode[i][j] + mode[j][i]) / twiceSin;
        }
        return covariance;
    }

    Matrix4 covarianceAt(
            const Matrix6& r, const Matrix4& periodic, const Vector4& dispersion,
            const double deltaSpread) {
        const Matrix4 r4   = transversePart(r);
        Matrix4 covariance = product(product(r4, periodic), transposed(r4));
        if (deltaSpread > 0.0) {
            for (std::size_t i = 0; i < 4; ++i)
                for (std::size_t j = 0; j < 4; ++j)
                    covariance[i][j] += dispersion[i] * dispersion[j] * deltaSpread * deltaSpread;
        }
        return covariance;
    }

    ParticleMap particleMap(const Matrix<5>& sampled, const Matrix4& target, const Vector4& perPz) {
        // 1. The covariance of u without the part that goes with pz.
        Vector4 sampledPerPz{};
        Matrix4 rest;
        for (std::size_t i = 0; i < 4; ++i)
            if (sampled[4][4] > 0.0) sampledPerPz[i] = sampled[i][4] / sampled[4][4];
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j)
                rest[i][j] = sampled[i][j] - sampledPerPz[i] * sampled[j][4];

        const std::optional<Matrix4> ls = cholesky(rest), lt = cholesky(target);
        if (!ls) {
            throw OpalException(
                    "matched_beam::particleMap",
                    "MATCH needs a distribution with a spread in each of x, px, y and py.");
        }
        if (!lt) {
            throw OpalException(
                    "matched_beam::particleMap", "The matched covariance is not positive.");
        }

        // 2. L_t L_s^-1; the last column takes out the sampled part that goes with pz and adds
        //    the wanted one.
        const Matrix4 a = product(*lt, *inverse(*ls));
        ParticleMap map{};
        for (std::size_t i = 0; i < 4; ++i) {
            map[i][4] = perPz[i];
            for (std::size_t j = 0; j < 4; ++j) {
                map[i][j] = a[i][j];
                map[i][4] -= a[i][j] * sampledPerPz[j];
            }
        }
        return map;
    }

    void matchParticles(
            ParticleContainer_t& pc, const Matrix4& covariance, const Vector4& dispersion,
            const double momentum, const MomentumPerZ& perZ) {
        const auto moments = opalx::moments::compute(pc, opalx::moments::Moment::Spread);
        if (moments.count() < 6) {
            throw OpalException(
                    "matched_beam::matchParticles", "MATCH needs a beam of at least 6 particles.");
        }

        // From a = px/p0 and delta = pz/p0 to px and pz.
        const Vector4 scale{1.0, momentum, 1.0, momentum};
        constexpr std::array<unsigned, 5> index{0, 1, 2, 3, 5};
        Matrix<5> sampled;
        for (std::size_t i = 0; i < 5; ++i)
            for (std::size_t j = 0; j < 5; ++j)
                sampled[i][j] = moments.covariance(index[i], index[j]);
        Matrix4 target;
        Vector4 perPz;
        for (std::size_t i = 0; i < 4; ++i) {
            perPz[i] = dispersion[i] * scale[i] / momentum;
            for (std::size_t j = 0; j < 4; ++j)
                target[i][j] = covariance[i][j] * scale[i] * scale[j];
        }
        const ParticleMap map = particleMap(sampled, target, perPz);

        Kokkos::Array<Kokkos::Array<double, 5>, 4> m;
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 5; ++j)
                m[i][j] = map[i][j];
        const Kokkos::Array<double, 2> behind{perZ.behind[0], perZ.behind[1]};
        const Kokkos::Array<double, 2> ahead{perZ.ahead[0], perZ.ahead[1]};
        const auto meanR = moments.meanR();
        const auto meanP = moments.meanP();
        const auto R     = pc.R.getView();
        const auto P     = pc.P.getView();
        Kokkos::parallel_for(
                "matched_beam::matchParticles", pc.getLocalNum(),
                KOKKOS_LAMBDA(const std::size_t i) {
                    const Kokkos::Array<double, 5> u{
                            R(i)(0) - meanR(0), P(i)(0) - meanP(0), R(i)(1) - meanR(1),
                            P(i)(1) - meanP(1), P(i)(2) - meanP(2)};
                    Kokkos::Array<double, 4> v{0.0, 0.0, 0.0, 0.0};
                    for (int k = 0; k < 4; ++k)
                        for (int l = 0; l < 5; ++l)
                            v[k] += m[k][l] * u[l];
                    const double z     = R(i)(2);
                    const auto& change = z < 0.0 ? behind : ahead;
                    R(i)(0)            = meanR(0) + v[0];
                    P(i)(0)            = meanP(0) + v[1] + change[0] * z;
                    R(i)(1)            = meanR(1) + v[2];
                    P(i)(1)            = meanP(1) + v[3] + change[1] * z;
                });
        Kokkos::fence();
    }
}  // namespace matched_beam
