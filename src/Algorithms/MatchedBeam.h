//
// MatchedBeam
//   The beam sizes that one turn of a RING leaves unchanged (BEAM MATCH), and the change of the
//   sampled particles to these sizes.
//
#ifndef OPALX_MATCHED_BEAM_H
#define OPALX_MATCHED_BEAM_H

#include "Algorithms/ClosedOrbitFinder.h"
#include "PartBunch/PartBunchFwd.h"

#include <array>

namespace matched_beam {
    using closed_orbit::Matrix;
    using closed_orbit::Matrix4;
    using closed_orbit::Matrix6;
    using closed_orbit::Vector4;

    /// What a MATCH definition asks for.
    struct Request {
        /// Normalised rms emittances (m rad) of the x and the y motion; on a ring that couples x
        /// and y, of its two modes, the x-like one first (closed_orbit::Optics::tunes).
        std::array<double, 2> emittances{};
        /// Beam current (A) of the self field; 0 leaves the self field out.
        double current = 0.0;
    };

    /// The one-turn matrix may miss the condition of a static ring, that phase-space areas do not
    /// change, by this much.
    constexpr double areaLimit = 1e-2;

    /// With a current, the search ends when the covariance on the launch plane changes by less
    /// than this from one round to the next, relative to the rms sizes.
    constexpr double sizeTolerance = 1e-6;

    /// Largest number of rounds with a current.
    constexpr unsigned maxRounds = 128;

    /**
     * @brief The covariance of (x, a, y, b) on the launch plane that one turn leaves unchanged,
     *        for particles at the momentum of the closed orbit.
     *
     * Uncoupled ring, per plane with emittance eps: eps (beta, -alpha; -alpha, gamma) with
     * gamma = (1 + alpha^2) / beta.
     *
     * Coupled ring: the one-turn matrix M has two modes k with 2 cos mu_k = tau_k.
     * P_k = (M + M^-1 - tau_j) / (tau_k - tau_j), j the other mode, keeps only the part of a
     * vector in mode k, and J_k = (M - M^-1) P_k / (2 sin mu_k) takes the place of the matrix
     * (alpha, beta; -gamma, -alpha) of one plane. The covariance is the sum over k of
     * eps_k J_k S^T, with the sign of sin mu_k that makes the sizes positive. S holds the
     * brackets {x, a} = {y, b} = 1 and {a, b} = @p solenoid.
     *
     * @param oneTurn The one-turn matrix from the launch plane.
     * @param optics closed_orbit::computeOptics() of this ring.
     * @param emittances Geometric rms emittances (m rad): normalised ones over beta gamma.
     * @param solenoid q B_n / p0 (1/m), B_n the magnetic field along the closed orbit on the
     *        launch plane. a and b are the momenta of the motion, so their bracket is not 0 there.
     * @throws OpalException If the ring is unstable, if M changes phase-space areas by more than
     *         areaLimit, or if the two modes of a coupled ring have the same tune.
     */
    Matrix4 periodicCovariance(
            const Matrix6& oneTurn, const closed_orbit::Optics& optics,
            const std::array<double, 2>& emittances, double solenoid);

    /**
     * @brief The covariance of (x, a, y, b) at a plane: R C R^T + D D^T s^2.
     * @param r The transfer matrix R from the launch plane to the plane.
     * @param periodic periodicCovariance() C on the launch plane.
     * @param dispersion The dispersion D at the plane.
     * @param deltaSpread The rms s of delta = dp/p0.
     */
    Matrix4 covarianceAt(
            const Matrix6& r, const Matrix4& periodic, const Vector4& dispersion,
            double deltaSpread);

    /// The linear map (x, px, y, py, pz) -> (x, px, y, py) of deviations from the mean.
    using ParticleMap = std::array<std::array<double, 5>, 4>;

    /**
     * @brief The map that gives particles the covariance @p target around the line
     *        u = @p perPz pz.
     *
     * With u = (x, px, y, py) and the sampled covariances C_uu, C_uz (with pz) and C_zz: the part
     * of u that goes with pz, (C_uz / C_zz) pz, is taken out. The rest has the covariance
     * C_uu - C_uz C_uz^T / C_zz = L_s L_s^T and becomes L_t L_s^-1 of it, @p target = L_t L_t^T.
     * Then @p perPz pz is added. pz stays as sampled.
     * @param sampled Covariance of (x, px, y, py, pz) of the particles.
     * @param target Wanted covariance of (x, px, y, py) at fixed pz.
     * @param perPz Change of (x, px, y, py) per pz: the dispersion.
     * @throws OpalException If the particles have no spread in one of x, px, y, py apart from
     *         the others, or if @p target is not positive.
     */
    ParticleMap particleMap(const Matrix<5>& sampled, const Matrix4& target, const Vector4& perPz);

    /// Change of px and py (beta gamma) per z (1/m) for particles behind the reference (z < 0)
    /// and ahead of it.
    struct MomentumPerZ {
        std::array<double, 2> behind{}, ahead{};
    };

    /**
     * @brief Give the particles of @p pc the matched sizes. Collective.
     *
     * The deviations of (x, px, y, py) from the mean become particleMap() of the sampled ones;
     * the mean, z and pz stay. So the covariance of the particles is the wanted one to rounding,
     * whatever distribution they come from and however few they are.
     *
     * The matched beam is one of particles that pass the launch plane, each at its own time, but
     * the particles start at the same time. Up to the plane they still have |z| to go, or have
     * gone that far. This changes px and py by the force on the closed orbit there: @p perZ z is
     * added. Without a field at the launch plane it is 0.
     * @param pc The container, in its reference frame.
     * @param covariance Covariance of (x, a, y, b) at fixed pz along the axes of that frame.
     * @param dispersion Dispersion of (x, a, y, b) along these axes.
     * @param momentum p0 (beta gamma).
     * @throws OpalException With fewer than 6 particles, or as particleMap().
     */
    void matchParticles(
            ParticleContainer_t& pc, const Matrix4& covariance, const Vector4& dispersion,
            double momentum, const MomentumPerZ& perZ);
}  // namespace matched_beam

#endif  // OPALX_MATCHED_BEAM_H
