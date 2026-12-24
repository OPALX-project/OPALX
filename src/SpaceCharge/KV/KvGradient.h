/**
 * @file KvGradient.h
 * @brief The self field of a long beam with constant current that fills an ellipse evenly.
 */

#ifndef OPALX_SPACE_CHARGE_KV_GRADIENT_H
#define OPALX_SPACE_CHARGE_KV_GRADIENT_H

#include "Physics/Physics.h"

#include <cmath>

namespace opalx::spacecharge {

    /// The matrix A of a field (Ex, Ey) = A (x, y) that is linear from the beam centre (V/m^2).
    struct KvGradient {
        double xx = 0.0, xy = 0.0, yy = 0.0;
    };

    /**
     * @brief The self field of a KV beam: a long beam of constant current that fills an ellipse
     *        evenly.
     *
     * With the covariance C = (xx, xy; xy, yy) of the particles and d = sqrt(det C), the
     * semi-axes of the ellipse are twice the rms sizes along its axes, and inside it
     *
     *   E = I / (4 pi eps0 beta c gamma^2 D) (yy + d, -xy; -xy, xx + d) (x, y),
     *   D = (xx + d) (yy + d) - xy^2.
     *
     * For a round beam of rms size s this is I r / (8 pi eps0 beta c gamma^2 s^2). The factor
     * 1/gamma^2 holds the force of the beam's magnetic field, so the magnetic field must not be
     * applied in addition.
     *
     * @param current Beam current (A), at least 0. The field has the sign of @p charge.
     * @param charge Charge of a particle (e).
     * @param betaGamma Momentum of the beam (beta gamma).
     * @param xx, xy, yy Covariance of the positions across the beam (m^2).
     * @return NaN entries unless the covariance is positive.
     */
    inline KvGradient kvGradient(
            const double current, const double charge, const double betaGamma, const double xx,
            const double xy, const double yy) {
        const double d     = std::sqrt(xx * yy - xy * xy);
        const double gamma = std::hypot(1.0, betaGamma);
        const double scale = std::copysign(current, charge)
                             / (4.0 * Physics::pi * Physics::epsilon_0 * Physics::c * betaGamma
                                * gamma * ((xx + d) * (yy + d) - xy * xy));
        return {scale * (yy + d), -scale * xy, scale * (xx + d)};
    }

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_KV_GRADIENT_H
