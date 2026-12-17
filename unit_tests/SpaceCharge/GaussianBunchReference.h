/**
 * @file GaussianBunchReference.h
 * @brief Analytic lab-frame field of a moving Gaussian bunch and a quasi-random sample of the
 *        bunch, for space-charge tests.
 */

#ifndef OPALX_UNIT_TESTS_SPACE_CHARGE_GAUSSIAN_BUNCH_REFERENCE_H
#define OPALX_UNIT_TESTS_SPACE_CHARGE_GAUSSIAN_BUNCH_REFERENCE_H

#include "Ippl.h"

#include "Physics/Physics.h"
#include "VectorMath.h"

#include <cmath>
#include <cstddef>
#include <utility>

namespace opalx::test {

    using Vector     = Vector_t<double, 3>;
    using VectorView = Kokkos::View<Vector*>;

    /// A Gaussian bunch in which every particle moves along z with the same gamma.
    struct GaussianBunch {
        Vector centre    = Vector(0.0);  ///< [m]
        Vector sigma     = Vector(0.0);  ///< Lab-frame standard deviations [m].
        double charge    = 0.0;          ///< Total charge [C].
        double gamma     = 1.0;
        double direction = 1.0;  ///< +1: moves along +z; -1: along -z.
    };

    /// The source's Gaussian mirrored about the plane z = @p planeZ: same charge and gamma,
    /// centre reflected in z, velocity reversed.
    inline GaussianBunch mirrored(GaussianBunch bunch, double planeZ) {
        bunch.centre[2] = 2.0 * planeZ - bunch.centre[2];
        bunch.direction = -bunch.direction;
        return bunch;
    }

    /**
     * @brief Electric field [V/m] at @p offset from the centre of a Gaussian charge
     * @p charge at rest with standard deviations @p sigma.
     *
     * Integral form of the potential of a Gaussian, differentiated:
     * E_i = Q / (2 pi^{3/2} eps0) int_0^inf x_i / (a_i + t)
     *       exp(-sum_j x_j^2 / (a_j + t)) / sqrt(prod_j (a_j + t)) dt,  a_j = 2 sigma_j^2.
     * The trapezoidal rule in u = ln t with step @p step converges exponentially for this
     * integrand, which is analytic and decays at both ends. The range leaves out about
     * e^-28 of the integral at small t and (e^-19)^{3/2} at large t.
     */
    KOKKOS_INLINE_FUNCTION Vector gaussianRestField(
            const Vector& offset, const Vector& sigma, double charge, double step = 0.05) {
        double a[3];
        double smallest = 0.0, largest = 0.0, radius2 = 0.0;
        for (unsigned d = 0; d < 3; ++d) {
            a[d]     = 2.0 * sigma[d] * sigma[d];
            smallest = d == 0 ? a[d] : Kokkos::fmin(smallest, a[d]);
            largest  = Kokkos::fmax(largest, a[d]);
            radius2 += offset[d] * offset[d];
        }
        const double lower = Kokkos::log(smallest) - 28.0;
        const double upper = Kokkos::log(Kokkos::fmax(largest, radius2)) + 19.0;
        const int nodes    = static_cast<int>(Kokkos::ceil((upper - lower) / step));
        const double h     = (upper - lower) / nodes;
        Vector sum(0.0);
        for (int n = 0; n <= nodes; ++n) {
            const double t  = Kokkos::exp(lower + n * h);
            double exponent = 0.0;
            double product  = 1.0;
            for (unsigned d = 0; d < 3; ++d) {
                exponent += offset[d] * offset[d] / (a[d] + t);
                product *= a[d] + t;
            }
            const double weight = (n == 0 || n == nodes ? 0.5 : 1.0) * t * Kokkos::exp(-exponent)
                                  / Kokkos::sqrt(product);
            for (unsigned d = 0; d < 3; ++d) {
                sum[d] += weight * offset[d] / (a[d] + t);
            }
        }
        const double prefactor =
                charge * h / (2.0 * Physics::pi * Kokkos::sqrt(Physics::pi) * Physics::epsilon_0);
        return prefactor * sum;
    }

    /// Lab-frame E [V/m] and B [T] of @p bunch at @p position: the rest-frame field with z
    /// stretched by gamma, E_perp = gamma E'_perp, E_z = E'_z, B = v x E / c^2.
    KOKKOS_INLINE_FUNCTION void gaussianLabField(
            const Vector& position, const GaussianBunch& bunch, Vector& electric,
            Vector& magnetic) {
        const double gamma = bunch.gamma;
        const double beta  = Kokkos::sqrt(1.0 - 1.0 / (gamma * gamma));
        Vector offset      = position - bunch.centre;
        Vector sigma       = bunch.sigma;
        offset[2] *= gamma;
        sigma[2] *= gamma;
        const Vector rest           = gaussianRestField(offset, sigma, bunch.charge);
        electric                    = Vector(gamma * rest[0], gamma * rest[1], rest[2]);
        const double velocityOverC2 = bunch.direction * beta / Physics::c;
        magnetic = Vector(-velocityOverC2 * electric[1], velocityOverC2 * electric[0], 0.0);
    }

    /// Element @p index of the Halton sequence of @p base, in (0, 1) for index > 0.
    KOKKOS_INLINE_FUNCTION double radicalInverse(std::size_t index, std::size_t base) {
        double result   = 0.0;
        double fraction = 1.0 / static_cast<double>(base);
        while (index > 0) {
            result += fraction * static_cast<double>(index % base);
            index /= base;
            fraction /= static_cast<double>(base);
        }
        return result;
    }

    /// Inverse of the standard normal distribution function, by bisection.
    KOKKOS_INLINE_FUNCTION double inverseNormal(double probability) {
        double lower = -10.0, upper = 10.0;
        for (int iteration = 0; iteration < 64; ++iteration) {
            const double middle = 0.5 * (lower + upper);
            if (0.5 * Kokkos::erfc(-middle / Kokkos::sqrt(2.0)) < probability) {
                lower = middle;
            } else {
                upper = middle;
            }
        }
        return 0.5 * (lower + upper);
    }

    /// Fills the first @p count positions with a Halton sample of @p bunch (bases 2, 3, 5)
    /// and the momenta with beta gamma along its direction.
    inline void sampleGaussian(
            VectorView positions, VectorView momenta, std::size_t count,
            const GaussianBunch& bunch) {
        const double betaGamma = bunch.direction * std::sqrt(bunch.gamma * bunch.gamma - 1.0);
        Kokkos::parallel_for(
                "sampleGaussian", count, KOKKOS_LAMBDA(std::size_t i) {
                    const std::size_t bases[3] = {2, 3, 5};
                    Vector position;
                    for (unsigned d = 0; d < 3; ++d) {
                        position[d] =
                                bunch.centre[d]
                                + bunch.sigma[d] * inverseNormal(radicalInverse(i + 1, bases[d]));
                    }
                    positions(i) = position;
                    momenta(i)   = Vector(0.0, 0.0, betaGamma);
                });
    }

    /// Copy of the first @p count elements of @p source.
    template <typename View>
    VectorView copyOf(const View& source, std::size_t count) {
        VectorView result("copyOf", count);
        Kokkos::deep_copy(result, Kokkos::subview(source, std::make_pair(std::size_t{0}, count)));
        return result;
    }

    inline void subtract(VectorView minuend, VectorView subtrahend, VectorView difference) {
        Kokkos::parallel_for(
                "subtract", difference.extent(0),
                KOKKOS_LAMBDA(std::size_t i) { difference(i) = minuend(i) - subtrahend(i); });
    }

    /// Relative L2 errors over all particles and components, and the non-finite count.
    struct FieldError {
        double electric       = 0.0;
        double magnetic       = 0.0;
        double transverseE    = 0.0;  ///< Over E_x and E_y only.
        double longitudinalE  = 0.0;  ///< Over E_z only.
        double electricError  = 0.0;  ///< Absolute L2 error of E [V/m].
        double electricNorm   = 0.0;  ///< L2 norm of the analytic E [V/m].
        std::size_t nonFinite = 0;    ///< Non-finite components of E and B.
    };

    /// Errors of @p electric and @p magnetic at @p positions against the field of @p bunch.
    inline FieldError compareWithGaussian(
            VectorView positions, VectorView electric, VectorView magnetic,
            const GaussianBunch& bunch) {
        double errorT = 0.0, normT = 0.0, errorL = 0.0, normL = 0.0;
        double errorB = 0.0, normB = 0.0, nonFinite = 0.0;
        Kokkos::parallel_reduce(
                "compareWithGaussian", positions.extent(0),
                KOKKOS_LAMBDA(
                        std::size_t i, double& eT, double& nT, double& eL, double& nL, double& eB,
                        double& nB, double& bad) {
                    Vector expectedE, expectedB;
                    gaussianLabField(positions(i), bunch, expectedE, expectedB);
                    for (unsigned d = 0; d < 3; ++d) {
                        const double e = electric(i)[d], b = magnetic(i)[d];
                        if (!Kokkos::isfinite(e) || !Kokkos::isfinite(b)) {
                            bad += (Kokkos::isfinite(e) ? 0.0 : 1.0)
                                   + (Kokkos::isfinite(b) ? 0.0 : 1.0);
                            continue;
                        }
                        const double errorE2 = (e - expectedE[d]) * (e - expectedE[d]);
                        const double normE2  = expectedE[d] * expectedE[d];
                        if (d < 2) {
                            eT += errorE2;
                            nT += normE2;
                        } else {
                            eL += errorE2;
                            nL += normE2;
                        }
                        eB += (b - expectedB[d]) * (b - expectedB[d]);
                        nB += expectedB[d] * expectedB[d];
                    }
                },
                errorT, normT, errorL, normL, errorB, normB, nonFinite);
        FieldError result;
        result.electric      = std::sqrt((errorT + errorL) / (normT + normL));
        result.magnetic      = std::sqrt(errorB / normB);
        result.transverseE   = std::sqrt(errorT / normT);
        result.longitudinalE = std::sqrt(errorL / normL);
        result.electricError = std::sqrt(errorT + errorL);
        result.electricNorm  = std::sqrt(normT + normL);
        result.nonFinite     = static_cast<std::size_t>(nonFinite);
        return result;
    }

}  // namespace opalx::test

#endif  // OPALX_UNIT_TESTS_SPACE_CHARGE_GAUSSIAN_BUNCH_REFERENCE_H
