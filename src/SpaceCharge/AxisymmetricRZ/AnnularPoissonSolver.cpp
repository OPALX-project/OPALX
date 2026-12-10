/** @file AnnularPoissonSolver.cpp
 *  @brief Finite-annulus kernel assembly and local potential differentiation.
 *  @see \ref axisymmetric_rz_solver
 */
#include "SpaceCharge/AxisymmetricRZ/AnnularPoissonSolver.h"

#include "Physics/Physics.h"
#include "Utilities/OpalException.h"

#include <cmath>
#include <limits>
#include <string>

namespace opalx::spacecharge {
    namespace {
        using ScalarView = Kokkos::View<double*>;
        using IndexRange = Kokkos::RangePolicy<Kokkos::IndexType<std::size_t>>;

        /** @brief Borrowed Gauss–Legendre nodes and weights on the unit interval. */
        struct QuadratureRule {
            const double* points;
            const double* weights;
            int count;
        };

        /** @brief Volume-weighted angular Green function for one target and source cell. */
        struct AnnulusIntegrand {
            double targetRadius;  ///< Target centre radius in units of dr.
            double sourceIndex;   ///< Inner source radius in units of dr.
            double dr;            ///< Radial cell width [m].
            double dz;            ///< Axial cell width [m].
            double axialLag;      ///< Target axial coordinate minus source centre [m].

            /**
             * @param r Fraction of the source radial width from its inner edge.
             * @param z Fraction of the source axial width from its lower edge.
             * @return Weighted kernel in inverse metres, before Coulomb normalization.
             * @details Evaluate the elliptic integral by the arithmetic–geometric mean.
             * Computing the complementary modulus directly avoids cancellation near coincidence.
             */
            KOKKOS_INLINE_FUNCTION double operator()(double r, double z) const {
                const double sourceRadius = sourceIndex + r;
                const double deltaZ       = axialLag + (0.5 - z) * dz;
                const double distance = Kokkos::hypot((targetRadius + sourceRadius) * dr, deltaZ);

                double a = 1.0;
                double b = Kokkos::hypot((targetRadius - sourceRadius) * dr, deltaZ) / distance;
                for (int i = 0; i < 20 && a - b > 4e-16 * a; ++i) {
                    const double nextA = 0.5 * (a + b);
                    b                  = Kokkos::sqrt(a * b);
                    a                  = nextA;
                }
                // The normalized annular volume measure is r' dr' dz' / (r_center dr dz).
                return (sourceRadius / (sourceIndex + 0.5)) / (distance * a);
            }
        };

        /** @brief Apply tensor-product quadrature on a rectangle in source cell fractions.
         *  @details Signed extents allow either orientation. The absolute Jacobian gives the
         *  positive integration measure.
         */
        KOKKOS_INLINE_FUNCTION double integrateRectangle(
                const AnnulusIntegrand& integrand, const QuadratureRule& rule, double r0,
                double rExtent, double z0, double zExtent) {
            double integral = 0.0;
            for (int i = 0; i < rule.count; ++i) {
                const double r = r0 + rExtent * rule.points[i];
                for (int j = 0; j < rule.count; ++j) {
                    const double z = z0 + zExtent * rule.points[j];
                    integral += rule.weights[i] * rule.weights[j] * integrand(r, z);
                }
            }
            return integral * Kokkos::abs(rExtent * zExtent);
        }

        /** @brief Integrate the two triangles of a rectangle using a Duffy transform.
         *  @details Both triangles begin at the corner nearest the target. Squaring the
         *  Duffy radial coordinate smooths the integrable logarithmic singularity there.
         */
        KOKKOS_INLINE_FUNCTION double integrateNearCorner(
                const AnnulusIntegrand& integrand, const QuadratureRule& rule, double r0,
                double rExtent, double z0, double zExtent) {
            double integral = 0.0;
            for (int i = 0; i < rule.count; ++i) {
                const double s      = rule.points[i];
                const double u      = s * s;
                const double weight = rule.weights[i] * 2.0 * s * u;
                for (int j = 0; j < rule.count; ++j) {
                    const double v = u * rule.points[j];
                    integral += weight * rule.weights[j]
                                * (integrand(r0 + rExtent * u, z0 + zExtent * v)
                                   + integrand(r0 + rExtent * v, z0 + zExtent * u));
                }
            }
            return integral * Kokkos::abs(rExtent * zExtent);
        }

        /** @brief Resolve a near-target rectangle, including on strongly anisotropic grids.
         *  @details Start at the closest corner, at @p distance metres from the target. Use
         *  the shorter physical dimension and target distance to size the first rectangle,
         *  then integrate growing strips along the longer dimension.
         */
        KOKKOS_INLINE_FUNCTION double integrateNearTarget(
                const AnnulusIntegrand& integrand, const QuadratureRule& rule, double r0,
                double rExtent, double z0, double zExtent, double distance) {
            if (rExtent == 0.0 || zExtent == 0.0) return 0.0;

            const double radialLength = Kokkos::abs(rExtent) * integrand.dr;
            const double axialLength  = Kokkos::abs(zExtent) * integrand.dz;
            const bool splitRadial    = radialLength > axialLength;
            const double longLength   = Kokkos::max(radialLength, axialLength);
            const double nearLength = Kokkos::max(Kokkos::min(radialLength, axialLength), distance);
            double upper            = Kokkos::clamp(
                    nearLength / longLength, Kokkos::Experimental::norm_min_v<double>, 1.0);
            double result = integrateNearCorner(
                    integrand, rule, r0, splitRadial ? rExtent * upper : rExtent, z0,
                    splitRadial ? zExtent : zExtent * upper);
            while (upper < 1.0) {
                const double lower = upper;
                upper              = Kokkos::min(1.0, 2.0 * lower);
                if (splitRadial) {
                    result += integrateRectangle(
                            integrand, rule, r0 + rExtent * lower, rExtent * (upper - lower), z0,
                            zExtent);
                } else {
                    result += integrateRectangle(
                            integrand, rule, r0, rExtent, z0 + zExtent * lower,
                            zExtent * (upper - lower));
                }
            }
            return result;
        }

        /** @brief Potential per unit source cell charge [V/C] at one target centre.
         *  @details Integrate over the finite source volume with its normalized radial measure.
         *  Split near cells at the point closest to the target to isolate the possible
         *  singularity at a quadrature corner. See \ref axisymmetric_rz_solver.
         */
        KOKKOS_INLINE_FUNCTION double annularPotential(
                double targetRadius, double sourceIndex, double dr, double dz, double axialLag) {
            constexpr double points4[] = {
                    0.06943184420297371, 0.33000947820757187, 0.6699905217924281,
                    0.9305681557970262};
            constexpr double weights4[] = {
                    0.17392742256872693, 0.32607257743127305, 0.32607257743127305,
                    0.17392742256872693};
            constexpr double points8[]  = {0.01985507175123191, 0.10166676129318664,
                                           0.2372337950418355,  0.4082826787521751,
                                           0.5917173212478249,  0.7627662049581645,
                                           0.8983332387068134,  0.9801449282487681};
            constexpr double weights8[] = {0.05061426814518813, 0.11119051722668724,
                                           0.15685332293894364, 0.18134189168918099,
                                           0.18134189168918099, 0.15685332293894364,
                                           0.11119051722668724, 0.05061426814518813};

            const AnnulusIntegrand integrand{targetRadius, sourceIndex, dr, dz, axialLag};
            const double nearestR = Kokkos::clamp(targetRadius - sourceIndex, 0.0, 1.0);
            const double nearestZ = Kokkos::clamp(axialLag / dz + 0.5, 0.0, 1.0);
            const double distance = Kokkos::hypot(
                    (targetRadius - sourceIndex - nearestR) * dr, axialLag + (0.5 - nearestZ) * dz);
            constexpr double coulomb = 1.0 / (4.0 * Physics::pi * Physics::epsilon_0);
            if (distance >= 2.0 * Kokkos::max(dr, dz)) {
                return coulomb * integrateRectangle(integrand, {points4, weights4, 4}, 0, 1, 0, 1);
            }

            const QuadratureRule rule{points8, weights8, 8};
            return coulomb
                   * (integrateNearTarget(
                              integrand, rule, nearestR, -nearestR, nearestZ, -nearestZ, distance)
                      + integrateNearTarget(
                              integrand, rule, nearestR, 1.0 - nearestR, nearestZ, -nearestZ,
                              distance)
                      + integrateNearTarget(
                              integrand, rule, nearestR, -nearestR, nearestZ, 1.0 - nearestZ,
                              distance)
                      + integrateNearTarget(
                              integrand, rule, nearestR, 1.0 - nearestR, nearestZ, 1.0 - nearestZ,
                              distance));
        }

        /** @brief Queue construction of a radial-pair table on the default execution space.
         *  @details An entry at @c (targetR*lags+lag)*nr+sourceR evaluates the axial separation
         *  @c lag*dz+shift in metres. The last target radius is the outer stencil point.
         */
        void fillKernel(
                ScalarView kernel, std::size_t nr, std::size_t lags, double dr, double dz,
                double shift) {
            Kokkos::parallel_for(
                    "AnnularPoissonSolver::fillKernel", IndexRange(0, kernel.extent(0)),
                    KOKKOS_LAMBDA(std::size_t index) {
                        const std::size_t source = index % nr;
                        const std::size_t lag    = (index / nr) % lags;
                        const std::size_t target = (index / nr) / lags;
                        kernel(index)            = annularPotential(
                                static_cast<double>(target) + 0.5, static_cast<double>(source), dr,
                                dz, static_cast<double>(lag) * dz + shift);
                    });
        }

        /// Resize scratch storage when its extent changes. Subsequent kernels write all values.
        template <typename View>
        void resize(View& view, const char* label, std::size_t size) {
            if (view.extent(0) != size) {
                view = View(
                        Kokkos::view_alloc(Kokkos::WithoutInitializing, std::string(label)), size);
            }
        }

        /** @brief Compute the negative centred potential gradient at a slab-local cell.
         *  @details @p width includes the outer radial stencil point and the potential includes
         *  one additional axial row at each slab end. Even radial parity supplies the inward
         *  sample for the innermost centre at @f$r=dr/2@f$.
         */
        KOKKOS_INLINE_FUNCTION void differentiate(
                const ScalarView& potential, std::size_t r, std::size_t z, std::size_t width,
                double dr, double dz, double& er, double& ez) {
            const std::size_t lowerRadial = r == 0 ? 0 : r - 1;
            const std::size_t row         = (z + 1) * width;
            er = (potential(row + lowerRadial) - potential(row + r + 1)) / (2.0 * dr);
            ez = (potential(z * width + r) - potential((z + 2) * width + r)) / (2.0 * dz);
        }
    }  // namespace

    AnnularPoissonSolver::FieldView AnnularPoissonSolver::solve(
            std::size_t nr, std::size_t nz, double dr, double dz, std::size_t zBegin,
            std::size_t zEnd, ChargeView cellCharge, std::optional<double> cathodeDistance) {
        constexpr auto maxIndex = std::numeric_limits<std::size_t>::max();
        if (nr == 0 || nz == 0 || nr == maxIndex || nz > (maxIndex - 2) / 2
            || (nr + 1) > maxIndex / (2 * nz + 1) / nr || zBegin > zEnd || zEnd > nz
            || cellCharge.extent(0) != nr * nz || !std::isnormal(dr) || !std::isnormal(dz)
            || dr <= 0.0 || dz <= 0.0 || !std::isfinite(2.0 * (static_cast<double>(nr) + 1) * dr)
            || !std::isfinite(
                    2.0 * (static_cast<double>(nz) + 1) * dz
                    + 2.0 * std::abs(cathodeDistance.value_or(0.0)))) {
            throw OpalException(
                    "AnnularPoissonSolver::solve", "Invalid annular grid or solve range.");
        }
        if (zBegin == zEnd) return {};

        const std::size_t realLags  = nz + 1;
        const std::size_t imageLags = 2 * nz + 1;
        const std::size_t width     = nr + 1;
        const std::size_t rows      = zEnd - zBegin;
        if (nr != nr_m || nz != nz_m || dr != dr_m || dz != dz_m) {
            resize(kernel_m, "AnnularPoissonSolver::realKernel", width * realLags * nr);
            fillKernel(kernel_m, nr, realLags, dr, dz, 0.0);
            nr_m = nr;
            nz_m = nz;
            dr_m = dr;
            dz_m = dz;
            imageDistance_m.reset();
        }
        const bool hasImage = cathodeDistance.has_value();
        if (hasImage) {
            if (imageDistance_m != cathodeDistance) {
                resize(imageKernel_m, "AnnularPoissonSolver::imageKernel", width * imageLags * nr);
                fillKernel(imageKernel_m, nr, imageLags, dr, dz, 2.0 * *cathodeDistance);
                imageDistance_m = cathodeDistance;
            }
            resize(imagePotential_m, "AnnularPoissonSolver::imagePotential", width * (rows + 2));
        }
        resize(potential_m, "AnnularPoissonSolver::potential", width * (rows + 2));
        resize(fields_m, "AnnularPoissonSolver::fields", nr * rows);

        const ScalarView kernel         = kernel_m;
        const ScalarView imageKernel    = imageKernel_m;
        const ScalarView potential      = potential_m;
        const ScalarView imagePotential = imagePotential_m;
        Kokkos::parallel_for(
                "AnnularPoissonSolver::potential", IndexRange(0, potential.extent(0)),
                KOKKOS_LAMBDA(std::size_t index) {
                    const std::size_t r = index % width;
                    // Index plus one gives the stencil row behind zBegin without a signed index.
                    const std::size_t zPlusOne = zBegin + index / width;
                    double phi                 = 0.0;
                    double imagePhi            = 0.0;
                    for (std::size_t sourceZ = 0; sourceZ < nz; ++sourceZ) {
                        // Reflection turns the difference of axial centre indices into a sum.
                        const std::size_t sourcePlusOne = sourceZ + 1;
                        const std::size_t realLag       = zPlusOne > sourcePlusOne
                                                                  ? zPlusOne - sourcePlusOne
                                                                  : sourcePlusOne - zPlusOne;
                        const std::size_t realBase      = (r * realLags + realLag) * nr;
                        const std::size_t imageBase     = (r * imageLags + zPlusOne + sourceZ) * nr;
                        for (std::size_t sourceR = 0; sourceR < nr; ++sourceR) {
                            const double charge = cellCharge(sourceZ * nr + sourceR);
                            phi += charge * kernel(realBase + sourceR);
                            if (hasImage) imagePhi -= charge * imageKernel(imageBase + sourceR);
                        }
                    }
                    potential(index) = phi;
                    if (hasImage) imagePotential(index) = imagePhi;
                });

        const auto fields = fields_m;
        Kokkos::parallel_for(
                "AnnularPoissonSolver::differentiate", IndexRange(0, fields.extent(0)),
                KOKKOS_LAMBDA(std::size_t index) {
                    const std::size_t r = index % nr;
                    const std::size_t z = index / nr;
                    Field field{};
                    differentiate(potential, r, z, width, dr, dz, field.er, field.ez);
                    if (hasImage) {
                        differentiate(
                                imagePotential, r, z, width, dr, dz, field.imageEr, field.imageEz);
                    }
                    fields(index) = field;
                });
        return fields_m;
    }

}  // namespace opalx::spacecharge
