#ifndef OPAL_MATCHED_DISTRIBUTION_COVARIANCE_H
#define OPAL_MATCHED_DISTRIBUTION_COVARIANCE_H

#include "Algorithms/ClosedOrbitOptics.h"

/** Tangent conversion from a fixed-section MATCH to common-time sampling.
 * The sampler coordinates are orbit-local (x,ux,y,uy,z,uz), in metres and p/(mc),
 * with +z along the solved momentum. SIGMAZ and SIGMAPZ prescribe the population
 * marginal widths of those local longitudinal coordinates. All input correlations
 * are replaced by the MATCH model and its required coordinate conversion.
 *
 * Let Q rotate orbit-local perturbations into the COF section and u be the
 * reference mechanical momentum there. Intersect the section using the local
 * magnetic flow: delta_t=-delta_r_z/v_z,
 * delta_r_section=delta_r-v*delta_r_z/v_z,
 * delta_u_section=delta_u-f*delta_r_z/v_z. Here
 * f/v_z=(q_e*c/E_rest)*(u cross B)/u_z; B is in tesla and E_rest in eV.
 * The 6x6 matrix G maps sampler deviations to
 * (section x,ux,y,uy, sampler z,uz). Thus, with zero prescribed model cross
 * correlations, Sigma_sample=G^-1*diag(Sigma_MATCH,sigma_z^2,sigma_uz^2)*G^-T.
 * This includes arrival-time/force correlations even at a non-field-free section.
 * It preserves the two specified longitudinal marginal widths. It does not
 * assert longitudinal equilibrium, or change the fixed-energy 4D map model.
 *
 * Part 1 does not add periodic dispersion to this covariance. With finite momentum
 * spread, a dispersive ring can therefore have nonperiodic projected transverse
 * moments despite an accurate fixed-energy 4D MATCH. The validated coasting KV
 * application uses negligible momentum spread; general finite-spread matching and
 * periodic dispersion correlations are deferred to MATCH Part 2.
 *
 * Host-only TPS/Kokkos algebra; requires an active Kokkos runtime. Value results
 * own no runtime storage. Both longitudinal widths must be positive and finite.
 */
class MatchedDistributionCovariance {
public:
    using Matrix = std::array<std::array<double, 6>, 6>;
    /** Validated sampling data, prepared before particle allocation. Gaussian
     * sampling uses covariance(); KV sampling uses kvFactor() on a radius-2
     * transverse shell and independent uniform longitudinal draws in [-1,1].
     * The latter factor includes sqrt(3) on the longitudinal columns. Values
     * own no runtime storage and cannot be constructed from unchecked matrices.
     */
    class Prepared {
    public:
        const Matrix& covariance() const { return covariance_m; }
        const Matrix& projection() const { return projection_m; }
        const Matrix& kvFactor() const { return kvFactor_m; }
        double referenceMomentum() const { return referenceMomentum_m; }

    private:
        friend class MatchedDistributionCovariance;
        Prepared(Matrix covariance, Matrix projection, Matrix kvFactor, double momentum)
            : covariance_m(covariance),
              projection_m(projection),
              kvFactor_m(kvFactor),
              referenceMomentum_m(momentum) {}
        Matrix covariance_m, projection_m, kvFactor_m;
        double referenceMomentum_m;
    };
    /// Local section-intersection Jacobian, including the reference magnetic force.
    static Matrix sectionProjection(const ClosedOrbitOptics&);
    /// Validate covariance and prepare the projection/factor once before allocation.
    static Prepared prepare(
            const ClosedOrbitOptics&, const OneTurnMap::Matrix&, double sigmaZ, double sigmaPZ);
    /// Validate SPD and return the common-time covariance; no Gaussian cutoff bias here.
    static Matrix compute(
            const ClosedOrbitOptics&, const OneTurnMap::Matrix&, double sigmaZ, double sigmaPZ);
};
#endif
