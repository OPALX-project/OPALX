#ifndef OPALX_KV_DISTRIBUTION_H
#define OPALX_KV_DISTRIBUTION_H

#include <Kokkos_Random.hpp>
#include "Algorithms/MatchedDistributionCovariance.h"
#include "Distribution/SamplingBase.hpp"

/** Transverse KV shell with independently prescribed uniform z and delta-pz.
 * In section coordinates xi=L*w, L*L^T=Sigma, w is uniform on |w|=2 in R4.
 * Thus E[w*w^T]=I and the transverse spatial density is uniform in its ellipse.
 * A KV shell is not a filled 4D ellipsoid or a product of two phase-space rings.
 * The inverse section-intersection Jacobian places samples at common lab time,
 * including the external magnetic-force correlation for nonzero z. Longitudinal
 * widths are RMS values [m,p/(mc)]; they do not define longitudinal equilibrium
 * or determine the coasting current. Each sample carries full local longitudinal
 * momentum U+delta-pz, as required by COF placement and the native particle pusher.
 * Part 1 uses the validated negligible-momentum-spread coasting regime; the
 * independently drawn momentum spread has no periodic dispersion correlations.
 * Finite-spread matching and population-scale boundary-refinement validation are
 * deferred to MATCH Part 2. This sampler does not choose the tracking step control.
 * Population moments are exact; a finite random sample fluctuates.
 * No cutoff, sample whitening, delayed emission or emission model is applied.
 * Sampling is a device kernel; factorization is host.
 * @test TestKv checks the shell, marginal density, covariance and section conversion.
 */
class Kv : public SamplingBase {
public:
    Kv(std::shared_ptr<ParticleContainer_t>, const MatchedDistributionCovariance::Prepared&);
    void generateParticles(std::size_t&, Vector_t<double, 3>) override;

private:
    Kokkos::Array<Kokkos::Array<double, 6>, 6> transform_m{};
    double referenceMomentum_m = 0;
    Kokkos::Random_XorShift64_Pool<> pool_m;
};
#endif
