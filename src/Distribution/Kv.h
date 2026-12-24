#ifndef OPALX_KV_H
#define OPALX_KV_H

#include <Kokkos_Random.hpp>

#include "Distribution/SamplingBase.hpp"

/**
 * @brief The KV distribution, whose self field is linear: every projection on two of x, px, y, py
 *        fills an ellipse evenly.
 *
 * The particles lie on the surface
 * (x/SIGMAX)^2 + (px/SIGMAPX)^2 + (y/SIGMAY)^2 + (py/SIGMAPY)^2 = 4, evenly spread in the
 * coordinates divided by their sigma. z and pz are uniform within sqrt(3) SIGMAZ and
 * sqrt(3) SIGMAPZ. All sigmas are rms widths. Emission models and delayed emission are not
 * supported.
 */
class Kv : public SamplingBase {
public:
    Kv(std::shared_ptr<ParticleContainer_t> pc, const DistributionSettings& opalDist);
    Kv(std::shared_ptr<ParticleContainer_t> pc, int seed, const Vector_t<double, 3>& sigmaR,
       const Vector_t<double, 3>& sigmaP, double avrgpz = 0.0);

    void generateParticles(size_t& numberOfParticles, Vector_t<double, 3> nr) override;

private:
    void initRandomPool(int seed);

    Kokkos::Random_XorShift64_Pool<> randPool_m;
    Vector_t<double, 3> sigmaR_m, sigmaP_m;
    double avrgpz_m;
};

#endif  // OPALX_KV_H
