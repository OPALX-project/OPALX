#include "Distribution/Kv.h"

#include "Physics/Physics.h"
#include "Utilities/OpalException.h"

#include <cmath>

Kv::Kv(std::shared_ptr<ParticleContainer_t> pc, const DistributionSettings& opalDist)
    : SamplingBase(pc, opalDist),
      sigmaR_m(opalDist.getSigmaR()),
      sigmaP_m(opalDist.getSigmaP()),
      avrgpz_m(opalDist.getAvrgpz()) {
    initRandomPool(opalDist.getSeed());
}

Kv::Kv(std::shared_ptr<ParticleContainer_t> pc, int seed, const Vector_t<double, 3>& sigmaR,
       const Vector_t<double, 3>& sigmaP, double avrgpz)
    : SamplingBase(pc), sigmaR_m(sigmaR), sigmaP_m(sigmaP), avrgpz_m(avrgpz) {
    initRandomPool(seed);
}

void Kv::initRandomPool(const int seed) {
    // Give every MPI rank an independent deterministic stream when a user seed is configured.
    const size_t rankSeed =
            seed == -1 ? 1234567 : static_cast<size_t>(seed + 100 * ippl::Comm->rank());
    randPool_m = Kokkos::Random_XorShift64_Pool<>(rankSeed);
}

void Kv::generateParticles(size_t& numberOfParticles, Vector_t<double, 3> /*nr*/) {
    if (emissionModel_m != "NONE") {
        throw OpalException(
                "Kv::generateParticles",
                "EMISSIONMODEL '" + emissionModel_m + "' is not supported for KV");
    }
    if (t0_m > 0.0) {
        throw OpalException("Kv::generateParticles", "Delayed emission is not supported for KV");
    }

    const size_t nlocal = computeLocalEmitCount(numberOfParticles);
    const size_t offset = pc_m->getLocalNum();
    pc_m->createParticles(nlocal);

    auto R                 = pc_m->R.getView();
    auto P                 = pc_m->P.getView();
    auto pool              = randPool_m;
    const auto sigmaR      = sigmaR_m;
    const auto sigmaP      = sigmaP_m;
    const auto R0          = R0_m;
    const auto P0          = P0_m;
    const double pz        = avrgpz_m;
    constexpr double twoPi = Physics::two_pi;
    const double width     = std::sqrt(3.0);

    // On the surface of a 4D sphere the share of the squared radius in the first two coordinates
    // is uniform on [0, 1], and so are the two angles on [0, 2 pi).
    Kokkos::parallel_for(
            "Kv::generateParticles", nlocal, KOKKOS_LAMBDA(const size_t j) {
                auto generator     = pool.get_state();
                const double share = generator.drand();
                const double phiX  = twoPi * generator.drand();
                const double phiY  = twoPi * generator.drand();
                const double z     = width * (2.0 * generator.drand() - 1.0);
                const double dpz   = width * (2.0 * generator.drand() - 1.0);
                pool.free_state(generator);
                const double rx = 2.0 * Kokkos::sqrt(share);
                const double ry = 2.0 * Kokkos::sqrt(1.0 - share);
                const size_t i  = offset + j;

                R(i) = Vector_t<double, 3>(
                               sigmaR[0] * rx * Kokkos::cos(phiX),
                               sigmaR[1] * ry * Kokkos::cos(phiY), sigmaR[2] * z)
                       + R0;
                P(i) = Vector_t<double, 3>(
                               sigmaP[0] * rx * Kokkos::sin(phiX),
                               sigmaP[1] * ry * Kokkos::sin(phiY), pz + sigmaP[2] * dpz)
                       + P0;
            });
    Kokkos::fence();

    fillPolarization(offset, nlocal);
    hasEmittedOnce_m = true;
}
