#include "Distribution/Kv.h"
#include <cmath>
#include "Physics/Physics.h"
#include "Utilities/Options.h"

Kv::Kv(std::shared_ptr<ParticleContainer_t> pc,
       const MatchedDistributionCovariance::Prepared& prepared)
    : SamplingBase(std::move(pc)) {
    referenceMomentum_m = prepared.referenceMomentum();
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j)
            transform_m[i][j] = prepared.kvFactor()[i][j];
    const std::size_t base =
            Options::seed == -1 ? 1234567 : static_cast<std::size_t>(Options::seed);
    const std::size_t seed = base + 100 * static_cast<std::size_t>(ippl::Comm->rank());
    pool_m                 = Kokkos::Random_XorShift64_Pool<>(seed);
}

void Kv::generateParticles(std::size_t& number, Vector_t<double, 3>) {
    if (t0_m != 0 || emissionModel_m != "NONE")
        throw OpalException(
                "KV", "Only instantaneous injection with EMISSIONMODEL=NONE is supported.");
    if (hasEmittedOnce_m)
        throw OpalException("KV", "This sampler has already generated its population.");
    const auto count = computeLocalEmitCount(number), offset = pc_m->getLocalNum();
    std::size_t globalCount = 0;
    ippl::Comm->allreduce(count, globalCount, 1, std::plus<std::size_t>());
    if (globalCount != number)
        throw OpalException("KV", "Insufficient global particle capacity; no samples created.");
    pc_m->createParticles(count);
    const auto r = pc_m->R.getView(), p = pc_m->P.getView();
    const auto transform = transform_m;
    const auto r0 = R0_m, p0 = P0_m;
    const double referenceMomentum = referenceMomentum_m;
    auto pool                      = pool_m;
    constexpr double twoPi         = 2 * Physics::pi;
    Kokkos::parallel_for(
            "KV::sample", count, KOKKOS_LAMBDA(std::size_t k) {
                auto random = pool.get_state();
                // Hopf coordinates: each squared pair radius partitions a uniform [0,1].
                const double fraction = random.drand(), a = twoPi * random.drand(),
                             b  = twoPi * random.drand();
                const double rx = 2 * Kokkos::sqrt(fraction), ry = 2 * Kokkos::sqrt(1 - fraction);
                const Kokkos::Array<double, 6> w{rx * Kokkos::cos(a),    rx * Kokkos::sin(a),
                                                 ry * Kokkos::cos(b),    ry * Kokkos::sin(b),
                                                 2 * random.drand() - 1, 2 * random.drand() - 1};
                Kokkos::Array<double, 6> q{};
                for (unsigned i = 0; i < 6; ++i)
                    for (unsigned j = 0; j < 6; ++j)
                        q[i] += transform[i][j] * w[j];
                r(offset + k) = Vector_t<double, 3>(q[0], q[2], q[4]) + r0;
                p(offset + k) = Vector_t<double, 3>(q[1], q[3], q[5] + referenceMomentum) + p0;
                pool.free_state(random);
            });
    Kokkos::fence();
    fillPolarization(offset, count);
    hasEmittedOnce_m = true;
}
