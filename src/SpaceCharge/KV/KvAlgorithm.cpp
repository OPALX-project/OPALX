/**
 * @file KvAlgorithm.cpp
 * @brief FIELDSOLVER TYPE=KV: the self field of a long beam that fills an ellipse evenly.
 */

#include "SpaceCharge/KV/KvAlgorithm.h"

#include "Moments/BeamMoments.h"
#include "SpaceCharge/KV/KvGradient.h"
#include "Utilities/OpalException.h"
#include "VectorMath.h"

#include <cmath>
#include <cstddef>

namespace opalx::spacecharge {
    namespace {
        /// The only beam of the run.
        KvAlgorithm::ParticleContainer& onlyBeam(
                const std::span<KvAlgorithm::ParticleContainer* const> particles) {
            if (particles.size() != 1 || particles.front() == nullptr) {
                throw OpalException(
                        "KvAlgorithm::KvAlgorithm",
                        "FIELDSOLVER TYPE=KV works with one beam only.");
            }
            return *particles.front();
        }
    }  // namespace

    KvAlgorithm::KvAlgorithm(
            const KvConfig& config, const std::span<ParticleContainer* const> particles)
        : config_m(config), particles_m(onlyBeam(particles)) {
        validateSpaceChargeConfig(config_m);
        if (particles_m.hasSpin()) {
            throw OpalException(
                    "KvAlgorithm::KvAlgorithm",
                    "FIELDSOLVER TYPE=KV does not work with POLARIZATION: it gives the particles "
                    "no magnetic self field.");
        }
    }

    SpaceChargeSolveResult KvAlgorithm::solve(const SpaceChargeSolveContext& context) {
        if (context.stepState().emissionActive) {
            throw OpalException(
                    "KvAlgorithm::solve",
                    "FIELDSOLVER TYPE=KV has a constant current and does not work with particles "
                    "that are emitted during tracking.");
        }
        const ParticleContainer::FrameScope scope(
                particles_m, context.stepState().solveFrame, true);
        if (!context.trackingActive().front() || config_m.current == 0.0) return {};

        const auto moments        = moments::compute(particles_m, moments::Moment::Spread);
        const PartData& reference = particles_m.requireReference("KvAlgorithm::solve");
        const KvGradient gradient = kvGradient(
                config_m.current, reference.getQ(), euclidean_norm(particles_m.getRefPartP()),
                moments.covariance(0, 0), moments.covariance(0, 2), moments.covariance(2, 2));
        if (moments.count() < 3 || !std::isfinite(gradient.xx + gradient.xy + gradient.yy)) {
            throw OpalException(
                    "KvAlgorithm::solve",
                    "FIELDSOLVER TYPE=KV needs at least 3 particles with a spread in both "
                    "directions across the beam.");
        }

        const auto mean    = moments.meanR();
        const auto R       = particles_m.R.getView();
        const auto E       = particles_m.E.getView();
        const auto invalid = particles_m.InvalidMask.getView();
        Kokkos::parallel_for(
                "KvAlgorithm::solve", particles_m.getLocalNum(),
                KOKKOS_LAMBDA(const std::size_t i) {
                    if (invalid(i)) return;
                    const double x = R(i)(0) - mean(0), y = R(i)(1) - mean(1);
                    E(i)(0) = gradient.xx * x + gradient.xy * y;
                    E(i)(1) = gradient.xy * x + gradient.yy * y;
                });
        Kokkos::fence();
        return {};
    }

}  // namespace opalx::spacecharge
