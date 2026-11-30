#include "SpaceCharge/Analytic3D/CoastingKvAlgorithm.h"
#include <cmath>
#include "Moments/BeamMoments.h"
#include "Physics/Physics.h"
#include "Utilities/OpalException.h"

namespace opalx::spacecharge {
    CoastingKvAlgorithm::CoastingKvAlgorithm(
            CoastingKvConfig config, SpaceChargeParticleContainer& pc)
        : config_m(config), particles_m(pc) {
        validateSpaceChargeConfig(config_m);
        if (!pc.getReference() || !std::isfinite(pc.getReference()->getQ())
            || pc.getReference()->getQ() == 0 || !std::isfinite(pc.getReference()->getM())
            || pc.getReference()->getM() <= 0 || !std::isfinite(pc.getReference()->getP())
            || pc.getReference()->getP() <= 0)
            throw OpalException("KV", "A charged reference species is required.");
        if (pc.hasSpin())
            throw OpalException(
                    "KV",
                    "The transverse RMS force closure does not provide physical self E/B for spin "
                    "tracking.");
    }
    SpaceChargeSolveResult CoastingKvAlgorithm::solve(const SpaceChargeSolveContext& context) {
        if (context.trackingActive().size() != 1 || context.stepState().emissionActive)
            throw OpalException("KV", "Requires one instantaneously injected container.");
        if (!context.trackingActive()[0]) return {};
        auto& pc = particles_m;
        clearSelfFields(pc);
        if (config_m.current == 0) return {};
        const auto& frames = context.stepState().frames;
        enterSolveFrame(frames, pc);
        try {
            const auto moments = moments::compute(pc, moments::Moment::Spread);
            const double u     = pc.getReference()->getP() / pc.getReference()->getM();
            const double gamma = std::hypot(1., u), beta = u / gamma;
            const double xx = moments.covariance(0, 0), xy = moments.covariance(0, 2),
                         yy  = moments.covariance(2, 2);
            const double det = std::fma(xx, yy, -xy * xy);
            if (moments.count() < 3 || !std::isfinite(det) || xx <= 0 || yy <= 0 || det <= 0
                || beta <= 0)
                throw OpalException(
                        "KV",
                        "Positive-current KV requires at least three particles, positive forward "
                        "momentum and a resolved positive transverse covariance.");
            const double d = std::sqrt(det), denominator = (xx + d) * (yy + d) - xy * xy;
            const double scale = std::copysign(config_m.current, pc.getReference()->getQ())
                                 / (4 * Physics::pi * Physics::epsilon_0 * beta * Physics::c * gamma
                                    * gamma * denominator);
            const double ax = scale * (yy + d), axy = -scale * xy, ay = scale * (xx + d);
            if (!std::isfinite(ax) || !std::isfinite(axy) || !std::isfinite(ay))
                throw OpalException("KV", "Unrepresentable electric field gradient.");
            const auto r = pc.R.getView(), e = pc.E.getView(), b = pc.B.getView();
            const auto invalid = pc.InvalidMask.getView();
            const auto mean    = moments.meanR();
            Kokkos::parallel_for(
                    "KV::fields", pc.getLocalNum(), KOKKOS_LAMBDA(std::size_t i) {
                        if (invalid(i)) return;
                        const auto q    = r(i) - mean;
                        const double ex = ax * q[0] + axy * q[1], ey = axy * q[0] + ay * q[1];
                        e(i) = Vector_t<double, 3>(ex, ey, 0);
                        b(i) = Vector_t<double, 3>(0);
                    });
            Kokkos::fence();
        } catch (...) {
            leaveSolveFrame(frames, pc);
            throw;
        }
        leaveSolveFrame(frames, pc);
        return {};
    }
}  // namespace opalx::spacecharge
