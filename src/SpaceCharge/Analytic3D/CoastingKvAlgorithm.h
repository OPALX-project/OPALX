#ifndef OPALX_COASTING_KV_ALGORITHM_H
#define OPALX_COASTING_KV_ALGORITHM_H

#include "SpaceCharge/SpaceChargeAlgorithm.h"
#include "SpaceCharge/SpaceChargeConfig.h"
#include "SpaceCharge/SpaceChargeFrames.h"

namespace opalx::spacecharge {
    /** Live global-RMS transverse coasting KV force closure, one injected container.
     * In the beam-aligned solve axes let C be the central transverse spatial
     * covariance [m^2], lambda=sign(q)*I/(beta*c) [C/m]. The lab electric gradient is
     * A=lambda/(4*pi*epsilon_0)*(C+sqrt(det(C))*Id)^-1 [V/m^2].
     * With delta-r=r_perp-mean(r_perp), the reference-velocity Lorentz force is
     * represented by effective E=A*(r_perp-mean(r_perp))/gamma^2,
     * E_z=0 and B=0. For diagonal C, F_x/q=lambda*x/[4*pi*epsilon_0*gamma^2*X*(X+Y)],
     * identical to the coasting TPS kick normalization. Beta/gamma are fixed
     * species reference values. These are FORCE-EQUIVALENT fields for the existing
     * pusher, not physical self E/B diagnostics. Reconstructing physical E and B
     * adds longitudinal v_perp cross B dynamics beyond this matched 4D model.
     * Spin tracking is rejected. Small paraxial energy changes from finite
     * transverse work do not represent a longitudinal equilibrium.
     * \f[ H=\frac{\lambda}{4\pi\epsilon_0\gamma_0^2}
     *       \left(C+\sqrt{\det C}\,I_2\right)^{-1},\qquad
     *     \mathbf E_{\mathrm{eff}}=H(\mathbf r_\perp-\bar{\mathbf r}_\perp),
     *     \quad \mathbf B=0. \f]
     * This RMS closure extends the interior linear field to every sample; it is
     * not an exterior-field solver or a finite-bunch Gaussian/ellipsoid model.
     * Global unweighted moments follow the existing equal-macro-weight machinery;
     * BCHARGE and the longitudinal sample length never set the coasting density.
     * MPI moment reductions include empty ranks. Device kernels only read particles
     * and write E/B; spatial frame transforms are restored on success and exceptions.
     * No mesh deposition, migration, longitudinal force, RF or image boundaries.
     * @test TestKv checks fields, covariance rotation, sign, force scaling,
     * frame restoration, zero current and invalid configurations on one/two ranks.
     */
    class CoastingKvAlgorithm final : public SpaceChargeAlgorithm {
    public:
        CoastingKvAlgorithm(CoastingKvConfig, SpaceChargeParticleContainer&);
        bool requiresEmissionPopulation() const noexcept override { return false; }
        SpaceChargeSolveResult solve(const SpaceChargeSolveContext&) override;

    private:
        CoastingKvConfig config_m;
        SpaceChargeParticleContainer& particles_m;
    };
}  // namespace opalx::spacecharge
#endif
