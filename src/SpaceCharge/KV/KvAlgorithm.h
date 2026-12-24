/**
 * @file KvAlgorithm.h
 * @brief FIELDSOLVER TYPE=KV: the self field of a long beam that fills an ellipse evenly.
 */

#ifndef OPALX_SPACE_CHARGE_KV_ALGORITHM_H
#define OPALX_SPACE_CHARGE_KV_ALGORITHM_H

#include "PartBunch/ParticleContainer.hpp"
#include "SpaceCharge/SpaceChargeAlgorithm.h"
#include "SpaceCharge/SpaceChargeConfig.h"

#include <span>

namespace opalx::spacecharge {

    /**
     * @brief Space charge of a KV beam: constant current, evenly filled ellipse, no field along
     *        the beam.
     *
     * In the frame at the centroid with z along the mean momentum, every particle gets
     * E = kvGradient() (r - mean) and B = 0. The covariance is the one of all particles of the
     * beam, whatever their z. BCHARGE has no influence; the current is KvConfig::current.
     * @note The particles must be close together along the beam on a curved orbit and where the
     *       beam size changes, because all of them count as one cross section.
     */
    class KvAlgorithm final : public SpaceChargeAlgorithm {
    public:
        using ParticleContainer = ::ParticleContainer<double, 3>;

        /// @throws OpalException for invalid settings, more than one beam, or a beam with
        ///         POLARIZATION: the field holds no magnetic part, which the spins would see.
        KvAlgorithm(const KvConfig& config, std::span<ParticleContainer* const> particles);

        /// @throws OpalException while a source still emits, or if the particles do not fill an
        ///         ellipse: fewer than 3, or no spread in one direction across the beam.
        [[nodiscard]] SpaceChargeSolveResult solve(const SpaceChargeSolveContext& context) override;
        [[nodiscard]] SolveFrame solveFrame() const override { return SolveFrame::Centroid; }

    private:
        KvConfig config_m;
        ParticleContainer& particles_m;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_KV_ALGORITHM_H
