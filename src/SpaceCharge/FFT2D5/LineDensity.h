/**
 * @file LineDensity.h
 * @brief Line charge density along the FFT2D5 reference path and its derivative.
 */

#ifndef OPALX_SPACE_CHARGE_FFT2D5_LINE_DENSITY_H
#define OPALX_SPACE_CHARGE_FFT2D5_LINE_DENSITY_H

#include "SpaceCharge/SpaceChargeConfig.h"

#include <Kokkos_Core.hpp>

namespace opalx::spacecharge {

    class SliceGrid;

    /**
     * @brief lambda(s) = integral of rho dx dy [C/m] per slice and d lambda / ds [C/m^2].
     *
     * Every rank holds the whole profile. update() sums the charged planes of the grid (the
     * others contribute zero), ghost planes and transverse ghost cells included, before
     * SliceGrid::foldOrExchangeChargeHalos(): a ghost plane counts for the slice it represents,
     * wrapped on a closed ring and dropped beyond the ends of an open path, so each deposited
     * weight is counted once on any number of ranks. The derivative is the centred difference; the
     * boundary values are periodic on a closed ring and zero for an open path. The longitudinal
     * field is E_s = -coupling() dlambda/ds / gamma^2 (Oeftiger and Hegglin, HB2016, MOPR025).
     */
    class LineDensity {
    public:
        using Profile = Kokkos::View<double*>;

        LineDensity(const SliceGrid& grid, FFT2D5LongitudinalFieldMode mode);

        /// Synchronises on several ranks, where the profile is summed over ranks on the host.
        /// With PIPEMODE=NONE it does nothing and the profiles stay zero.
        void update(const SliceGrid& grid);

        /// Index k + 1 is global slice k; indices 0 and slices + 1 hold the boundary values.
        [[nodiscard]] const Profile& lineDensity() const { return lineDensity_m; }
        /// Index k is global slice k.
        [[nodiscard]] const Profile& gradient() const { return gradient_m; }

        /**
         * @brief g / (4 pi eps0) [m/F] with the geometry factor g of PIPEMODE.
         *
         * Oeftiger and Hegglin (HB2016, MOPR025), Eq. (3): CIRCULAR g = 0.67 + 2 ln(r_p / r_b),
         * PLATES g = 0.67 + 2 ln(4 r_p / (pi r_b)), with r_p = min(PIPESIZEX, PIPESIZEY) / 2 (pipe
         * radius or half gap) and r_b = BEAMR; OPEN g = 6.36.
         */
        [[nodiscard]] static double coupling(const FFT2D5Config& config);

    private:
        FFT2D5LongitudinalFieldMode mode_m;
        Profile planeSums_m;
        Profile sums_m;
        Profile::host_mirror_type hostSums_m;
        Profile lineDensity_m;
        Profile gradient_m;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_FFT2D5_LINE_DENSITY_H
