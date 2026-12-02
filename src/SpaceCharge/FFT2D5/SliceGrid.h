/**
 * @file SliceGrid.h
 * @brief The (x, y, s) grid of FFT2D5: charge density, transverse field and their ghosts.
 */

#ifndef OPALX_SPACE_CHARGE_FFT2D5_SLICE_GRID_H
#define OPALX_SPACE_CHARGE_FFT2D5_SLICE_GRID_H

#include "Manager/datatypes.h"
#include "SpaceCharge/FFT2D5/SliceKernels.h"
#include "SpaceCharge/SpaceChargeConfig.h"

#include <array>
#include <cstddef>

namespace opalx::spacecharge {

    class SlicePoisson;

    /**
     * @brief Grid of transverse slices along the reference path, distributed in s-slabs.
     *
     * Cells are PIPESIZEX / NX x PIPESIZEY / NY x length / NZ [m]; the grid spans
     * [-PIPESIZEX / 2, PIPESIZEX / 2) x [-PIPESIZEY / 2, PIPESIZEY / 2) x [0, length). Each rank
     * owns complete transverse planes. Both fields have one ghost cell per side: field index
     * (i, j, k) is cell (i - 1, j - 1, first local slice + k - 1). The charge density is in
     * C/m^3, the field in V/m with E_s = 0.
     *
     * A solve uses the members in this order: clear(), deposits into chargeDensity(),
     * LineDensity::update(), foldOrExchangeChargeHalos(), solveTransverse(), fillFieldGhosts().
     * Work is done only on planes that hold charge: whoever writes the density sets the flags of
     * the planes it writes in chargedPlanes() (markDepositPlanes()), and the grid keeps them right
     * through the fold or halo exchange. On a closed ring the layout is periodic in all
     * directions; the transverse ghost cells are kept out of the IPPL halo exchanges so that x
     * and y stay open.
     */
    class SliceGrid {
    public:
        using Vector3     = ippl::Vector<double, 3>;
        using Mesh        = Mesh_t<3>;
        using Layout      = FieldLayout_t<3>;
        using ScalarField = Field_t<3>;
        using VectorField = VField_t<double, 3>;
        using IndexView   = Kokkos::View<int*>;

        /// Local physical slices (0 = first local slice) that contain charge.
        struct ActiveSlices {
            IndexView indices;  ///< Device view; the first count entries are valid.
            int count;
        };

        /**
         * @throws OpalException for a non-positive length, or on several ranks for missing
         *         s-slabs (PARFFTZ) or fewer than two slices per rank.
         */
        SliceGrid(const FFT2D5Config& config, double pathLength);

        SliceGrid(const SliceGrid&)            = delete;
        SliceGrid& operator=(const SliceGrid&) = delete;

        /// Zero the density on the charged planes and clear their flags.
        void clear();

        /**
         * One rank: on a closed ring, add the two ghost planes to the opposite end planes.
         * Several ranks: add the s-ghost planes to the neighbouring ranks' planes. The end planes
         * that receive charge are flagged.
         */
        void foldOrExchangeChargeHalos();

        /// Fill the s-ghost planes of the field for the gather: periodic copy, zero, or halo.
        void fillFieldGhosts();

        /// The charged physical planes. Synchronises: the count is read on the host.
        ActiveSlices activeSlices();

        /**
         * @brief Replace the field: E_x, E_y of the open-boundary solution in active slices.
         *
         * Zeroes the slices written by the previous call, then packs rho * @p coupling of each
         * batch of active slices into @p poisson, convolves and writes the centred differences
         * of the potential. All other cells keep their value, zero unless written elsewhere.
         * @throws OpalException if @p poisson does not match the transverse grid.
         */
        void solveTransverse(SlicePoisson& poisson, double coupling);

        [[nodiscard]] SliceGridGeometry geometry() const;
        [[nodiscard]] const Vector3& spacing() const { return spacing_m; }
        [[nodiscard]] const Vector3& origin() const { return origin_m; }
        [[nodiscard]] const Vector3& size() const { return size_m; }
        [[nodiscard]] const std::array<std::size_t, 3>& cells() const { return cells_m; }
        [[nodiscard]] std::size_t localSlices() const;
        [[nodiscard]] int firstLocalSlice() const;
        [[nodiscard]] bool closedRing() const { return closedRing_m; }
        /// Local slices the last solveTransverse() solved.
        [[nodiscard]] int solvedSlices() const { return writtenCount_m; }
        /// One flag per local plane, ghost planes included: nonzero if the plane may hold charge.
        [[nodiscard]] const IndexView& chargedPlanes() const { return chargedPlanes_m; }
        [[nodiscard]] Mesh& mesh() { return mesh_m; }
        [[nodiscard]] Layout& layout() { return layout_m; }
        [[nodiscard]] ScalarField& chargeDensity() { return chargeDensity_m; }
        [[nodiscard]] const ScalarField& chargeDensity() const { return chargeDensity_m; }
        [[nodiscard]] VectorField& electricField() { return electricField_m; }
        [[nodiscard]] const VectorField& electricField() const { return electricField_m; }

    private:
        std::array<std::size_t, 3> cells_m;
        Vector3 spacing_m;
        Vector3 origin_m;
        Vector3 size_m;
        bool closedRing_m;
        ippl::NDIndex<3> domain_m;
        Mesh mesh_m;
        Layout layout_m;
        ScalarField chargeDensity_m;
        VectorField electricField_m;
        IndexView chargedPlanes_m;
        IndexView activeSlices_m;
        IndexView writtenSlices_m;
        int writtenCount_m = 0;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_FFT2D5_SLICE_GRID_H
