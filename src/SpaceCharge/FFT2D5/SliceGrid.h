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
     * foldOrExchangeChargeHalos(), solveTransverse(), fillFieldGhosts(). On a closed ring the
     * layout is periodic in all directions; the transverse ghost cells are kept out of the
     * IPPL halo exchanges so that x and y stay open.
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

        /// @throws OpalException for a non-positive length, or several ranks without s-slabs.
        SliceGrid(const FFT2D5Config& config, double pathLength);

        SliceGrid(const SliceGrid&)            = delete;
        SliceGrid& operator=(const SliceGrid&) = delete;

        void clear();

        /**
         * One rank: on a closed ring, add the two ghost planes to the opposite end planes.
         * Several ranks: add the s-ghost planes to the neighbouring ranks' planes.
         */
        void foldOrExchangeChargeHalos();

        /// Fill the s-ghost planes of the field for the gather: periodic copy, zero, or halo.
        void fillFieldGhosts();

        /// Synchronises: the count is read on the host.
        ActiveSlices activeSlices();

        /**
         * @brief Replace the field: E_x, E_y of the open-boundary solution in active slices.
         *
         * Packs rho * @p coupling of each batch of active slices into @p poisson, convolves and
         * writes the centred differences of the potential. All other cells, ghosts included,
         * hold zero.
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
        [[nodiscard]] Mesh& mesh() { return mesh_m; }
        [[nodiscard]] Layout& layout() { return layout_m; }
        [[nodiscard]] ScalarField& chargeDensity() { return chargeDensity_m; }
        [[nodiscard]] const ScalarField& chargeDensity() const { return chargeDensity_m; }
        [[nodiscard]] VectorField& electricField() { return electricField_m; }
        [[nodiscard]] const VectorField& electricField() const { return electricField_m; }

        // Kernel launch sites; public because CUDA lambdas cannot be launched from private members.
        void foldGhostPlanes();
        void wrapFieldGhostPlanes();
        int markAndCompactActiveSlices();
        void packSources(SlicePoisson& poisson, int first, int count, double coupling);
        void writeFields(const SlicePoisson& poisson, int first, int count);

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
        IndexView sliceFlags_m;
        IndexView activeSlices_m;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_FFT2D5_SLICE_GRID_H
