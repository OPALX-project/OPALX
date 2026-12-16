/**
 * @file SliceKernels.h
 * @brief Device functions for cloud-in-cell deposit and gather on the FFT2D5 slice grid.
 */

#ifndef OPALX_SPACE_CHARGE_FFT2D5_SLICE_KERNELS_H
#define OPALX_SPACE_CHARGE_FFT2D5_SLICE_KERNELS_H

#include "Ippl.h"

#include <Kokkos_Core.hpp>

namespace opalx::spacecharge {

    /**
     * @brief Local grid geometry for particle kernels, copied by value.
     *
     * Coordinates are path coordinates (x, y, s) [m]. Global cell c of axis d spans
     * [origin + c h, origin + (c + 1) h); its index in the local views (ghost layer included) is
     * c - offset. The transverse box is [origin, end) in x and y.
     */
    struct SliceGridGeometry {
        ippl::Vector<double, 3> origin;
        ippl::Vector<double, 3> end;
        ippl::Vector<double, 3> inverseSpacing;
        ippl::Vector<int, 3> offset;
        ippl::Vector<int, 3> extent;
    };

    /// Cloud-in-cell cells index - 1 and index of each axis, with weights lower and upper.
    struct CicStencil {
        ippl::Vector<int, 3> index;
        ippl::Vector<double, 3> lower;
        ippl::Vector<double, 3> upper;

        /// The plane of the slice that contains the particle: index[2] - 1 or index[2].
        KOKKOS_INLINE_FUNCTION int containingPlane() const {
            return upper[2] >= 0.5 ? index[2] : index[2] - 1;
        }
    };

    /**
     * @brief Stencil of a particle at @p local.
     * @return False if the particle lies outside the transverse box or its cells are not all in
     *         the local views; it then gets no deposit and no field.
     */
    KOKKOS_INLINE_FUNCTION bool cicStencil(
            const SliceGridGeometry& grid, const ippl::Vector<double, 3>& local,
            CicStencil& stencil) {
        if (!(local[0] >= grid.origin[0] && local[0] < grid.end[0] && local[1] >= grid.origin[1]
              && local[1] < grid.end[1]))
            return false;
        const ippl::Vector<double, 3> cell   = (local - grid.origin) * grid.inverseSpacing + 0.5;
        const ippl::Vector<int, 3> truncated = cell;
        stencil.upper                        = cell - truncated;
        stencil.lower                        = 1.0 - stencil.upper;
        stencil.index                        = truncated - grid.offset;
        for (unsigned d = 0; d < 3; ++d)
            if (stencil.index[d] <= 0 || stencil.index[d] >= grid.extent[d]) return false;
        return true;
    }

    /**
     * @brief Add @p weight to @p rho with the stencil weights.
     * @tparam Longitudinal False puts the whole weight into the slice containing the particle,
     *         CicStencil::containingPlane().
     */
    template <bool Longitudinal, class ScalarView>
    KOKKOS_INLINE_FUNCTION void depositWeight(
            const ScalarView& rho, const CicStencil& stencil, double weight) {
        const auto& lo = stencil.lower;
        const auto& hi = stencil.upper;
        const int x = stencil.index[0], y = stencil.index[1], z = stencil.index[2];
        if constexpr (Longitudinal) {
            Kokkos::atomic_add(&rho(x - 1, y - 1, z - 1), lo[0] * lo[1] * lo[2] * weight);
            Kokkos::atomic_add(&rho(x, y - 1, z - 1), hi[0] * lo[1] * lo[2] * weight);
            Kokkos::atomic_add(&rho(x - 1, y, z - 1), lo[0] * hi[1] * lo[2] * weight);
            Kokkos::atomic_add(&rho(x, y, z - 1), hi[0] * hi[1] * lo[2] * weight);
            Kokkos::atomic_add(&rho(x - 1, y - 1, z), lo[0] * lo[1] * hi[2] * weight);
            Kokkos::atomic_add(&rho(x, y - 1, z), hi[0] * lo[1] * hi[2] * weight);
            Kokkos::atomic_add(&rho(x - 1, y, z), lo[0] * hi[1] * hi[2] * weight);
            Kokkos::atomic_add(&rho(x, y, z), hi[0] * hi[1] * hi[2] * weight);
        } else {
            const int plane = stencil.containingPlane();
            Kokkos::atomic_add(&rho(x - 1, y - 1, plane), lo[0] * lo[1] * weight);
            Kokkos::atomic_add(&rho(x, y - 1, plane), hi[0] * lo[1] * weight);
            Kokkos::atomic_add(&rho(x - 1, y, plane), lo[0] * hi[1] * weight);
            Kokkos::atomic_add(&rho(x, y, plane), hi[0] * hi[1] * weight);
        }
    }

    /// Vector lanes per team of the per-plane kernels: a warp on CUDA, one elsewhere.
#ifdef KOKKOS_ENABLE_CUDA
    inline constexpr int PlaneVectorLength = 32;
#else
    inline constexpr int PlaneVectorLength = 1;
#endif

    /// Set @p flags(plane) to 1; many threads may mark the same plane concurrently.
    template <class FlagView>
    KOKKOS_INLINE_FUNCTION void markPlane(const FlagView& flags, int plane) {
        // Most callers find the plane marked already; the load avoids contended stores.
        if (Kokkos::atomic_load(&flags(plane)) == 0) Kokkos::atomic_store(&flags(plane), 1);
    }

    /**
     * @brief Mark the planes that depositWeight() writes for @p stencil.
     * @param flags One int per local plane, ghost planes included.
     */
    template <bool Longitudinal, class FlagView>
    KOKKOS_INLINE_FUNCTION void markDepositPlanes(
            const FlagView& flags, const CicStencil& stencil) {
        if constexpr (Longitudinal) {
            markPlane(flags, stencil.index[2] - 1);
            markPlane(flags, stencil.index[2]);
        } else {
            markPlane(flags, stencil.containingPlane());
        }
    }

    /**
     * @brief Interpolate @p field with the stencil weights; the adjoint of depositWeight().
     * @tparam Longitudinal False reads only the slice containing the particle.
     */
    template <bool Longitudinal, class VectorView>
    KOKKOS_INLINE_FUNCTION ippl::Vector<double, 3> gatherField(
            const VectorView& field, const CicStencil& stencil) {
        const auto& lo = stencil.lower;
        const auto& hi = stencil.upper;
        const int x = stencil.index[0], y = stencil.index[1], z = stencil.index[2];
        ippl::Vector<double, 3> result;
        if constexpr (Longitudinal) {
            result = lo[0] * lo[1] * lo[2] * field(x - 1, y - 1, z - 1);
            result += hi[0] * lo[1] * lo[2] * field(x, y - 1, z - 1);
            result += lo[0] * hi[1] * lo[2] * field(x - 1, y, z - 1);
            result += hi[0] * hi[1] * lo[2] * field(x, y, z - 1);
            result += lo[0] * lo[1] * hi[2] * field(x - 1, y - 1, z);
            result += hi[0] * lo[1] * hi[2] * field(x, y - 1, z);
            result += lo[0] * hi[1] * hi[2] * field(x - 1, y, z);
            result += hi[0] * hi[1] * hi[2] * field(x, y, z);
        } else {
            const int plane = stencil.containingPlane();
            result          = lo[0] * lo[1] * field(x - 1, y - 1, plane);
            result += hi[0] * lo[1] * field(x, y - 1, plane);
            result += lo[0] * hi[1] * field(x - 1, y, plane);
            result += hi[0] * hi[1] * field(x, y, plane);
        }
        return result;
    }

    /**
     * @brief Value of a per-slice profile (index = global slice) at path coordinate @p s [m].
     *
     * Linear between slice centres for Longitudinal, else the value of the slice containing s,
     * the slice that depositWeight() and gatherField() use.
     * Indices wrap on a closed ring and are clamped at the ends of an open path.
     */
    template <bool Longitudinal, class ProfileView>
    KOKKOS_INLINE_FUNCTION double sampleProfile(
            const ProfileView& profile, const SliceGridGeometry& grid, double s, bool closedRing) {
        const double cell = (s - grid.origin[2]) * grid.inverseSpacing[2] - 0.5;
        int left          = static_cast<int>(Kokkos::floor(cell));
        double fraction   = cell - left;
        if constexpr (!Longitudinal) {
            left     = static_cast<int>(Kokkos::floor(cell + 0.5));
            fraction = 0;
        }
        int right       = left + 1;
        const int count = static_cast<int>(profile.extent(0));
        if (closedRing) {
            left  = (left % count + count) % count;
            right = (right % count + count) % count;
        } else {
            left  = Kokkos::clamp(left, 0, count - 1);
            right = Kokkos::clamp(right, 0, count - 1);
        }
        return (1 - fraction) * profile(left) + fraction * profile(right);
    }

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_FFT2D5_SLICE_KERNELS_H
