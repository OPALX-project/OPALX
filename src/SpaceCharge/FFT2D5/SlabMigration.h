/**
 * @file SlabMigration.h
 * @brief Moves particles to the rank that owns their FFT2D5 slices.
 */

#ifndef OPALX_SPACE_CHARGE_FFT2D5_SLAB_MIGRATION_H
#define OPALX_SPACE_CHARGE_FFT2D5_SLAB_MIGRATION_H

#include "PartBunch/ParticleContainer.hpp"

#include <Kokkos_Core.hpp>

namespace opalx::spacecharge {

    class SliceGrid;

    /**
     * @brief Migration of particles by path coordinate s with the IPPL spatial layout.
     *
     * R temporarily holds the path coordinates (x, y, s) [m]: x and y clamped into the
     * transverse box, s = length wrapped to 0 on a closed ring and moved just below the end of
     * an open path; invalid particles get (0, 0, 0). The Cartesian positions travel in
     * ParticleContainer::migrationPositions() and are restored into R afterwards, also when the
     * update throws. Collective over all ranks; particle order and count change, so cached views
     * and projections of the container are stale afterwards.
     */
    class SlabMigration {
    public:
        using ParticleContainer = ::ParticleContainer<double, 3>;
        using Vector            = ippl::Vector<double, 3>;
        using Coordinates       = Kokkos::View<Vector*>;

        explicit SlabMigration(const SliceGrid& grid);

        /// @param local Path coordinates of each local particle.
        void migrate(ParticleContainer& particles, const Coordinates& local, SliceGrid& grid) const;

        // Kernel launch sites; public because CUDA lambdas cannot be launched from private members.
        void writeOwnershipPositions(ParticleContainer& particles, const Coordinates& local) const;
        void restoreCartesianPositions(ParticleContainer& particles) const;

    private:
        Vector lower_m;
        Vector upper_m;
        double length_m;
        bool closedRing_m;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_FFT2D5_SLAB_MIGRATION_H
