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
     * @brief Migrate particles by path coordinate s with the IPPL spatial layout of @p grid.
     *
     * R temporarily holds the path coordinates (x, y, s) [m] of @p local: x and y clamped into
     * the transverse box, s = length wrapped to 0 on a closed ring and moved just below the end
     * of an open path; invalid particles get (0, 0, 0). The Cartesian positions travel in
     * ParticleContainer::migrationPositions() and are restored into R afterwards, also when the
     * update throws. Collective over all ranks; particle order and count change, so cached views
     * and projections of the container are stale afterwards.
     *
     * @param local Path coordinates of each local particle.
     */
    void migrateToSlabs(
            ::ParticleContainer<double, 3>& particles,
            const Kokkos::View<ippl::Vector<double, 3>*>& local, SliceGrid& grid);

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_FFT2D5_SLAB_MIGRATION_H
