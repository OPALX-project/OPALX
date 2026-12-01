/**
 * @file SlabMigration.cpp
 * @brief Implements FFT2D5 particle migration to the slab owners.
 */

#include "SpaceCharge/FFT2D5/SlabMigration.h"

#include "SpaceCharge/FFT2D5/SliceGrid.h"

namespace opalx::spacecharge {

    SlabMigration::SlabMigration(const SliceGrid& grid)
        : lower_m(grid.origin()),
          upper_m(grid.origin() + grid.size()),
          length_m(grid.size()[2]),
          closedRing_m(grid.closedRing()) {}

    void SlabMigration::migrate(
            ParticleContainer& particles, const Coordinates& local, SliceGrid& grid) const {
        writeOwnershipPositions(particles, local);
        particles.updateLayout(grid.layout(), grid.mesh());
        const auto boundary = particles.getPL().getParticleBC();
        // The ownership positions are inside the domain; a periodic remap must not move them.
        particles.setParticleBC(ippl::BC::NO);
        try {
            particles.update();
        } catch (...) {
            particles.setParticleBC(boundary);
            restoreCartesianPositions(particles);
            throw;
        }
        particles.setParticleBC(boundary);
        restoreCartesianPositions(particles);
    }

    void SlabMigration::writeOwnershipPositions(
            ParticleContainer& particles, const Coordinates& local) const {
        const auto saved     = particles.migrationPositions().getView();
        const auto positions = particles.R.getView();
        const auto invalid   = particles.InvalidMask.getView();
        const Vector lower = lower_m, upper = upper_m;
        const double length = length_m;
        const bool closed   = closedRing_m;
        Kokkos::parallel_for(
                "SlabMigration::writeOwnershipPositions", particles.getLocalNum(),
                KOKKOS_LAMBDA(std::size_t i) {
                    saved(i) = positions(i);
                    Vector q = invalid(i) ? Vector(0.0) : local(i);
                    q[0]     = Kokkos::clamp(q[0], lower[0], upper[0]);
                    q[1]     = Kokkos::clamp(q[1], lower[1], upper[1]);
                    if (q[2] >= length) q[2] = closed ? 0.0 : length * (1.0 - 1.0e-15);
                    positions(i) = q;
                });
    }

    void SlabMigration::restoreCartesianPositions(ParticleContainer& particles) const {
        const auto positions = particles.R.getView();
        const auto saved     = particles.migrationPositions().getView();
        Kokkos::parallel_for(
                "SlabMigration::restoreCartesianPositions", particles.getLocalNum(),
                KOKKOS_LAMBDA(std::size_t i) { positions(i) = saved(i); });
    }

}  // namespace opalx::spacecharge
