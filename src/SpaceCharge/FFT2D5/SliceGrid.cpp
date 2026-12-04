/**
 * @file SliceGrid.cpp
 * @brief Implements the FFT2D5 slice grid: ghost handling, active slices, transverse solve.
 */

#include "SpaceCharge/FFT2D5/SliceGrid.h"

#include "SpaceCharge/FFT2D5/SlicePoisson.h"
#include "Utilities/OpalException.h"
#include "Utilities/TrackingTiming.h"

#include <algorithm>
#include <utility>

namespace opalx::spacecharge {
    namespace {

        const FFT2D5Config& checked(const FFT2D5Config& config, double pathLength) {
            if (!(pathLength > 0.0)) {
                throw OpalException(
                        "SliceGrid::SliceGrid",
                        "The FFT2D5 reference-path length must be positive.");
            }
            if (ippl::Comm->size() > 1 && !config.grid.decomposition[2]) {
                throw OpalException("SliceGrid::SliceGrid", "Multiple ranks require PARFFTZ=TRUE.");
            }
            // IPPL halo exchange fails on slabs of one plane.
            if (ippl::Comm->size() > 1
                && config.grid.meshSize[2] < 2 * std::size_t(ippl::Comm->size())) {
                throw OpalException(
                        "SliceGrid::SliceGrid",
                        "FFT2D5 on several ranks needs NZ of at least two slices per MPI rank.");
            }
            return config;
        }

        /// (i, j, batch plane) with i fastest, the contiguous index of the doubled planes.
        using PlanePolicy = Kokkos::MDRangePolicy<
                Kokkos::Rank<3, Kokkos::Iterate::Left, Kokkos::Iterate::Left>>;

        ippl::NDIndex<3> makeDomain(const std::array<std::size_t, 3>& cells) {
            ippl::NDIndex<3> domain;
            for (unsigned d = 0; d < 3; ++d)
                domain[d] = ippl::Index(static_cast<int>(cells[d]));
            return domain;
        }

        /// Cell (i, j) of the ring of transverse ghost cells around a plane, m < 2(ny + 2) + 2nx.
        KOKKOS_INLINE_FUNCTION Kokkos::pair<int, int> transverseGhost(int m, int nx, int ny) {
            if (m < ny + 2) return {0, m};
            m -= ny + 2;
            if (m < ny + 2) return {nx + 1, m};
            m -= ny + 2;
            return m < nx ? Kokkos::pair<int, int>{m + 1, 0}
                          : Kokkos::pair<int, int>{m - nx + 1, ny + 1};
        }

        /// Zero the transverse ghost cells of every plane, s-ghost planes included.
        template <class View>
        void zeroTransverseGhosts(const View& view) {
            using Value  = typename View::non_const_value_type;
            const int nx = view.extent(0) - 2, ny = view.extent(1) - 2;
            const int perimeter = 2 * (ny + 2) + 2 * nx;
            Kokkos::parallel_for(
                    "SliceGrid::zeroTransverseGhosts",
                    Kokkos::MDRangePolicy<Kokkos::Rank<2>>(
                            {0, 0}, {perimeter, int(view.extent(2))}),
                    KOKKOS_LAMBDA(int m, int k) {
                        const auto cell                  = transverseGhost(m, nx, ny);
                        view(cell.first, cell.second, k) = Value(0);
                    });
        }

        using ScalarView = SliceGrid::ScalarField::view_type;
        using VectorView = SliceGrid::VectorField::view_type;

        /// Active slices first to first + count of the plane batch and the transverse grid size.
        struct Batch {
            SliceGrid::IndexView slices;
            int first;
            int count;
            std::size_t nx;
            std::size_t ny;
        };

        /// Zero every plane whose flag is set and clear the flags; one team per plane.
        void clearChargedPlanes(const ScalarView& rho, const SliceGrid::IndexView& flags) {
            using Team       = Kokkos::TeamPolicy<>::member_type;
            const bool xFast = rho.stride(0) < rho.stride(1);
            const auto fast  = rho.extent(xFast ? 0 : 1);
            const auto slow  = rho.extent(xFast ? 1 : 0);
            Kokkos::parallel_for(
                    "SliceGrid::clearChargedPlanes",
                    Kokkos::TeamPolicy<>(rho.extent(2), Kokkos::AUTO, PlaneVectorLength),
                    KOKKOS_LAMBDA(const Team& team) {
                        const std::size_t k = team.league_rank();
                        if (flags(k) == 0) return;
                        Kokkos::parallel_for(
                                Kokkos::TeamThreadRange(team, slow), [&](std::size_t row) {
                                    Kokkos::parallel_for(
                                            Kokkos::ThreadVectorRange(team, fast),
                                            [&](std::size_t column) {
                                                rho(xFast ? column : row, xFast ? row : column, k) =
                                                        0.0;
                                            });
                                });
                    });
            // Reset after the kernel: a reset inside it could race with threads of the same team
            // that have not read the flag yet.
            Kokkos::deep_copy(Kokkos::DefaultExecutionSpace(), flags, 0);
        }

        /// Fold the two ghost planes into the opposite end planes, which inherit their flags.
        void foldGhostPlanes(const ScalarView& rho, const SliceGrid::IndexView& flags) {
            const int last = static_cast<int>(rho.extent(2)) - 2;
            Kokkos::parallel_for(
                    "SliceGrid::foldGhostPlanes",
                    Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {rho.extent(0), rho.extent(1)}),
                    KOKKOS_LAMBDA(std::size_t i, std::size_t j) {
                        rho(i, j, 1) += rho(i, j, last + 1);
                        rho(i, j, last) += rho(i, j, 0);
                        rho(i, j, last + 1) = 0;
                        rho(i, j, 0)        = 0;
                    });
            Kokkos::parallel_for(
                    "SliceGrid::foldPlaneFlags", 1, KOKKOS_LAMBDA(int) {
                        flags(1)    = flags(1) | flags(last + 1);
                        flags(last) = flags(last) | flags(0);
                    });
        }

        /// Flag the end planes of the slab if the halo exchange put charge into them.
        void markReceivedPlanes(const ScalarView& rho, const SliceGrid::IndexView& flags) {
            const int last = static_cast<int>(rho.extent(2)) - 2;
            Kokkos::parallel_for(
                    "SliceGrid::markReceivedPlanes",
                    Kokkos::MDRangePolicy<Kokkos::Rank<3>>(
                            {0, 0, 0}, {rho.extent(0), rho.extent(1), std::size_t(2)}),
                    KOKKOS_LAMBDA(std::size_t i, std::size_t j, std::size_t side) {
                        const int plane = side == 0 ? 1 : last;
                        if (rho(i, j, plane) != 0.0) markPlane(flags, plane);
                    });
        }

        void wrapFieldGhostPlanes(const VectorView& field) {
            const int last = static_cast<int>(field.extent(2)) - 2;
            Kokkos::parallel_for(
                    "SliceGrid::wrapFieldGhostPlanes",
                    Kokkos::MDRangePolicy<Kokkos::Rank<2>>(
                            {0, 0}, {field.extent(0), field.extent(1)}),
                    KOKKOS_LAMBDA(std::size_t i, std::size_t j) {
                        field(i, j, 0)        = field(i, j, last);
                        field(i, j, last + 1) = field(i, j, 1);
                    });
        }

        /// Writes the charged physical planes, as local slices, into @p indices; returns their
        /// number, read on the host.
        int findActiveSlices(
                const SliceGrid::IndexView& flags, const SliceGrid::IndexView& indices) {
            int count = 0;
            Kokkos::parallel_scan(
                    "SliceGrid::compactActiveSlices", indices.extent(0),
                    KOKKOS_LAMBDA(int slice, int& offset, bool final) {
                        if (flags(slice + 1) == 0) return;
                        if (final) indices(offset) = slice;
                        ++offset;
                    },
                    count);
            return count;
        }

        /// Zero the field in the first @p count of @p slices, transverse ghosts included.
        void zeroSlices(const VectorView& field, const SliceGrid::IndexView& slices, int count) {
            Kokkos::parallel_for(
                    "SliceGrid::zeroSlices",
                    PlanePolicy({0, 0, 0}, {field.extent(0), field.extent(1), std::size_t(count)}),
                    KOKKOS_LAMBDA(std::size_t i, std::size_t j, std::size_t b) {
                        field(i, j, slices(b) + 1) = SliceGrid::Vector3(0.0);
                    });
        }

        /// Source rho * coupling in the lower quadrant of each doubled plane, zero elsewhere.
        void packSources(
                const SlicePoisson::RealView& planes, const ScalarView& rho, const Batch& batch,
                double coupling) {
            const auto slices    = batch.slices;
            const int first      = batch.first;
            const std::size_t nx = batch.nx, ny = batch.ny;
            const std::size_t nx2 = 2 * nx, ny2 = 2 * ny, area = nx2 * ny2;
            Kokkos::parallel_for(
                    "SliceGrid::packSources",
                    PlanePolicy({0, 0, 0}, {nx2, ny2, std::size_t(batch.count)}),
                    KOKKOS_LAMBDA(std::size_t i, std::size_t j, std::size_t b) {
                        planes(b * area + i + nx2 * j) =
                                (i < nx && j < ny)
                                        ? rho(i + 1, j + 1, slices(first + b) + 1) * coupling
                                        : 0.0;
                    });
        }

        /// E = -grad phi by centred differences; the potential outside the plane is wrapped.
        void writeFields(
                const SlicePoisson::RealView& phi, const VectorView& field, const Batch& batch,
                double inv2dx, double inv2dy) {
            const auto slices     = batch.slices;
            const int first       = batch.first;
            const std::size_t nx2 = 2 * batch.nx, ny2 = 2 * batch.ny, area = nx2 * ny2;
            Kokkos::parallel_for(
                    "SliceGrid::writeFields",
                    PlanePolicy({0, 0, 0}, {batch.nx, batch.ny, std::size_t(batch.count)}),
                    KOKKOS_LAMBDA(std::size_t i, std::size_t j, std::size_t b) {
                        const std::size_t base                     = b * area;
                        field(i + 1, j + 1, slices(first + b) + 1) = SliceGrid::Vector3(
                                -(phi(base + (i + 1) % nx2 + nx2 * j)
                                  - phi(base + (i + nx2 - 1) % nx2 + nx2 * j))
                                        * inv2dx,
                                -(phi(base + i + nx2 * ((j + 1) % ny2))
                                  - phi(base + i + nx2 * ((j + ny2 - 1) % ny2)))
                                        * inv2dy,
                                0.0);
                    });
        }

    }  // namespace

    SliceGrid::SliceGrid(const FFT2D5Config& config, double pathLength)
        : cells_m(checked(config, pathLength).grid.meshSize),
          spacing_m(
                  config.pipeSizeX / static_cast<double>(cells_m[0]),
                  config.pipeSizeY / static_cast<double>(cells_m[1]),
                  pathLength / static_cast<double>(cells_m[2])),
          origin_m(-0.5 * config.pipeSizeX, -0.5 * config.pipeSizeY, 0.0),
          size_m(config.pipeSizeX, config.pipeSizeY, pathLength),
          closedRing_m(config.closedRing),
          domain_m(makeDomain(cells_m)),
          mesh_m(domain_m, spacing_m, origin_m),
          layout_m(MPI_COMM_WORLD, domain_m, config.grid.decomposition, config.closedRing),
          chargeDensity_m(mesh_m, layout_m),
          electricField_m(mesh_m, layout_m),
          chargedPlanes_m("SliceGrid::chargedPlanes", localSlices() + 2),
          activeSlices_m("SliceGrid::activeSlices", localSlices()),
          writtenSlices_m("SliceGrid::writtenSlices", localSlices()) {}

    std::size_t SliceGrid::localSlices() const { return layout_m.getLocalNDIndex()[2].length(); }

    int SliceGrid::firstLocalSlice() const { return layout_m.getLocalNDIndex()[2].first(); }

    SliceGridGeometry SliceGrid::geometry() const {
        SliceGridGeometry grid;
        grid.origin         = origin_m;
        grid.end            = origin_m + size_m;
        grid.inverseSpacing = 1.0 / spacing_m;
        const auto local    = layout_m.getLocalNDIndex();
        const auto view     = chargeDensity_m.getView();
        for (unsigned d = 0; d < 3; ++d) {
            grid.offset[d] = local[d].first() - chargeDensity_m.getNghost();
            grid.extent[d] = static_cast<int>(view.extent(d));
        }
        return grid;
    }

    void SliceGrid::clear() { clearChargedPlanes(chargeDensity_m.getView(), chargedPlanes_m); }

    void SliceGrid::foldOrExchangeChargeHalos() {
        if (ippl::Comm->size() == 1) {
            if (closedRing_m) foldGhostPlanes(chargeDensity_m.getView(), chargedPlanes_m);
            return;
        }
        // The periodic layout would also wrap transverse ghost charge into the opposite faces.
        if (closedRing_m) zeroTransverseGhosts(chargeDensity_m.getView());
        chargeDensity_m.accumulateHalo();
        markReceivedPlanes(chargeDensity_m.getView(), chargedPlanes_m);
    }

    void SliceGrid::fillFieldGhosts() {
        const tracking_timing::Region profile(tracking_timing::Stage::PoissonGhost);
        if (ippl::Comm->size() == 1) {
            if (closedRing_m) wrapFieldGhostPlanes(electricField_m.getView());
            return;
        }
        electricField_m.fillHalo();
        // The periodic layout also copies the opposite transverse faces into the ghosts.
        if (closedRing_m) zeroTransverseGhosts(electricField_m.getView());
    }

    SliceGrid::ActiveSlices SliceGrid::activeSlices() {
        return {activeSlices_m, findActiveSlices(chargedPlanes_m, activeSlices_m)};
    }

    void SliceGrid::solveTransverse(SlicePoisson& poisson, double coupling) {
        if (poisson.doubledNx() != 2 * cells_m[0] || poisson.doubledNy() != 2 * cells_m[1]) {
            throw OpalException(
                    "SliceGrid::solveTransverse", "The slice solver does not match the grid.");
        }
        tracking_timing::Region profile(tracking_timing::Stage::PoissonBatchReset);
        zeroSlices(electricField_m.getView(), writtenSlices_m, writtenCount_m);
        profile.switchTo(tracking_timing::Stage::PoissonOccupancy);
        const ActiveSlices active = activeSlices();
        profile.stop();
        const double inv2dx = 1.0 / (2 * spacing_m[0]), inv2dy = 1.0 / (2 * spacing_m[1]);
        for (int first = 0; first < active.count; first += poisson.capacity()) {
            const Batch batch{
                    active.indices, first, std::min(poisson.capacity(), active.count - first),
                    cells_m[0], cells_m[1]};
            packSources(poisson.planes(), chargeDensity_m.getView(), batch, coupling);
            poisson.convolve(batch.count);
            writeFields(poisson.planes(), electricField_m.getView(), batch, inv2dx, inv2dy);
        }
        std::swap(writtenSlices_m, activeSlices_m);
        writtenCount_m = active.count;
    }

}  // namespace opalx::spacecharge
