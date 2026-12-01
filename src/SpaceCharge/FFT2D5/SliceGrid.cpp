/**
 * @file SliceGrid.cpp
 * @brief Implements the FFT2D5 slice grid: ghost handling, active slices, transverse solve.
 */

#include "SpaceCharge/FFT2D5/SliceGrid.h"

#include "SpaceCharge/FFT2D5/SlicePoisson.h"
#include "Utilities/OpalException.h"

#include <algorithm>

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
            if (std::size_t(ippl::Comm->size()) > config.grid.meshSize[2]) {
                throw OpalException(
                        "SliceGrid::SliceGrid", "Need at least one z slice per MPI rank.");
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
          sliceFlags_m("SliceGrid::sliceFlags", localSlices()),
          activeSlices_m("SliceGrid::activeSlices", localSlices()) {}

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

    void SliceGrid::clear() { Kokkos::deep_copy(chargeDensity_m.getView(), 0.0); }

    void SliceGrid::foldOrExchangeChargeHalos() {
        if (ippl::Comm->size() == 1) {
            if (closedRing_m) foldGhostPlanes();
            return;
        }
        // The periodic layout would also wrap transverse ghost charge into the opposite faces.
        if (closedRing_m) zeroTransverseGhosts(chargeDensity_m.getView());
        chargeDensity_m.accumulateHalo();
    }

    void SliceGrid::fillFieldGhosts() {
        if (ippl::Comm->size() == 1) {
            if (closedRing_m) wrapFieldGhostPlanes();
            return;
        }
        electricField_m.fillHalo();
        // The periodic layout also copies the opposite transverse faces into the ghosts.
        if (closedRing_m) zeroTransverseGhosts(electricField_m.getView());
    }

    SliceGrid::ActiveSlices SliceGrid::activeSlices() {
        const int count = markAndCompactActiveSlices();
        return {activeSlices_m, count};
    }

    void SliceGrid::solveTransverse(SlicePoisson& poisson, double coupling) {
        if (poisson.doubledNx() != 2 * cells_m[0] || poisson.doubledNy() != 2 * cells_m[1]) {
            throw OpalException(
                    "SliceGrid::solveTransverse", "The slice solver does not match the grid.");
        }
        Kokkos::deep_copy(electricField_m.getView(), Vector3(0.0));
        const int count = markAndCompactActiveSlices();
        for (int first = 0; first < count; first += poisson.capacity()) {
            const int batch = std::min(poisson.capacity(), count - first);
            packSources(poisson, first, batch, coupling);
            poisson.convolve(batch);
            writeFields(poisson, first, batch);
        }
    }

    void SliceGrid::foldGhostPlanes() {
        const auto rho = chargeDensity_m.getView();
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
    }

    void SliceGrid::wrapFieldGhostPlanes() {
        const auto field = electricField_m.getView();
        const int last   = static_cast<int>(field.extent(2)) - 2;
        Kokkos::parallel_for(
                "SliceGrid::wrapFieldGhostPlanes",
                Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0, 0}, {field.extent(0), field.extent(1)}),
                KOKKOS_LAMBDA(std::size_t i, std::size_t j) {
                    field(i, j, 0)        = field(i, j, last);
                    field(i, j, last + 1) = field(i, j, 1);
                });
    }

    int SliceGrid::markAndCompactActiveSlices() {
        const auto rho     = chargeDensity_m.getView();
        const auto flags   = sliceFlags_m;
        const auto indices = activeSlices_m;
        Kokkos::deep_copy(flags, 0);
        Kokkos::parallel_for(
                "SliceGrid::markActiveSlices",
                Kokkos::MDRangePolicy<Kokkos::Rank<3>>(
                        {1, 1, 1}, {rho.extent(0) - 1, rho.extent(1) - 1, rho.extent(2) - 1}),
                KOKKOS_LAMBDA(std::size_t i, std::size_t j, std::size_t k) {
                    if (rho(i, j, k) != 0.0) Kokkos::atomic_store(&flags(k - 1), 1);
                });
        int count = 0;
        Kokkos::parallel_scan(
                "SliceGrid::compactActiveSlices", flags.extent(0),
                KOKKOS_LAMBDA(int k, int& offset, bool final) {
                    if (flags(k) == 0) return;
                    if (final) indices(offset) = k;
                    ++offset;
                },
                count);
        return count;
    }

    void SliceGrid::packSources(SlicePoisson& poisson, int first, int count, double coupling) {
        const auto planes    = poisson.planes();
        const auto rho       = chargeDensity_m.getView();
        const auto slices    = activeSlices_m;
        const std::size_t nx = cells_m[0], ny = cells_m[1];
        const std::size_t nx2 = 2 * nx, ny2 = 2 * ny, area = nx2 * ny2;
        Kokkos::parallel_for(
                "SliceGrid::packSources", PlanePolicy({0, 0, 0}, {nx2, ny2, std::size_t(count)}),
                KOKKOS_LAMBDA(std::size_t i, std::size_t j, std::size_t b) {
                    planes(b * area + i + nx2 * j) =
                            (i < nx && j < ny) ? rho(i + 1, j + 1, slices(first + b) + 1) * coupling
                                               : 0.0;
                });
    }

    void SliceGrid::writeFields(const SlicePoisson& poisson, int first, int count) {
        const auto phi       = poisson.planes();
        const auto field     = electricField_m.getView();
        const auto slices    = activeSlices_m;
        const std::size_t nx = cells_m[0], ny = cells_m[1];
        const std::size_t nx2 = 2 * nx, ny2 = 2 * ny, area = nx2 * ny2;
        const double inv2dx = 1.0 / (2 * spacing_m[0]), inv2dy = 1.0 / (2 * spacing_m[1]);
        Kokkos::parallel_for(
                "SliceGrid::writeFields", PlanePolicy({0, 0, 0}, {nx, ny, std::size_t(count)}),
                KOKKOS_LAMBDA(std::size_t i, std::size_t j, std::size_t b) {
                    const std::size_t base = b * area;
                    field(i + 1, j + 1, slices(first + b) + 1) =
                            Vector3(-(phi(base + (i + 1) % nx2 + nx2 * j)
                                      - phi(base + (i + nx2 - 1) % nx2 + nx2 * j))
                                            * inv2dx,
                                    -(phi(base + i + nx2 * ((j + 1) % ny2))
                                      - phi(base + i + nx2 * ((j + ny2 - 1) % ny2)))
                                            * inv2dy,
                                    0.0);
                });
    }

}  // namespace opalx::spacecharge
