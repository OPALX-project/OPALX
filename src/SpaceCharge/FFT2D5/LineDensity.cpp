/**
 * @file LineDensity.cpp
 * @brief Implements the FFT2D5 line density: plane sums, global profile, centred derivative.
 */

#include "SpaceCharge/FFT2D5/LineDensity.h"

#include "Physics/Physics.h"
#include "SpaceCharge/FFT2D5/SliceGrid.h"
#include "SpaceCharge/FFT2D5/SliceKernels.h"

#include <algorithm>
#include <cmath>
#include <functional>

namespace opalx::spacecharge {
    namespace {

        // Geometry factors g of the longitudinal space-charge model of PyHEADTAIL: A. Oeftiger,
        // S. E. Hegglin, HB2016, MOPR025, https://proceedings.jacow.org/hb2016/papers/mopr025.pdf
        constexpr double CircularPipeG0   = 0.67;
        constexpr double ParallelPlatesG0 = 0.67;
        // The paper's free-space value for its example bunch, used for every beam with OPEN.
        constexpr double OpenG0 = 6.36;

        /// Sum of every charged local plane, ghost cells included; zero for the other planes.
        void sumPlanes(
                const SliceGrid::ScalarField::view_type& rho, const SliceGrid::IndexView& flags,
                const LineDensity::Profile& sums) {
            using Team       = Kokkos::TeamPolicy<>::member_type;
            const bool xFast = rho.stride(0) < rho.stride(1);
            const auto fast  = rho.extent(xFast ? 0 : 1);
            const auto slow  = rho.extent(xFast ? 1 : 0);
            Kokkos::parallel_for(
                    "LineDensity::sumPlanes",
                    Kokkos::TeamPolicy<>(rho.extent(2), Kokkos::AUTO, PlaneVectorLength),
                    KOKKOS_LAMBDA(const Team& team) {
                        const std::size_t k = team.league_rank();
                        double sum          = 0.0;
                        if (flags(k) == 0) {
                            Kokkos::single(Kokkos::PerTeam(team), [&] {
                                sums(k) = 0.0;
                            });
                            return;
                        }
                        Kokkos::parallel_reduce(
                                Kokkos::TeamThreadRange(team, slow),
                                [&](std::size_t row, double& rows) {
                                    double value = 0.0;
                                    Kokkos::parallel_reduce(
                                            Kokkos::ThreadVectorRange(team, fast),
                                            [&](std::size_t column, double& cells) {
                                                cells +=
                                                        rho(xFast ? column : row,
                                                            xFast ? row : column, k);
                                            },
                                            value);
                                    rows += value;
                                },
                                sum);
                        Kokkos::single(Kokkos::PerTeam(team), [&] {
                            sums(k) = sum;
                        });
                    });
        }

        /// Adds the local plane sums into sums(slice + 1) of the global slices they belong to.
        void assembleProfile(
                const LineDensity::Profile& planes, const LineDensity::Profile& sums, int first,
                bool closed) {
            const int slices      = static_cast<int>(sums.extent(0)) - 2;
            const int localPlanes = static_cast<int>(planes.extent(0));
            Kokkos::parallel_for(
                    "LineDensity::assembleProfile", slices, KOKKOS_LAMBDA(int slice) {
                        // Local plane p is global slice first + p - 1; ghosts wrap on a closed
                        // ring.
                        double sum = 0.0;
                        for (int wrap = closed ? -1 : 0; wrap <= (closed ? 1 : 0); ++wrap) {
                            const int p = slice - first + 1 + wrap * slices;
                            if (p >= 0 && p < localPlanes) sum += planes(p);
                        }
                        sums(slice + 1) = sum;
                    });
        }

        /// Boundary values, the cell area and the centred difference over 2 ds = @p twoDs.
        void differentiate(
                const LineDensity::Profile& sums, const LineDensity::Profile& lambda,
                const LineDensity::Profile& gradient, bool closed, double area, double twoDs) {
            const int slices = static_cast<int>(gradient.extent(0));
            Kokkos::parallel_for(
                    "LineDensity::differentiate", slices + 2, KOKKOS_LAMBDA(int k) {
                        const auto value = [&](int index) {
                            if (index == 0) return closed ? sums(slices) : 0.0;
                            if (index == slices + 1) return closed ? sums(1) : 0.0;
                            return double(sums(index));
                        };
                        // Separate statements: a fused multiply-add would round differently.
                        const double lower = value(k) * area;
                        lambda(k)          = lower;
                        if (k >= slices) return;
                        const double upper = value(k + 2) * area;
                        gradient(k)        = (upper - lower) / twoDs;
                    });
        }

    }  // namespace

    LineDensity::LineDensity(const SliceGrid& grid, FFT2D5LongitudinalFieldMode mode)
        : mode_m(mode),
          planeSums_m("LineDensity::planeSums", grid.localSlices() + 2),
          sums_m("LineDensity::sums", grid.cells()[2] + 2),
          hostSums_m(Kokkos::create_mirror_view(sums_m)),
          lineDensity_m("LineDensity::lineDensity", grid.cells()[2] + 2),
          gradient_m("LineDensity::gradient", grid.cells()[2]) {}

    void LineDensity::update(const SliceGrid& grid) {
        if (mode_m == FFT2D5LongitudinalFieldMode::None) return;
        sumPlanes(grid.chargeDensity().getView(), grid.chargedPlanes(), planeSums_m);
        assembleProfile(planeSums_m, sums_m, grid.firstLocalSlice(), grid.closedRing());
        if (ippl::Comm->size() > 1) {
            Kokkos::deep_copy(hostSums_m, sums_m);
            ippl::Comm->allreduce(hostSums_m.data() + 1, grid.cells()[2], std::plus<double>());
            Kokkos::deep_copy(sums_m, hostSums_m);
        }
        differentiate(
                sums_m, lineDensity_m, gradient_m, grid.closedRing(),
                grid.spacing()[0] * grid.spacing()[1], 2.0 * grid.spacing()[2]);
    }

    double LineDensity::coupling(const FFT2D5Config& config) {
        const double pipeRadius = 0.5 * std::min(config.pipeSizeX, config.pipeSizeY);
        double g                = OpenG0;
        if (config.longitudinalFieldMode == FFT2D5LongitudinalFieldMode::Cylindrical) {
            g = CircularPipeG0 + 2 * std::log(pipeRadius / config.beamRadius);
        } else if (config.longitudinalFieldMode == FFT2D5LongitudinalFieldMode::Plates) {
            g = ParallelPlatesG0 + 2 * std::log(4 * pipeRadius / Physics::pi / config.beamRadius);
        }
        return g / (4 * Physics::pi * Physics::epsilon_0);
    }

}  // namespace opalx::spacecharge
