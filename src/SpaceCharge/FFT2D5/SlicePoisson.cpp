/**
 * @file SlicePoisson.cpp
 * @brief Implements the batched transverse convolution with heFFTe row executors.
 */

#include "SpaceCharge/FFT2D5/SlicePoisson.h"

#include "Ippl.h"

#include "FFT/Backend/Heffte.h"
#include "Utilities/OpalException.h"

#include <algorithm>
#include <complex>

namespace opalx::spacecharge {
    namespace {

        using Backend = ippl::fft::HeffteBackend<SlicePoisson::MemorySpace>::c2c;
        using Stream  = typename heffte::backend::device_instance<
                 typename heffte::backend::buffer_traits<Backend>::location>::stream_type;

        static_assert(sizeof(SlicePoisson::Complex) == sizeof(std::complex<double>));

        std::complex<double>* asStd(SlicePoisson::Complex* data) {
            return reinterpret_cast<std::complex<double>*>(data);
        }

        Stream kokkosStream() {
#ifdef KOKKOS_ENABLE_CUDA
            return Kokkos::DefaultExecutionSpace().cuda_stream();
#else
            return nullptr;
#endif
        }

        /// Run one FFT call in order with the kernels around it.
        template <class Call>
        void runBackend(Call&& call) {
#ifdef KOKKOS_ENABLE_CUDA
            call();
#else
            Kokkos::fence("SlicePoisson: FFT backend is not on the Kokkos stream");
            call();
            Kokkos::fence("SlicePoisson: FFT backend is not on the Kokkos stream");
#endif
        }

        int validCapacity(std::size_t nx, std::size_t ny, double dx, double dy, int capacity) {
            if (nx == 0 || ny == 0 || !(dx > 0.0) || !(dy > 0.0) || capacity < 1) {
                throw OpalException(
                        "SlicePoisson::SlicePoisson",
                        "Slices need cells, positive cell sizes and a positive batch capacity.");
            }
            return capacity;
        }

        /// Complex values of one plane after the real-to-complex transform along x.
        std::size_t spectrumSize(std::size_t nx2, std::size_t ny2) { return (nx2 / 2 + 1) * ny2; }

    }  // namespace

    SlicePoisson::SlicePoisson(std::size_t nx, std::size_t ny, double dx, double dy, int capacity)
        : nx2_m(2 * nx),
          ny2_m(2 * ny),
          dx_m(dx),
          dy_m(dy),
          capacity_m(validCapacity(nx, ny, dx, dy, capacity)),
          real_m("SlicePoisson::real", nx2_m * ny2_m * capacity_m),
          rows_m("SlicePoisson::rows", spectrumSize(nx2_m, ny2_m) * capacity_m),
          columns_m("SlicePoisson::columns", spectrumSize(nx2_m, ny2_m) * capacity_m),
          green_m("SlicePoisson::green", spectrumSize(nx2_m, ny2_m)) {
        plansFor(capacity_m);
        sampleGreensFunction();
        forwardTransform(plansFor(1), 1);
        storeGreenSpectrum();
    }

    SlicePoisson::~SlicePoisson() = default;

    std::size_t SlicePoisson::cachedPlanCount() const {
        return std::count_if(plans_m.begin(), plans_m.end(), [](const PlanPair& plans) {
            return plans.count != 0;
        });
    }

    bool SlicePoisson::hasPlans(int count) const {
        return std::any_of(plans_m.begin(), plans_m.end(), [count](const PlanPair& plans) {
            return plans.count == count;
        });
    }

    void SlicePoisson::convolve(int count) {
        const PlanPair& plans = plansFor(count);
        forwardTransform(plans, count);
        multiplyGreenSpectrum(count);
        backwardTransform(plans, count);
    }

    void SlicePoisson::forwardTransform(const PlanPair& plans, int count) {
        auto* rows    = asStd(rows_m.data());
        auto* columns = asStd(columns_m.data());
        auto* scratch = asStd(scratch_m.data());
        runBackend([&] {
            plans.rows->forward(real_m.data(), rows, scratch);
        });
        transposeRowsToColumns(count);
        runBackend([&] {
            plans.columns->forward(columns, scratch);
        });
    }

    void SlicePoisson::backwardTransform(const PlanPair& plans, int count) {
        auto* rows    = asStd(rows_m.data());
        auto* columns = asStd(columns_m.data());
        auto* scratch = asStd(scratch_m.data());
        runBackend([&] {
            plans.columns->backward(columns, scratch);
        });
        transposeColumnsToRows(count);
        runBackend([&] {
            plans.rows->backward(rows, real_m.data(), scratch);
        });
    }

    SlicePoisson::PlanPair& SlicePoisson::plansFor(int count) {
        if (count < 1 || count > capacity_m) {
            throw OpalException(
                    "SlicePoisson::convolve",
                    "The plane count must be between 1 and the capacity.");
        }
        auto found = std::find_if(plans_m.begin(), plans_m.end(), [count](const PlanPair& plans) {
            return plans.count == count;
        });
        PlanPair& plans = found != plans_m.end() ? *found : replaceablePlans();
        if (plans.count != count) createPlans(plans, count);
        plans.used = ++useCount_m;
        return plans;
    }

    SlicePoisson::PlanPair& SlicePoisson::replaceablePlans() {
        PlanPair* oldest = nullptr;
        for (PlanPair& plans : plans_m) {
            if (plans.count == 0) return plans;
            if (plans.count != capacity_m && (oldest == nullptr || plans.used < oldest->used))
                oldest = &plans;
        }
        return *oldest;
    }

    void SlicePoisson::createPlans(PlanPair& plans, int count) {
        // Queued transforms may still use the executors and scratch replaced here.
        Kokkos::fence("SlicePoisson::createPlans");
        const auto ncx = static_cast<long long>(nx2_m / 2 + 1);
        const auto nx2 = static_cast<long long>(nx2_m);
        const auto ny2 = static_cast<long long>(ny2_m);
        const heffte::box3d<long long> xRows({0, 0, 0}, {nx2 - 1, ny2 * count - 1, 0});
        const heffte::box3d<long long> yRows({0, 0, 0}, {ny2 - 1, ncx * count - 1, 0});
        plans.rows                  = heffte::make_executor_r2c<Backend>(kokkosStream(), xRows, 0);
        plans.columns               = heffte::make_executor<Backend>(kokkosStream(), yRows, 0);
        plans.count                 = count;
        const std::size_t workspace = std::max(
                {std::size_t(1), plans.rows->workspace_size(), plans.columns->workspace_size()});
        if (scratch_m.extent(0) < workspace)
            scratch_m = ComplexView("SlicePoisson::scratch", workspace);
    }

    void SlicePoisson::sampleGreensFunction() {
        const auto real = real_m;
        const auto nx2 = nx2_m, ny2 = ny2_m;
        const double dx = dx_m, dy = dy_m;
        Kokkos::parallel_for(
                "SlicePoisson::sampleGreensFunction", nx2 * ny2, KOKKOS_LAMBDA(std::size_t p) {
                    const std::size_t i  = p % nx2;
                    const std::size_t j  = p / nx2;
                    const std::size_t ix = i <= nx2 / 2 ? i : nx2 - i;
                    const std::size_t iy = j <= ny2 / 2 ? j : ny2 - j;
                    real(p)              = cellAveragedGreensFunction(ix * dx, iy * dy, dx, dy);
                });
    }

    void SlicePoisson::storeGreenSpectrum() {
        const auto green   = green_m;
        const auto columns = columns_m;
        const double scale = 1.0 / static_cast<double>(nx2_m * ny2_m);
        const double area  = dx_m * dy_m;
        Kokkos::parallel_for(
                "SlicePoisson::storeGreenSpectrum", green.extent(0),
                KOKKOS_LAMBDA(std::size_t p) { green(p) = columns(p) * scale * area; });
    }

    void SlicePoisson::transposeRowsToColumns(int count) {
        const auto rows = rows_m, columns = columns_m;
        const std::size_t ncx = nx2_m / 2 + 1, ny2 = ny2_m, nc = ncx * ny2;
        Kokkos::parallel_for(
                "SlicePoisson::rowsToColumns", nc * count, KOKKOS_LAMBDA(std::size_t p) {
                    const std::size_t b = p / nc, k = p % nc;
                    columns(b * nc + (k % ncx) * ny2 + k / ncx) = rows(p);
                });
    }

    void SlicePoisson::transposeColumnsToRows(int count) {
        const auto rows = rows_m, columns = columns_m;
        const std::size_t ncx = nx2_m / 2 + 1, ny2 = ny2_m, nc = ncx * ny2;
        Kokkos::parallel_for(
                "SlicePoisson::columnsToRows", nc * count, KOKKOS_LAMBDA(std::size_t p) {
                    const std::size_t b = p / nc, k = p % nc;
                    rows(p) = columns(b * nc + (k % ncx) * ny2 + k / ncx);
                });
    }

    void SlicePoisson::multiplyGreenSpectrum(int count) {
        const auto columns = columns_m, green = green_m;
        const std::size_t nc = green.extent(0);
        Kokkos::parallel_for(
                "SlicePoisson::multiplyGreenSpectrum", nc * count,
                KOKKOS_LAMBDA(std::size_t p) { columns(p) *= green(p % nc); });
    }

}  // namespace opalx::spacecharge
