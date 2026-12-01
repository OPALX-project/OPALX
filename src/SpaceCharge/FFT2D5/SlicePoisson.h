/**
 * @file SlicePoisson.h
 * @brief Batched open-boundary convolution of transverse planes with the logarithmic kernel.
 */

#ifndef OPALX_SPACE_CHARGE_FFT2D5_SLICE_POISSON_H
#define OPALX_SPACE_CHARGE_FFT2D5_SLICE_POISSON_H

#include <Kokkos_Core.hpp>
#include <Kokkos_MathematicalConstants.hpp>
#include <Kokkos_MathematicalFunctions.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>

namespace heffte {
    class executor_base;
}

namespace opalx::spacecharge {

    /**
     * @brief Free-space 2D convolution of a batch of independent transverse planes (Hockney).
     *
     * A plane is a doubled grid of 2nx x 2ny cells of size dx x dy [m]; plane b holds cell (i, j)
     * at index b * 4nx ny + i + 2nx j of planes(). The caller writes a source into the cells
     * i < nx, j < ny and zeros into the others. convolve() replaces each plane by the circular
     * convolution of its content with dx dy G, G the cell average of -log(r) / (2 pi). On the
     * cells -1 <= i <= nx, -1 <= j <= ny this is the open-boundary potential; cell -1 is stored at
     * 2nx - 1 (2ny - 1). A source rho / eps0 [V/m^2] gives the potential in V.
     *
     * x rows are transformed real-to-complex, transposed so that y columns are contiguous, and
     * transformed complex-to-complex, all unscaled; the stored Green spectrum carries
     * dx dy / (4 nx ny). At most four plan pairs exist: the one for full batches and the least
     * recently used ones for partial batches.
     *
     * convolve() is ordered with kernels on the default execution space; it fences only around
     * FFT calls that do not run on the Kokkos stream.
     */
    class SlicePoisson {
    public:
        using Complex     = Kokkos::complex<double>;
        using MemorySpace = Kokkos::DefaultExecutionSpace::memory_space;
        using RealView    = Kokkos::View<double*, MemorySpace>;
        using ComplexView = Kokkos::View<Complex*, MemorySpace>;

        static constexpr std::size_t MaxPlanPairs = 4;

        /**
         * @param nx, ny Physical cells of a plane.
         * @param dx, dy Cell size [m].
         * @param capacity Planes per convolve() call at most.
         * @throws OpalException for empty grids, non-positive cell sizes or capacity.
         */
        SlicePoisson(std::size_t nx, std::size_t ny, double dx, double dy, int capacity);
        ~SlicePoisson();

        SlicePoisson(const SlicePoisson&)            = delete;
        SlicePoisson& operator=(const SlicePoisson&) = delete;

        /// The doubled planes, capacity() of them; see the class description for the layout.
        [[nodiscard]] const RealView& planes() const { return real_m; }
        [[nodiscard]] int capacity() const { return capacity_m; }
        [[nodiscard]] std::size_t doubledNx() const { return nx2_m; }
        [[nodiscard]] std::size_t doubledNy() const { return ny2_m; }
        [[nodiscard]] std::size_t cachedPlanCount() const;
        [[nodiscard]] bool hasPlans(int count) const;

        /**
         * @brief Replace the first @p count planes by their convolution with dx dy G.
         * @throws OpalException unless 1 <= count <= capacity().
         */
        void convolve(int count);

        /**
         * @brief Average of -log(r) / (2 pi) over a cell of size hx x hy centred at (x, y) [m].
         *
         * Finite at the origin. The length unit in log(r) shifts the potential by a constant and
         * leaves the field unchanged.
         */
        KOKKOS_INLINE_FUNCTION static double cellAveragedGreensFunction(
                double x, double y, double hx, double hy);

        // Kernel launch sites; public because CUDA lambdas cannot be launched from private members.
        void sampleGreensFunction();
        void storeGreenSpectrum();
        void transposeRowsToColumns(int count);
        void transposeColumnsToRows(int count);
        void multiplyGreenSpectrum(int count);

    private:
        struct PlanPair {
            int count          = 0;
            std::uint64_t used = 0;
            std::unique_ptr<heffte::executor_base> rows;     // x, real to complex
            std::unique_ptr<heffte::executor_base> columns;  // y, complex to complex
        };

        PlanPair& plansFor(int count);
        PlanPair& replaceablePlans();
        void createPlans(PlanPair& plans, int count);
        void forwardTransform(const PlanPair& plans, int count);
        void backwardTransform(const PlanPair& plans, int count);

        KOKKOS_INLINE_FUNCTION static double logPrimitive(double x, double y);

        std::size_t nx2_m;
        std::size_t ny2_m;
        double dx_m;
        double dy_m;
        int capacity_m;
        RealView real_m;
        ComplexView rows_m;
        ComplexView columns_m;
        ComplexView green_m;
        ComplexView scratch_m;
        std::array<PlanPair, MaxPlanPairs> plans_m;
        std::uint64_t useCount_m = 0;
    };

    KOKKOS_INLINE_FUNCTION double SlicePoisson::cellAveragedGreensFunction(
            const double x, const double y, const double hx, const double hy) {
        // Scaled coordinates keep the corner-primitive cancellation independent of the unit.
        const double scale = hx > hy ? hx : hy;
        const double u     = x / scale;
        const double v     = y / scale;
        const double a     = 0.5 * hx / scale;
        const double b     = 0.5 * hy / scale;
        double average;
        if (u * u + v * v >= 64.0) {
            // 4x4 Gauss-Legendre; at r >= 8 max(hx, hy) its error is below 1e-13.
            constexpr double nodes[4] = {
                    -0.8611363115940525752, -0.3399810435848562648, 0.3399810435848562648,
                    0.8611363115940525752};
            constexpr double weights[4] = {
                    0.3478548451374538574, 0.6521451548625461426, 0.6521451548625461426,
                    0.3478548451374538574};
            average = 0.0;
            for (unsigned i = 0; i < 4; ++i) {
                for (unsigned j = 0; j < 4; ++j) {
                    const double dx = u + a * nodes[i];
                    const double dy = v + b * nodes[j];
                    average += weights[i] * weights[j] * Kokkos::log(dx * dx + dy * dy) / 8.0;
                }
            }
        } else {
            average = (logPrimitive(u + a, v + b) - logPrimitive(u - a, v + b)
                       - logPrimitive(u + a, v - b) + logPrimitive(u - a, v - b))
                      / (4.0 * a * b);
        }
        return -(Kokkos::log(scale) + average) / (2.0 * Kokkos::numbers::pi_v<double>);
    }

    /// Mixed primitive of log(sqrt(x^2 + y^2)), odd in each argument and zero on the axes.
    KOKKOS_INLINE_FUNCTION double SlicePoisson::logPrimitive(const double x, const double y) {
        const double a = Kokkos::abs(x);
        const double b = Kokkos::abs(y);
        if (a == 0.0 || b == 0.0) {
            return 0.0;
        }
        const double value = 0.5 * a * b * Kokkos::log(a * a + b * b) - 1.5 * a * b
                             + 0.5 * a * a * Kokkos::atan2(b, a)
                             + 0.5 * b * b * Kokkos::atan2(a, b);
        return (x < 0.0) != (y < 0.0) ? -value : value;
    }

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_FFT2D5_SLICE_POISSON_H
