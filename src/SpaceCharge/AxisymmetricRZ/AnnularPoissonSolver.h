/** @file AnnularPoissonSolver.h
 *  @brief Local electrostatic field solve on a uniform axisymmetric mesh.
 */
#ifndef OPALX_SPACE_CHARGE_ANNULAR_POISSON_SOLVER_H
#define OPALX_SPACE_CHARGE_ANNULAR_POISSON_SOLVER_H

#include <Kokkos_Core.hpp>

#include <cstddef>
#include <optional>

namespace opalx::spacecharge {

    /**
     * @brief Evaluate open-boundary self-fields on cell centres of a uniform annular grid.
     *
     * Each source cell represents a uniformly charged annular volume. The solver applies the
     * finite-cell free-space Green function and takes centred differences of the potential.
     * Opposite-charge reflected annuli optionally model a flat grounded plane perpendicular
     * to the longitudinal axis. The real and image electric fields are available separately
     * so the caller can apply their respective boosts.
     *
     * Each instance owns a geometry-dependent kernel cache and reusable local scratch. An
     * MPI caller supplies the complete reduced charge grid on each rank and can request a
     * distinct axial slab of output on each rank. See \ref axisymmetric_rz_solver for the
     * discretization and its role in tracking.
     */
    class AnnularPoissonSolver {
    public:
        /** @brief Solve-frame electric field at one cell centre, in V/m. */
        struct Field {
            double er;       ///< Radial field from real sources, positive outward.
            double ez;       ///< Axial field from real sources, positive along increasing z.
            double imageEr;  ///< Signed radial field from reflected sources, positive outward.
            double imageEz;  ///< Signed axial field from reflected sources, positive along +z.
        };

        /// Views in the memory space associated with the default Kokkos execution space.
        using ChargeView = Kokkos::View<const double*>;  ///< Borrowed input charge.
        using FieldView  = Kokkos::View<const Field*>;   ///< Reusable solver output.

        AnnularPoissonSolver()                                       = default;
        AnnularPoissonSolver(const AnnularPoissonSolver&)            = delete;
        AnnularPoissonSolver& operator=(const AnnularPoissonSolver&) = delete;

        /**
         * @brief Superpose the fields of all source annuli on a local range of target rows.
         *
         * Radial index @c i and axial index @c k have centres at @f$(i+1/2)\,\Delta r@f$ and
         * @f$(k+1/2)\,\Delta z@f$ relative to the axis and the lower axial edge. Input and output
         * are radial-fastest. Image fields include the opposite source charge sign and
         * are zero when @p cathodeDistance is absent.
         *
         * @param nr Number of radial source cells and target columns, at least one.
         * @param nz Number of axial source rows, at least one.
         * @param dr Radial cell width in solve-frame metres, finite, positive and normal.
         * @param dz Axial cell width in solve-frame metres, finite, positive and normal.
         * @param zBegin First global axial target row, inclusive.
         * @param zEnd Final global axial target row, exclusive.
         * @param cellCharge Complete grid of signed cell charges [C], indexed by @c k*nr+i.
         * @param cathodeDistance Optional signed offset in solve-frame metres from the cathode
         * plane to the lower axial edge of the real grid. Positive places the plane below
         * that edge, zero at the edge, and negative above it.
         *
         * @pre The complete input has @c nr*nz finite charge values. The row range satisfies
         * @f$0\le z_{\mathrm{begin}}\le z_{\mathrm{end}}\le N_z@f$.
         * @return Fields at indices @c (k-zBegin)*nr+i. Equal axial endpoints yield an empty
         * view after argument validation. The result aliases solver-owned storage and is valid
         * for consumption before the next solve on this instance.
         * @throws OpalException If a grid size, row range, input extent, spacing, or cathode
         * offset is invalid, or the derived table sizes or mesh distances exceed the numeric range.
         *
         * @note Work is launched in order on the default Kokkos execution-space instance and
         * can still be running when this function returns. Keep the input allocation and contents
         * valid until the work completes. Order device consumers on the same instance or
         * synchronize before accessing the result from the host or a different execution instance.
         * Calls on one solver instance must be serialized.
         */
        [[nodiscard]] FieldView solve(
                std::size_t nr, std::size_t nz, double dr, double dz, std::size_t zBegin,
                std::size_t zEnd, ChargeView cellCharge,
                std::optional<double> cathodeDistance = std::nullopt);

    private:
        using ScalarView = Kokkos::View<double*>;

        std::size_t nr_m = 0;
        std::size_t nz_m = 0;
        double dr_m      = 0.0;
        double dz_m      = 0.0;
        std::optional<double> imageDistance_m;

        ScalarView kernel_m;
        ScalarView imageKernel_m;
        ScalarView potential_m;
        ScalarView imagePotential_m;
        Kokkos::View<Field*> fields_m;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_ANNULAR_POISSON_SOLVER_H
