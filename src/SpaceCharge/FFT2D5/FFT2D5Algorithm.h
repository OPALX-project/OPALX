/**
 * @file FFT2D5Algorithm.h
 * @brief The 2.5D space-charge solver: transverse slice fields along a reference path.
 */

#ifndef OPALX_SPACE_CHARGE_FFT2D5_ALGORITHM_H
#define OPALX_SPACE_CHARGE_FFT2D5_ALGORITHM_H

#include "PartBunch/ParticleContainer.hpp"
#include "SpaceCharge/FFT2D5/LineDensity.h"
#include "SpaceCharge/FFT2D5/ReferencePath.h"
#include "SpaceCharge/FFT2D5/SliceGrid.h"
#include "SpaceCharge/FFT2D5/SlicePoisson.h"
#include "SpaceCharge/SpaceChargeAlgorithm.h"
#include "SpaceCharge/SpaceChargeConfig.h"

#include <array>
#include <memory>
#include <span>
#include <vector>

class BunchStateHandler;

namespace opalx::spacecharge {

    /**
     * @brief Space charge from independent open-boundary transverse slices along a lab path.
     *
     * Each particle is projected onto the reference path (ReferencePath) to path coordinates
     * (x, y, s). Charge is deposited on the (x, y, s) grid (SliceGrid), every slice is solved
     * for E_x, E_y with the free-space 2D Green function (SlicePoisson), and the longitudinal
     * field follows from the line density (LineDensity). The particle gets
     * E = (E_x, E_y, E_s) and B = beta t x E / c in the local basis (b, n, t), rotated to its
     * container's reference axes; positions stay in the reference frame and are mapped to the
     * lab in the kernels, so no container changes frame.
     *
     * Particles outside the transverse box deposit nothing and get no transverse field, but get
     * E_s; invalid particles are skipped and get zero fields. With several ranks the particles
     * migrate to the rank owning their slices.
     *
     * The path, grid and FFT plans are built by initialize() on the first solve, not by the
     * constructor: without REFPATHFNAME the path is the design path that the OrbitThreader
     * writes after the solver is constructed.
     */
    class FFT2D5Algorithm final : public SpaceChargeAlgorithm {
    public:
        using ParticleContainer = ::ParticleContainer<double, 3>;
        using Vector            = ippl::Vector<double, 3>;

        /// Path coordinates (x, y, s) [m] and nearest segment of the local particles.
        struct Projection {
            Kokkos::View<Vector*> local;
            Kokkos::View<std::size_t*> segment;
        };

        /// @throws OpalException for invalid settings.
        FFT2D5Algorithm(
                FFT2D5Config config, std::span<ParticleContainer* const> particles,
                std::shared_ptr<const BunchStateHandler> bunchState);

        [[nodiscard]] SpaceChargeSolveResult solve(const SpaceChargeSolveContext& context) override;

        /**
         * @brief Load the reference path and build the grid, line density and FFT plans once;
         *        solve() calls it.
         * @throws OpalException for an unreadable reference path or a grid that does not fit
         *         the ranks.
         */
        void initialize();
        [[nodiscard]] bool initialized() const { return workspace_m != nullptr; }

        // Stages of one solve in call order, public for tests.

        /**
         * @brief Project the active containers onto the path; migrate them with several ranks.
         * @throws OpalException, before anything is modified, if an open path does not cover
         *         every valid particle.
         */
        void projectParticles(const SpaceChargeSolveContext& context);
        /// @throws OpalException for a zero or non-finite step time step, or a zero charge.
        void depositCharge(const SpaceChargeSolveContext& context);
        void solveFields();
        void gatherFields(const SpaceChargeSolveContext& context);

        // Components, valid after initialize().
        [[nodiscard]] const ReferencePath& path() const { return workspace().path; }
        [[nodiscard]] const SliceGrid& grid() const { return workspace().grid; }
        [[nodiscard]] const LineDensity& lineDensity() const { return workspace().lineDensity; }
        /// Valid for the first getLocalNum() particles of container @p index.
        [[nodiscard]] const Projection& projection(std::size_t index) const {
            return projections_m.at(index);
        }

    private:
        struct Workspace {
            explicit Workspace(const FFT2D5Config& config);
            ReferencePath path;
            SliceGrid grid;
            LineDensity lineDensity;
            SlicePoisson poisson;
        };

        /// @throws OpalException if initialize() has not run.
        Workspace& workspace() const;
        void projectActive(const SpaceChargeSolveContext& context, bool afterMigration);
        void reserveProjection(std::size_t index);

        FFT2D5Config config_m;
        std::vector<ParticleContainer*> particles_m;
        std::shared_ptr<const BunchStateHandler> bunchState_m;
        std::unique_ptr<Workspace> workspace_m;
        double coupling_m;  ///< g / (4 pi eps0) of the longitudinal field [m/F]
        std::vector<Projection> projections_m;
        std::array<IpplTimings::TimerRef, 8> timers_m;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_FFT2D5_ALGORITHM_H
