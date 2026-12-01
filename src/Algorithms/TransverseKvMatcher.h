/** @file TransverseKvMatcher.h @brief Host fixed-current coasting-KV periodic covariance. */
#ifndef OPALX_TRANSVERSE_KV_MATCHER_H
#define OPALX_TRANSVERSE_KV_MATCHER_H

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>
#include "Algorithms/MatchedCovariance.h"
#include "Algorithms/SpaceChargeTransport.h"

namespace opalx::maps {
    /**
     * @brief Outer density iteration around the existing linear covariance solve.
     *
     * Initial scope: uncoupled transverse coasting KV in static external fields, at constant
     * current and reference energy, with aligned sections and zero normal magnetic field. Canonical
     * coordinates are (x,pi_x,y,pi_y), positions [m], momenta p/(mc). The caller explicitly
     * identifies equivalent local entrance/exit coordinates (one turn or one symmetry cell).
     * The caller supplies a static lattice: its Jacobian alone cannot certify time-independent
     * focusing gradients. No orbit closure, lattice symmetry or longitudinal equilibrium is
     * inferred.
     *
     * Each retained interval uses the existing actual external half-maps. Extract the
     * fixed-delta, fixed-arrival transverse block from their SECTION-SLOPE drafts and
     * convert momenta using their reference U=beta*gamma. Do not take the transverse
     * block of a full common-time 6D map: setting its longitudinal canonical momentum
     * to zero would impose a different gauge-dependent longitudinal constraint.
     *
     * For X=sqrt(Sigma_xx), Y=sqrt(Sigma_yy), current magnitude I [A], and
     * I_A=4*pi*epsilon_0*massEV*c/abs(chargeE), define
     * \f[K=2I/(I_A U^3),\quad S_x=K/[2X(X+Y)],\quad S_y=K/[2Y(X+Y)].\f]
     * At each external midpoint the TPS kick is pi_i += h*U*S_i*q_i. The spatial
     * density is recomputed from the transported covariance. I stays fixed: no
     * finite-bunch length, charge conversion, longitudinal reset or 3D equilibrium.
     *
     * match() repeatedly solves the frozen period map with MatchedCovariance. Updates
     * interpolate per-plane Twiss beta/alpha and reconstruct gamma=(1+alpha^2)/beta,
     * preserving the prescribed normalized RMS emittances exactly in real arithmetic.
     * Plane labels remain x/y even if eigenphase ordering changes. Convergence requires
     * both a nonlinear pass residual and a frozen-map update residual, followed by a
     * fresh transport. A converged result certifies these numerical checks, not collective
     * envelope stability, particle tracking accuracy or existence/uniqueness of a match.
     * For D=diag(sqrt(Sigma_ii)), both residuals use
     * \f[r(A,\Sigma)=\|D^{-1}(A-\Sigma)D^{-1}\|_F/2.\f]
     * A is the propagated covariance or frozen-map matched covariance, respectively.
     *
     * Host-only, active Kokkos and serialized TPS algebra; owns value snapshots and must
     * be destroyed before runtime finalization. The core has no MPI collectives;
     * MatchCmd supplies the parser and broadcasts verified value results.
     * Overlaps remain deferred: source plans must come from the isolated-field builder.
     * @test TestDbaKvSpaceCharge checks independent KV solutions, NS convergence,
     * seeds/damping, failures, fixed actions and exact cross-rank results.
     */
    class TransverseKvMatcher {
    public:
        using Matrix = MatchedCovariance::Matrix;
        struct Settings {
            std::size_t maximumIterations = 128;  ///< Maximum frozen-map inner solves.
            double damping = .5;  ///< Twiss update fraction in (0,1]; no convergence guarantee.
            double periodicTolerance = 1e-8;     ///< Diagonally scaled pass residual ceiling.
            double updateTolerance   = 1e-8;     ///< Same metric for the frozen-map update.
            MatchedCovariance::Settings linear;  ///< Existing linear acceptance, unchanged.
        };
        struct Pass {
            Matrix covariance;  ///< At physical exit, interpreted through the declared boundary.
            tps::Map<double> polynomial;  ///< Frozen along THIS covariance trajectory.
        };
        struct Iteration {
            std::size_t index;
            double periodicResidual, updateResidual;
        };
        enum class Status { Converged, IterationLimit, RejectedMap };
        struct Solution {
            Matrix covariance;            ///< Entrance canonical covariance, fixed x/y actions.
            tps::Map<double> polynomial;  ///< Fresh final physical-entrance to physical-exit map.
            std::array<double, 2> planePhases;  ///< Positive-imaginary fractional phases, x/y.
            double periodicResidual, updateResidual;
            /// Fresh accepted frozen-map solve, in x/y plane order and the solver's
            /// numerical scales. Its covariance can differ from the accepted outer
            /// covariance above by the verified update residual.
            MatchedCovariance::Result diagnostics;
        };
        struct Result {
            Status status = Status::IterationLimit;
            std::optional<Solution>
                    solution;  ///< Present ONLY after successful fresh verification.
            std::vector<Iteration> iterations;
            std::size_t transportEvaluations = 0;
            std::string message;
        };

        /** @brief Cache transverse actual half-maps from a validated isolated-field plan.
         * @param plan Existing immutable NS plan; no FD rays are retraced here.
         * @param periodicBoundaryId Explicit declaration that local exit x/y coordinates are
         * identified with local entrance coordinates, e.g. a verified DBA symmetry cell.
         * @throws OpalException Empty boundary/plan, coupling, tilted sections, nonconstant
         * reference momentum, normal B, time-dependent transverse block or nonfinite data.
         */
        TransverseKvMatcher(
                const SpaceChargeTransportPlan& plan, const std::string& periodicBoundaryId);
        /** @brief One coasting-KV pass with fresh midpoint density and fixed current.
         * @param covariance SPD uncoupled canonical entrance covariance.
         * @param current Nonnegative physical current magnitude [A].
         * @return Exit covariance and its trajectory-dependent TPS map.
         * @throws OpalException Invalid covariance/current or unrepresentable transport.
         */
        Pass transport(const Matrix& covariance, double current) const;
        /** @brief Match a fixed current with prescribed normalized RMS x/y emittances.
         * @param current Nonnegative physical current magnitude [A].
         * @param emittances Positive normalized RMS x/y emittances [m], without pi.
         * @param settings Damping, resource limits and convergence/linear acceptance.
         * Linear-setting validation failures are reported as RejectedMap diagnostics.
         * @param initial Optional SPD uncoupled Twiss-shape seed; its plane blocks are
         * rescaled to the prescribed emittances. Otherwise start from the zero-current match.
         * @return Diagnostics and, only on convergence, a fresh verified solution. Iteration
         * limit/rejected frozen maps are explicit failures, not evidence of nonexistence.
         * @throws OpalException Invalid current, outer settings, seed or prescribed emittances.
         */
        Result match(
                double current, const std::array<double, 2>& emittances, const Settings& settings,
                const std::optional<Matrix>& initial = {}) const;
        Result match(double current, const std::array<double, 2>& emittances) const {
            return match(current, emittances, Settings{});
        }
        const std::string& periodicBoundaryId() const { return boundaryId_m; }

    private:
        struct Slice {
            tps::Map<double> left, right;
            tps::PhaseSpaceChart midpoint;
            double length;
        };
        std::vector<Slice> slices_m;
        Matrix zeroCurrentMatrix_m{};
        double momentum_m, perveancePerAmp_m;
        std::string boundaryId_m;
        MatchedCovariance::Result linearMatch(
                const Matrix&, const std::array<double, 2>&,
                const MatchedCovariance::Settings&) const;
    };
}  // namespace opalx::maps
#endif
