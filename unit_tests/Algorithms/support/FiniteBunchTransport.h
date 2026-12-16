/** @file FiniteBunchTransport.h
 * Test-only finite-bunch RMS prototype; not part of the installed coasting KV API.
 * Retained with its numerical studies until finite-bunch MATCH is integrated.
 */
#ifndef OPALX_TEST_FINITE_BUNCH_TRANSPORT_H
#define OPALX_TEST_FINITE_BUNCH_TRANSPORT_H
#include "Algorithms/SpaceChargeTransport.h"
namespace opalx::maps {
    /** @brief Density and kick diagnostics from one actual covariance propagation. */
    struct SpaceChargeTransportStep {
        SpaceChargeMatrix midpointCovariance, exitCovariance;  ///< Common-time canonical charts.
        SpaceChargeKick kick;  ///< Recomputed from this pass's midpoint covariance, never cached.
    };
    struct SpaceChargeTransportResult {
        SpaceChargeMatrix covariance;  ///< Common-time canonical covariance at plan exit.
        tps::Map<double>
                polynomial;  ///< Frozen-along-this-pass product, canonical entrance to exit.
        std::vector<SpaceChargeTransportStep> steps;
    };

    /**
     * @brief Propagate full 6D covariance with midpoint-density analytic RMS Strang kicks.
     *
     * For each h, column-vector ordering is M_right*K(h,Sigma_mid)*M_left:
     * \f[\Sigma_{mid}=M_L\Sigma_{in}M_L^T,\quad
     *     \Sigma_{kick}=K\Sigma_{mid}K^T,\quad
     *     \Sigma_{out}=M_R\Sigma_{kick}M_R^T.\f]
     * Every kick recomputes the 3D density/rest tensor from the transported full covariance;
     * neither transverse nor longitudinal widths are frozen across slices. During the pure
     * momentum kick positions do not change, so its spatial density is constant. No implicit
     * inner iteration is needed for that subflow. Charge is the signed physical total [C].
     *
     * The result polynomial holds the self-field coefficients along THIS covariance trajectory;
     * it is not the derivative of the nonlinear covariance evolution and is not valid for a
     * different input distribution without rerunning this function. External half-maps are cached
     * in the plan; density/kicks are not. This is a single pass, not a periodic matching solve.
     * For smooth sufficiently accurate external maps/quadrature, NS refinement is second order
     * for the closed RMS model; FD, reference tracking and model errors set separate floors.
     * Initial covariance must be SPD in plan.entrance()'s common-time canonical chart. All outputs
     * are local values; exceptions publish no partial result. Active Kokkos, serialized host.
     * @param plan Cached actual external half-maps and midpoint coordinate systems.
     * @param initialCanonicalCovariance Full centered 6D covariance at the plan entrance.
     * @param profile Uniform spatial ellipsoid or Gaussian RMS closure.
     * @param totalCharge Signed physical bunch charge [C], constant across all slices.
     * @param quadrature Dimensionless tensor integration controls, independent of NS.
     * @return Exit covariance, frozen-along-this-pass polynomial and slice diagnostics.
     * @test TestSpaceChargeTransport checks actual half-maps, midpoint density, independent
     * moment-ODE convergence, provenance, zero current, rejection paths and MPI consistency.
     */
    SpaceChargeTransportResult transportSpaceCharge(
            const SpaceChargeTransportPlan& plan,
            const SpaceChargeMatrix& initialCanonicalCovariance,
            opalx::spacecharge::analytic3d::Profile profile, double totalCharge,
            const opalx::spacecharge::analytic3d::IntegrationSettings& quadrature = {});
}  // namespace opalx::maps
#endif
