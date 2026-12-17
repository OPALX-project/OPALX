//
// Class NumericalIntegrator
//   The particle part of one time step, as an exchangeable integration scheme. Each scheme
//   family has a file of its own next to this one, e.g. BorisIntegrators.h.
//
#ifndef OPALX_NUMERICAL_INTEGRATOR_H
#define OPALX_NUMERICAL_INTEGRATOR_H

#include "Distribution/EmittingSamplers.h"
#include "PartBunch/PartBunchFwd.h"
#include "SpaceCharge/SpaceChargeConfig.h"
#include "Steppers/TrackReferenceStep.h"
#include "Utility/IpplTimings.h"

#include <memory>
#include <string>
#include <utility>
#include <vector>

class DataSink;
class OpalBeamline;

namespace opalx::spacecharge {
    class SpaceChargeSolver;
}  // namespace opalx::spacecharge

/**
 * @brief The order of the particle part of one time step: drifts, kicks, the self-field solve,
 *        emission and external fields.
 *
 * ParallelTracker calls advance() once per step and owns the rest of the step: the bunch time,
 * losses, output, stop rules and, through BunchReference, the reference particles,
 * which take the same step for one particle (advanceReference()). Between the operations all
 * particle data are in the reference frame; frame changes happen and close inside
 * solveSelfFields() (the solve frame) and addExternalFields() (the element frames).
 */
class NumericalIntegrator {
public:
    /// What the operations of a step act on. All borrowed; they must outlive the integrator.
    struct Context {
        PartBunch_t& bunch;
        OpalBeamline& beamline;
        opalx::spacecharge::SpaceChargeSolver& spaceChargeSolver;
        EmittingSamplers& emittingSamplers;
        /// Source plane of applySourcePlaneLoss().
        opalx::spacecharge::DirichletPlaneConfig dirichletPlane;
        int minBinEmitted        = 0;      ///< OPTION MINBINEMITTED.
        bool aggressiveStateSync = false;  ///< OPTION AGGRESSIVE_STATE_SYNC.
        /// Output once the self field of a step is set (dumpSelfFields()); none if null.
        DataSink* dataSink = nullptr;
    };

    virtual ~NumericalIntegrator() = default;

    /// @brief Advance all active particles from the bunch time t to t + dt.
    virtual void advance() = 0;

    /**
     * @brief One step of one particle from endTime - dt to endTime in the external fields
     *        @p field only, for the reference particles (BunchReference).
     *
     * The default is the Boris step track_reference::advance(), the single-particle form of both
     * Boris schemes, which differ only in the self field.
     * @param planes Called after each of the two half drifts of the Boris step, with the segment
     *        of path that half drift took (track_reference::Segment) and the state at its end.
     *        RK4 has no drifts: it calls @p planes once after the step, with the states at the
     *        start and at the end of the step.
     */
    virtual track_reference::State advanceReference(
            const track_reference::State& start, double dt, double endTime, double mass,
            double charge, const track_reference::FieldEvaluator& field,
            const track_reference::PlaneEvaluator& planes = {}) const;

protected:
    explicit NumericalIntegrator(Context context);

    /// The bunch, for the kernels of a scheme; its containers are writable.
    const PartBunch_t& bunch() const { return context_m.bunch; }

    /// @brief Drift every particle over half its own dt (PartBunch::pushParticles()).
    void halfDrift();

    /// @brief Momentum kick of every particle over its own dt with the E and B it holds, between
    ///        two spin half rotations (PartBunch::evolveSpinHalfStep()).
    void kick();

    /**
     * @brief Replace E and B of the primary container with its self field at the current
     *        positions and zero those of the other containers (PartBunch::resetFields(), then
     *        SpaceChargeSolver::solveStep()). Collective.
     *
     * The solve takes the self-field request of the element near the primary, if there is one
     * (OpalBeamline::selfFieldRequest(), asked with the step as addExternalFields() gives it to
     * the elements); the samplers of its witness containers then do not count for the emission
     * progress. Elements add to E and B, so this must precede addExternalFields() of the same
     * kick. Particles migrate between ranks only inside this operation. Whether the solve ran is
     * kept for dumpSelfFields().
     */
    void solveSelfFields();

    /**
     * @brief Append the particles born in this step in state @p start, each with its fractional
     *        dt (EmittingSamplers::emit()).
     *
     * A new particle carries no self field in its creation step: the scheme calls this after
     * solveSelfFields(), and new particles start with zero E and B. Witness particles born in the
     * step get theirs from gatherWitnessFields() where a scheme calls it after this (BORIS, RK4).
     */
    void emit(EmissionStart start);

    /**
     * @brief Give the witness containers of this step's self-field request the field of this
     *        step's solve (SpaceChargeSolver::gatherOntoWitnesses()). Collective.
     *
     * A scheme calls it while the witnesses stand at the positions of the time level of the
     * solve: BORIS after the first half drift and emit(), RK4 after emit(), so that a witness
     * particle born in the step gets the field of the step; BORIS-PRESTEP right after
     * solveSelfFields(), before the first half drift. Without a solve with witnesses in this step
     * it costs one check and changes nothing.
     */
    void gatherWitnessFields();

    /**
     * @brief Hand the bunch to DataSink::writeSelfFieldDump() of the context's sink, if there is
     *        one and the solve of this step ran. Collective.
     *
     * A scheme calls it right after gatherWitnessFields(), so that the records of the witness
     * containers hold their self field, and before addExternalFields(), so that E and B hold the
     * self field alone: BORIS after emit() and the gather, BORIS-PRESTEP before the first half
     * drift, RK4 before holdSelfField(). Under BORIS and RK4 the particles born in the step are
     * in the records.
     */
    void dumpSelfFields();

    /**
     * @brief Delete the particles moving backwards behind the source plane
     *        (OpalBeamline::markBackwardParticlesAtSourcePlane()). Collective.
     *
     * Space-charge kicks can push particles behind the cathode, and the loss cannot wait for the
     * cleanup after the step: a scheme calls it before it adds the external fields, so these
     * particles get no further kick.
     */
    void applySourcePlaneLoss();

    /**
     * @brief Add the fields of the elements to E and B (OpalBeamline::applyExternalFields()).
     *        Collective.
     * @param fieldFraction Elements sample their fields at t + fieldFraction dt.
     */
    void addExternalFields(double fieldFraction = 0.5);

    /**
     * @brief Let the elements with planes act on the particles of every container
     *        (OpalBeamline::applyPlanes()), then delete the particles they marked as lost, as
     *        applySourcePlaneLoss() does. Collective.
     * @param endFraction The segment ends at t + endFraction dt: 1/2 for the half drift before
     *        the kick, 1 after it (StraightPath::remaining, StraightPath::momentumAt).
     * @param duration Length of the segment in units of each particle's own dt.
     * @param starts For a segment that is not a drift: the start positions and momenta of the
     *        particles of each container (StraightPath::startR and startP), indexed like the
     *        containers.
     */
    void applyPlanes(
            double endFraction, double duration,
            const std::vector<std::pair<
                    Kokkos::View<Vector_t<double, 3>*>, Kokkos::View<Vector_t<double, 3>*>>>&
                    starts = {});

private:
    Context context_m;
    bool selfFieldsSolved_m = false;  ///< Whether the solve of the last solveSelfFields() ran.

    /// Created in this order, which is the order of their rows in the timing output; they do not
    /// overlap.
    IpplTimings::TimerRef pushTimer_m;
    IpplTimings::TimerRef planesTimer_m;
    IpplTimings::TimerRef spaceChargeTimer_m;
    IpplTimings::TimerRef emissionTimer_m;
    IpplTimings::TimerRef externalFieldsTimer_m;
    IpplTimings::TimerRef spinTimer_m;
    IpplTimings::TimerRef kickTimer_m;
};

/**
 * @brief The integration scheme called @p name, acting on @p context: "BORIS" is BorisMidpoint
 *        (the default), "BORIS-PRESTEP" is BorisPrestep, "RK4" is RungeKutta4.
 * @throws OpalException for an unknown name.
 */
std::unique_ptr<NumericalIntegrator> makeNumericalIntegrator(
        const std::string& name, NumericalIntegrator::Context context);

#endif  // OPALX_NUMERICAL_INTEGRATOR_H
