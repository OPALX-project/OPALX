//
// Class NumericalIntegrator
//   The operations of a step and the factory makeNumericalIntegrator(); the schemes are in
//   their own files, e.g. BorisIntegrators.h.
//
#include "Steppers/NumericalIntegrator.h"

#include "Distribution/EmittingSamplers.h"
#include "Elements/OpalBeamline.h"
#include "PartBunch/PartBunch.h"
#include "SpaceCharge/SpaceChargeSolver.h"
#include "Steppers/BorisIntegrators.h"
#include "Steppers/RungeKuttaIntegrator.h"
#include "Structure/DataSink.h"
#include "Utilities/OpalException.h"

#include <functional>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

NumericalIntegrator::NumericalIntegrator(Context context)
    : context_m(std::move(context)),
      pushTimer_m(IpplTimings::getTimer("Step: push")),
      planesTimer_m(IpplTimings::getTimer("Step: planes")),
      spaceChargeTimer_m(IpplTimings::getTimer("Step: space charge")),
      emissionTimer_m(IpplTimings::getTimer("Step: emission")),
      externalFieldsTimer_m(IpplTimings::getTimer("Step: ext. fields")),
      spinTimer_m(IpplTimings::getTimer("Step: spin")),
      kickTimer_m(IpplTimings::getTimer("Step: kick")) {}

void NumericalIntegrator::halfDrift() {
    IpplTimings::startTimer(pushTimer_m);
    context_m.bunch.pushParticles();
    IpplTimings::stopTimer(pushTimer_m);
}

void NumericalIntegrator::kick() {
    // The two spin half rotations see the momentum before and after the kick.
    IpplTimings::startTimer(spinTimer_m);
    context_m.bunch.evolveSpinHalfStep();
    IpplTimings::stopTimer(spinTimer_m);

    IpplTimings::startTimer(kickTimer_m);
    context_m.bunch.kickParticles();
    IpplTimings::stopTimer(kickTimer_m);

    IpplTimings::startTimer(spinTimer_m);
    context_m.bunch.evolveSpinHalfStep();
    IpplTimings::stopTimer(spinTimer_m);
}

void NumericalIntegrator::solveSelfFields() {
    IpplTimings::startTimer(spaceChargeTimer_m);
    PartBunch_t& bunch = context_m.bunch;
    bunch.resetFields();
    // The bunch time is still the one at the start of the step.
    const StepTime time{
            bunch.getT(), bunch.getdT(), static_cast<long long>(bunch.getGlobalTrackStep()), 0.5};
    std::optional<opalx::spacecharge::SelfFieldRequest> request =
            context_m.beamline.selfFieldRequest(bunch, time);
    const std::vector<std::size_t> witnesses =
            request ? request->witnesses : std::vector<std::size_t>();
    selfFieldsSolved_m = context_m.spaceChargeSolver.solveStep(
            bunch, context_m.minBinEmitted,
            [this, &witnesses] {
                return context_m.emittingSamplers.spaceChargeEmissionProgress(
                        context_m.bunch.getT(), context_m.aggressiveStateSync, witnesses);
            },
            std::move(request));
    IpplTimings::stopTimer(spaceChargeTimer_m);
}

void NumericalIntegrator::emit(EmissionStart start) {
    IpplTimings::startTimer(emissionTimer_m);
    context_m.emittingSamplers.emit(
            context_m.bunch, context_m.beamline, context_m.bunch.getT(), context_m.bunch.getdT(),
            start);
    IpplTimings::stopTimer(emissionTimer_m);
}

void NumericalIntegrator::gatherWitnessFields() {
    // Checked before the timer, whose start and stop may fence.
    if (!context_m.spaceChargeSolver.witnessFieldsReady()) return;
    IpplTimings::startTimer(spaceChargeTimer_m);
    context_m.spaceChargeSolver.gatherOntoWitnesses(context_m.bunch);
    IpplTimings::stopTimer(spaceChargeTimer_m);
}

void NumericalIntegrator::dumpSelfFields() {
    if (selfFieldsSolved_m && context_m.dataSink != nullptr)
        context_m.dataSink->writeSelfFieldDump(context_m.bunch);
}

void NumericalIntegrator::applySourcePlaneLoss() {
    IpplTimings::startTimer(externalFieldsTimer_m);
    const size_t nSourceMarked = context_m.beamline.markBackwardParticlesAtSourcePlane(
            context_m.bunch, context_m.dirichletPlane);
    if (nSourceMarked > 0) {
        Inform m("NumericalIntegrator::applySourcePlaneLoss");
        context_m.bunch.deleteInvalidParticles(true, m, "backward source-plane particles");
    }
    IpplTimings::stopTimer(externalFieldsTimer_m);
}

void NumericalIntegrator::addExternalFields(double fieldFraction) {
    IpplTimings::startTimer(externalFieldsTimer_m);
    context_m.beamline.applyExternalFields(context_m.bunch, fieldFraction);
    IpplTimings::stopTimer(externalFieldsTimer_m);
}

void NumericalIntegrator::applyPlanes(
        double endFraction, double duration,
        const std::vector<
                std::pair<Kokkos::View<Vector_t<double, 3>*>, Kokkos::View<Vector_t<double, 3>*>>>&
                starts) {
    // A line without elements with planes costs nothing, not even the sum over the ranks below.
    if (!context_m.beamline.hasPlanes()) return;
    IpplTimings::startTimer(planesTimer_m);
    PartBunch_t& bunch = context_m.bunch;
    StraightPath path;
    path.stepEnd       = bunch.getT() + bunch.getdT();
    path.remaining     = 1.0 - endFraction;
    path.duration      = duration;
    path.momentumAt    = endFraction < 1.0 ? 0.0 : 1.0;
    size_t localMarked = 0;
    for (size_t ci = 0; ci < bunch.getNumParticleContainers(); ++ci) {
        if (!starts.empty()) std::tie(path.startR, path.startP) = starts[ci];
        localMarked += context_m.beamline.applyPlanes(bunch, ci, path);
    }
    size_t marked = 0;
    ippl::Comm->allreduce(localMarked, marked, 1, std::plus<size_t>());
    if (marked > 0) {
        Inform m("NumericalIntegrator::applyPlanes");
        bunch.deleteInvalidParticles(true, m, "elements with planes");
    }
    IpplTimings::stopTimer(planesTimer_m);
}

track_reference::State NumericalIntegrator::advanceReference(
        const track_reference::State& start, double dt, double endTime, double mass, double charge,
        const track_reference::FieldEvaluator& field,
        const track_reference::PlaneEvaluator& planes) const {
    return track_reference::advance(start, dt, endTime, mass, charge, field, planes);
}

std::unique_ptr<NumericalIntegrator> makeNumericalIntegrator(
        const std::string& name, NumericalIntegrator::Context context) {
    if (name == "BORIS") return std::make_unique<BorisMidpoint>(std::move(context));
    if (name == "BORIS-PRESTEP") return std::make_unique<BorisPrestep>(std::move(context));
    if (name == "RK4") return std::make_unique<RungeKutta4>(std::move(context));
    throw OpalException("makeNumericalIntegrator", "Unknown time integrator \"" + name + "\".");
}
