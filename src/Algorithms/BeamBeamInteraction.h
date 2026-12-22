/**
 * @file BeamBeamInteraction.h
 * @brief Per-run collective behavior of a placed BeamBeam element.
 */

#ifndef OPALX_BeamBeamInteraction_HH
#define OPALX_BeamBeamInteraction_HH

#include "AbsBeamline/BeamBeamDefinitions.h"
#include "Algorithms/CoordinateSystemTrafo.h"
#include "Algorithms/ElementInteraction.h"
#include "PartBunch/PartBunch.h"
#include "SpaceCharge/SpaceChargeSolveContext.h"
#include "Utility/IpplTimings.h"

#include <memory>
#include <optional>
#include <string>

class BeamBeam;
class BeamBeamWindowAnimation;
namespace opalx::spacecharge {
    class BeamBeamFieldServices;
}

namespace BEAMBEAM::detail {
    /// Map witness-local positions [m] to the primary's Cartesian field mesh.
    CoordinateSystemTrafo witnessToBeamFrame(
            const CoordinateSystemTrafo& referenceToBeam,
            const ParticleContainer<double, 3>& source,
            const ParticleContainer<double, 3>& witness);

    /// Collective gather; return positions and fields in the witness frame after migration.
    void gatherWitnessFields(
            const CoordinateSystemTrafo& witnessToBeam, ParticleContainer<double, 3>& witness,
            opalx::spacecharge::BeamBeamFieldServices& fields);
}  // namespace BEAMBEAM::detail

/**
 * @brief Stateful, element-scoped execution of the BeamBeam collective interaction.
 *
 * A BeamBeam element owns immutable input and placement data. This object owns
 * the mutable window, mesh, source/witness and diagnostic state for one tracking
 * run. It is created through ElementBase::createInteraction() and is never known
 * by the tracker as a concrete type.
 */
class BeamBeamInteraction final : public ElementInteraction {
public:
    /// Construct inactive per-run state without opening diagnostic output.
    /// @param element Borrowed placement/configuration; must outlive this interaction.
    explicit BeamBeamInteraction(const BeamBeam& element);
    ~BeamBeamInteraction() override;

    ElementInteractionResult execute(
            ElementInteractionPhase phase, ElementInteractionContext& context) override;

    bool freezesFieldMesh() const noexcept override;
    bool suppressesDefaultSelfField() const noexcept override;

private:
    using FieldServices = opalx::spacecharge::BeamBeamFieldServices;
    struct SavedFieldDomainState {
        Vector_t<double, 3> origin, lower, upper, spacing;
    };
    struct LongitudinalExtent {
        double tail = 0.0;
        double head = 0.0;
    };

    bool computeSelfFields(ElementInteractionContext& context);
    void checkInRegion(ElementInteractionContext& context, FieldServices& fields);
    std::optional<BEAMBEAM::ActualGeometry> detectWindow(
            ElementInteractionContext& context, const ippl::Vector<double, 3>& rmin,
            const ippl::Vector<double, 3>& rmax);
    LongitudinalExtent computeLongitudinalExtent(
            double bunchS, const ippl::Vector<double, 3>& rmin,
            const ippl::Vector<double, 3>& rmax) const;

    void enterWindow(const BEAMBEAM::ActualGeometry& geometry, PartBunch_t& bunch, Inform& message);
    void leaveWindow(PartBunch_t& bunch, Inform& message, FieldServices& fields);
    void applyWindowConfig(
            const BEAMBEAM::ActualGeometry& geometry, PartBunch_t& bunch, FieldServices& fields,
            bool captureChargeDensity = false) const;
    std::optional<double> performWindowEntryTransition(
            ElementInteractionContext& context, FieldServices& fields);
    void validateCopiedCharge(double referenceCharge, FieldServices& fields) const;
    void dumpTransitionSnapshot(
            const std::string& snapshotKind, PartBunch_t& bunch, FieldServices& fields);

    void computeWindowSelfFields(ElementInteractionContext& context, FieldServices& fields);
    void updateWindowMesh(
            const CoordinateSystemTrafo& referenceToBeamCSTrafo, PartBunch_t& bunch,
            FieldServices& fields);
    void transformWitnessPositionsToSourceFrame(
            const CoordinateSystemTrafo& referenceToBeamCSTrafo, PartBunch_t& bunch,
            bool toSourceFrame) const;
    /** @brief Cover newborn witnesses before gathering primary-only fields.
     * If the transverse envelope grows after emission, repeat the solve with the
     * saved pre-emission time/frame state. Witness charge never enters deposition.
     * The fixed longitudinal window is unchanged; the solver's collective stencil
     * guard rejects uncovered particles rather than wrapping or clamping them.
     */
    void gatherFieldsToWitnessContainers(ElementInteractionContext& context, Inform& message);

    void logDiagnostics(PartBunch_t& bunch, bool force = false);
    void renderWindowFrame(
            double bunchTailS, double bunchHeadS, const BEAMBEAM::ActualGeometry& geometry);

    const BeamBeam& element_m;

    IpplTimings::TimerRef windowTimer_m;
    IpplTimings::TimerRef entryTransitionTimer_m;
    IpplTimings::TimerRef meshSetupTimer_m;
    IpplTimings::TimerRef selfFieldTimer_m;
    IpplTimings::TimerRef witnessGatherTimer_m;
    IpplTimings::TimerRef transitionDumpTimer_m;

    BEAMBEAM::Runtime<SavedFieldDomainState> state_m;
    BEAMBEAM::Diagnostics diagnostics_m;
    std::optional<Vector_t<double, 3>> transverseMeshLower_m;
    std::optional<Vector_t<double, 3>> transverseMeshUpper_m;
    std::optional<CoordinateSystemTrafo> referenceToBeamCSTrafo_m;
    /// Owned snapshot of the pre-emission solve; never retain a borrowed call-context pointer.
    std::optional<opalx::spacecharge::SpaceChargeStepState> lastSolveStep_m;
    std::vector<std::uint8_t> lastSolveActivity_m;
    std::optional<bool> lastDiagnosticActive_m;
    std::optional<bool> lastDiagnosticSourceActive_m;
    std::optional<bool> lastDiagnosticCopyActive_m;
    std::optional<bool> lastDiagnosticSourceOverlap_m;
    std::optional<std::string> lastDiagnosticSignature_m;
    /// Rank-zero animation is allocated only on the first requested frame.
    bool windowAnimationFailed_m = false;
    std::unique_ptr<BeamBeamWindowAnimation> windowAnimation_m;
};

#endif  // OPALX_BeamBeamInteraction_HH
