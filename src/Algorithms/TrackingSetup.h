//
// TrackingSetup: what buildTracking() hands to ParallelTracker.
//
#ifndef OPALX_TRACKING_SETUP_H
#define OPALX_TRACKING_SETUP_H

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "Algorithms/BeamStop.h"
#include "Algorithms/MatchedBeam.h"
#include "Distribution/EmittingSamplers.h"
#include "Elements/OpalBeamline.h"
#include "OPALTypes.h"
#include "PartBunch/PartBunchFwd.h"
#include "SpaceCharge/SpaceChargeConfig.h"
#include "Track/RunDescription.h"

class DataSink;

namespace opalx::spacecharge {
    class SpaceChargeSolver;
}  // namespace opalx::spacecharge

/**
 * @brief Everything buildTracking() makes for one RUN and ParallelTracker reads.
 *
 * Made by opalx::run::buildTracking(). The bunch, the space-charge solver and the data sink are
 * owned by opalx::run::RunObjects and borrowed here.
 */
struct TrackingSetup {
    PartBunch_t* bunch = nullptr;  ///< Borrowed particle bunch (one container per beam).
    opalx::spacecharge::SpaceChargeSolver* spaceChargeSolver = nullptr;  ///< Borrowed solver.
    opalx::spacecharge::DirichletPlaneConfig dirichletPlane;  ///< Plane used for particle loss.
    DataSink* dataSink = nullptr;  ///< Borrowed statistics and phase-space output.

    /// The tracked line: the elements built from the run description, placed, with the 3D
    /// lattice files written and the element mapping built.
    OpalBeamline beamline;

    /// Step-size schedule, one entry per DT segment: time step (s), stop path length (m) and
    /// number of steps.
    std::vector<double> dt;
    std::vector<double> sStop;
    std::vector<unsigned long long> maxSteps;
    double sStart = 0;  ///< Path length where tracking starts (m).
    /// The run starts this long before t = 0 (s): the largest time shift of the samplers,
    /// for flat-top pulses centred on the RF reference time.
    double globalPhaseShift = 0;

    /// Per container, the samplers that emit particles during tracking.
    EmittingSamplers emittingSamplers;
    /// Per container, the reference momentum [beta*gamma] set on BEAM for a file
    /// distribution; an empty entry uses the bunch mean.
    std::vector<std::optional<Vector_t<double, 3>>> beamReferenceMomenta;

    std::vector<BeamStop> beamStops;  ///< Per container: ZSTOP, TURNS, EKINSTOP, UNTILMAXSTEPS.

    /// The tracked line is a RING: the reference particles count their passes through their
    /// launch planes (BunchReference::setLaunchPlanes()).
    bool closedLine = false;

    /// TRACK CLOSEDORBIT: before tracking, move each beam onto the closed orbit of its
    /// reference and write its optics (BunchReference::findClosedOrbits()).
    bool closedOrbit = false;
    /// Per container, what its BEAM MATCH asks for; empty without one.
    std::vector<std::optional<matched_beam::Request>> matches;
    /// Base name of the output files, for <inputBasename>_closedorbit.sdds.
    std::string inputBasename;

    /// Name of the integration scheme of the particle part of a step (makeNumericalIntegrator()).
    std::string timeIntegrator = "BORIS";

    /// OPTION values of this RUN (output frequencies, particle loss, ...).
    opalx::run::OptionValues options;

    /// DUMPEMFIELDS field maps, written when tracking starts.
    std::vector<opalx::run::EMFieldDumpDescription> emFieldDumps;
};

#endif  // OPALX_TRACKING_SETUP_H
