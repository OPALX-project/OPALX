// Copyright (c) 2026, Paul Scherrer Institute, Villigen PSI, Switzerland
#ifndef OPAL_COF_CMD_H
#define OPAL_COF_CMD_H
#include <memory>
#include <optional>
#include "AbstractObjects/Action.h"
#include "Algorithms/ClosedOrbitOptics.h"
#include "Algorithms/TransverseKvMatcher.h"

/** Named, single-statement static-magnetic 4D closed-orbit solve.
 * A successful execution stores an independent launch snapshot on this object.
 * OUTPUT optionally names one JSON file; no orbit or text sidecars are produced.
 * The version-1 opalx.closed_orbits export contains species metadata and one
 * beam-identified orbit with section, launch, solver, optics and return diagnostics.
 * Numerical stability diagnostics do not certify map convergence or confinement.
 * Successful commands also retain their independently prepared external lattice
 * and empty initialization container for subsequent KV MATCH half-map construction.
 * These are released on rerun/replacement before runtime finalization. Ray/model
 * work is rank-zero; MPI ranks retain equivalent prepared occurrences.
 */
class CofCmd : public Action {
public:
    CofCmd();
    CofCmd* clone(const std::string& name) override;
    void execute() override;
    /// Resolve a completed named solve; templates and unrelated objects are rejected.
    static const ClosedOrbitInitialState& findResult(const std::string& name);

    /// Typed optics for a particular successful execution; no implicit ray solve.
    static const ClosedOrbitOptics& findOptics(const std::string& name);

    /// Rank-zero host solve using the independent runtime lattice retained by this COF.
    /// Later edits to input elements/BEAM are not followed. All results remain values.
    static opalx::maps::TransverseKvMatcher::Result matchKv(
            const std::string& name, double current, const std::array<double, 2>& emittances,
            const opalx::maps::SpaceChargeTransportSettings&,
            const opalx::maps::TransverseKvMatcher::Settings&);

private:
    CofCmd(const std::string& name, CofCmd* parent);
    std::optional<ClosedOrbitOptics> result_m;
    struct Runtime;
    std::shared_ptr<Runtime> runtime_m;
};
#endif
