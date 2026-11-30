#ifndef OPAL_MATCH_CMD_H
#define OPAL_MATCH_CMD_H

#include <optional>
#include "AbstractObjects/Action.h"
#include "Algorithms/MatchedCovariance.h"

/** Named transverse MATCH of a successful static-magnetic RING COF.
 * ORBIT names the solve; MODEEMITTANCES_N supplies two normalized RMS mode
 * eigenemittances [m], no pi, ordered by ascending positive-imaginary phase.
 * OUTPUT is optional atomic version-1 JSON output. Reports the full mechanical
 * section covariance, conventions and residuals at information level 4.
 * Each execution consumes an independent by-value historical COF snapshot.
 * It does not follow later lattice edits/COF reruns or create a beam. Only one
 * injected source is in scope for later sampling; no 6D equilibrium is claimed.
 * SPACECHARGE=KV opts into an uncoupled transverse coasting equilibrium, using
 * explicit CURRENT [A], EMITTANCES_N in x/y order, and NS kicks per retained body
 * interval. This is an infinite coasting density model, independent of BCHARGE
 * and SIGMAZ. It supplies no longitudinal equilibrium. RF, coupling, tilted
 * sections and overlapping fields remain unsupported. Zero-current mode matching
 * keeps its original API and phase ordering. KV phases are folded eigenphases,
 * not full tunes; integer winding is not inferred from a one-turn matrix.
 * Part 1 validates fixed-energy transverse optics and the negligible-momentum-spread
 * coasting KV regime used by its benchmarks. MOMENTS does not include periodic
 * dispersion correlations for finite momentum spread; a small 4D residual does not
 * establish periodicity of the projected finite-spread bunch covariance. The local
 * section/common-time conversion is not a periodic dispersion calculation.
 * Longitudinal widths remain user inputs, not a matched longitudinal equilibrium.
 * Population-scale cost of global all-particle boundary subdivision is unvalidated;
 * bounded unit-test runtimes do not establish scalable native tracking performance.
 * Periodic dispersion and population-scale boundary-refinement validation are
 * deferred to MATCH Part 2.
 * Failed reruns and clones cannot expose a previous successful result.
 */
class MatchCmd : public Action {
public:
    struct KvDiagnostics {
        double current = 0, updateResidual = 0;
        std::size_t ns = 1, iterations = 0, transportEvaluations = 0;
        OneTurnMap::Matrix matrix{};
    };
    struct Result {
        ClosedOrbitOptics source;
        MatchedCovariance::Result transverse;
        std::optional<KvDiagnostics> kv;
        std::string json;
    };
    MatchCmd();
    MatchCmd* clone(const std::string&) override;
    void execute() override;
    /// Resolve a completed named MATCH; returns a read-only execution snapshot.
    static const Result& findResult(const std::string&);

private:
    MatchCmd(const std::string&, MatchCmd*);
    std::optional<Result> result_m;
};
#endif
