/**
 * @file BeamBeamReport.h
 * @brief What a BEAMBEAM element reports about one run: the BB-DIAG lines.
 */
#ifndef OPALX_ABS_BEAMLINE_BEAM_BEAM_REPORT_H
#define OPALX_ABS_BEAMLINE_BEAM_BEAM_REPORT_H

#include "PartBunch/PartBunchFwd.h"

#include <cstddef>
#include <optional>
#include <string>

struct StepTime;

namespace opalx::spacecharge {
    struct SelfFieldRequest;
}  // namespace opalx::spacecharge

/**
 * @brief The reporting state of one BEAMBEAM element in one run: what was printed last, whether
 *        the charge-density snapshot was asked for, and how many steps the element was asked.
 *
 * The element hands record() every request it returns. On rank 0 a "BB-DIAG" line is printed
 * when the reported state changes: whether the mirror is on, whether the source receives the
 * field, and for each witness container whether it is active and its global particle count. The
 * line also names the step and its time. finish() prints the number of steps the element was
 * asked and the number of them with the mirror. The counts come from the bunch without a
 * reduction; they are those at the start of the step, before its emission.
 *
 * Nothing here changes a request, except that askSnapshot() answers true once per run. Every
 * rank keeps the same state; only printing is limited to rank 0.
 */
class BeamBeamReport {
public:
    /// A new run of @p bunch, which may be null (no witness states then); forgets the last one.
    void start(const PartBunch_t* bunch);

    /// @return True the first time it is called in a run.
    bool askSnapshot();

    /// Report the request @p request the element returns for the step @p time.
    void record(const StepTime& time, const opalx::spacecharge::SelfFieldRequest& request);

    /// Print the closing line of the run once.
    void finish();

private:
    const PartBunch_t* bunch_m = nullptr;
    bool snapshotAsked_m       = false;
    bool finished_m            = false;
    std::size_t stepsAsked_m   = 0;
    std::size_t stepsMirror_m  = 0;
    /// The reported state of the last printed line; empty before the first.
    std::optional<std::string> lastState_m;
};

#endif  // OPALX_ABS_BEAMLINE_BEAM_BEAM_REPORT_H
