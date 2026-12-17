/**
 * @file BeamBeamReport.h
 * @brief What a BEAMBEAM element reports about one run: the BB-DIAG lines and, with VISUALIZE,
 *        the text animation of the crossing.
 */
#ifndef OPALX_ABS_BEAMLINE_BEAM_BEAM_REPORT_H
#define OPALX_ABS_BEAMLINE_BEAM_BEAM_REPORT_H

#include "PartBunch/PartBunchFwd.h"
#include "Utilities/BeamBeamWindowAnimation.h"

#include <cstddef>
#include <memory>
#include <optional>
#include <string>

class CoordinateSystemTrafo;
struct SelfFieldQuery;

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
 * With VISUALIZE every recorded step costs one reduction over the source particles, for the
 * extent of the source along the element axis (longitudinalExtent()). While that extent overlaps
 * the element, rank 0 draws a frame of BeamBeamWindowAnimation in the element frame: the element
 * from 0 to L, the IP at L/2, the source and its extent, and the mirror while it is on. The
 * frames go to the terminal and to data/collision_ascii_frames.txt.
 *
 * Nothing here changes a request, except that askSnapshot() answers true once per run, in the
 * first step with the mirror. Every rank keeps the same state; only printing is limited to rank 0.
 */
class BeamBeamReport {
public:
    /// Longitudinal extent of a container [m].
    struct Extent {
        double tail = 0.0;  ///< Smallest z.
        double head = 0.0;  ///< Largest z.
    };

    /**
     * @brief A new run of @p bunch, which may be null (no witness states and no animation then);
     *        forgets the last one.
     * @param visualize VISUALIZE: draw the animation.
     */
    void start(const PartBunch_t* bunch, bool visualize);

    /// @return True the first time it is called in a run. The element calls it only in steps
    ///         whose request has the mirror.
    bool askSnapshot();

    /**
     * @brief Report the request @p request the element of length @p length [m] returns for the
     *        step of @p query. Collective with VISUALIZE.
     */
    void record(
            const SelfFieldQuery& query, double length,
            const opalx::spacecharge::SelfFieldRequest& request);

    /// Print the closing line of the run once.
    void finish();

    /**
     * @brief Smallest and largest z [m] of the particles of @p container in the frame
     *        @p labToElement maps the lab into; std::nullopt if the container is empty.
     *        Collective.
     * @note The particles must be in their reference frame. One kernel and one reduction over
     *       the ranks; positions are not changed.
     */
    static std::optional<Extent> longitudinalExtent(
            const ParticleContainer_t& container, const CoordinateSystemTrafo& labToElement);

private:
    /// Draw the frame of the step on rank 0 while the source overlaps [0, @p length].
    void drawFrame(const SelfFieldQuery& query, double length, bool mirror);

    const PartBunch_t* bunch_m = nullptr;
    bool visualize_m           = false;
    bool snapshotAsked_m       = false;
    bool finished_m            = false;
    std::size_t stepsAsked_m   = 0;
    std::size_t stepsMirror_m  = 0;
    /// The reported state of the last printed line; empty before the first.
    std::optional<std::string> lastState_m;
    /// Made on rank 0 at the first frame; a failure to write switches the frames off for the run.
    std::unique_ptr<BeamBeamWindowAnimation> animation_m;
    bool animationFailed_m = false;
};

#endif  // OPALX_ABS_BEAMLINE_BEAM_BEAM_REPORT_H
