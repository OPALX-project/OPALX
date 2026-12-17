/**
 * @file BeamBeam.h
 * @brief The BEAMBEAM element: a symmetric head-on collision of the first beam with its mirror.
 */
#ifndef OPALX_ABS_BEAMLINE_BEAM_BEAM_H
#define OPALX_ABS_BEAMLINE_BEAM_BEAM_H

#include "AbsBeamline/BeamBeamReport.h"
#include "AbsBeamline/ElementBase.h"

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

/**
 * @class BeamBeam
 * @brief BEAMBEAM: the first beam, the source, collides head-on with an oncoming copy of itself,
 *        the mirror, at the interaction point (IP) in the middle of the element.
 *
 * The element adds no external field and holds no solver state. In every step in which the
 * source bunch (the first particle container) is near the element, by the rule that selects the
 * elements of a step (OpalBeamline::selfFieldRequest()), the element returns a self-field
 * request that depends only on the step time, the element's frame and its settings (apart from
 * the snapshot label of the first step with the mirror, see below):
 * - Mirror: from the first step whose start time t reaches COPY_TIME (COPY_TIME > 0), the solve
 *   adds the field of the source reflected about a plane through the IP, with the charge of the
 *   source and the mean momentum (px, py, -pz) of each energy bin.
 * - BBRIGID: the source still deposits charge, but receives no field from the solve.
 * - WITNESS_CONTAINERS: these containers receive the field of source and mirror without
 *   depositing, inside the element only: z from 0 to L, transversally the bounding box of the
 *   APERTURE, or without APERTURE the reach box of the element (getRegions()).
 *
 * The mirror plane is normal to the z axis of the solve frame of the step, which follows the
 * source's mean momentum, not the element axis. For a bunch whose mean momentum is tilted against
 * the element axis the plane is therefore tilted with the bunch; it still passes through the IP.
 *
 * The element prints what it requests in BB-DIAG lines and, with VISUALIZE, draws the crossing
 * as a text animation (BeamBeamReport). In the first step of a run whose request has the mirror,
 * the request also asks for a snapshot of the source's charge density, labelled
 * interaction_start (SelfFieldRequest::snapshotLabel); with COPY_TIME = 0 there is none. If the
 * solve of that step is skipped (MINBINEMITTED), the snapshot of the run is lost.
 */
class BeamBeam final : public FramelessElement {
public:
    /// The input settings of the element.
    struct Settings {
        double copyTime  = 0.0;              ///< COPY_TIME [s]; 0: the mirror is never on.
        bool rigidSource = false;            ///< BBRIGID.
        std::vector<std::size_t> witnesses;  ///< WITNESS_CONTAINERS: container indices, not 0.
        bool visualize = false;              ///< VISUALIZE: the animation of BeamBeamReport.
    };

    BeamBeam(const std::string& name, Settings settings);

    ElementType getType() const override;

    const Settings& getSettings() const { return settings_m; }

    /// @brief Start the report of a run of @p bunch.
    void initialise(PartBunch_t* bunch) override;

    /// @brief Print the closing line of the report.
    void goOffline() override;

    /// @brief z from 0 to L.
    void getFieldExtent(double& zBegin, double& zEnd) const override;

    bool requestsSelfField() const override { return true; }

    /**
     * @brief The request of a step in which the source is near the element; never std::nullopt.
     *
     * The IP is the local point (0, 0, L/2) and the witness region the box described in the
     * class documentation, both taken to the lab with @p query.labToElement.
     */
    std::optional<opalx::spacecharge::SelfFieldRequest> selfFieldRequest(
            const SelfFieldQuery& query) override;

    /**
     * @brief The container indices a WITNESS_CONTAINERS value names.
     *
     * The value is NONE (any case) for no witness, or a comma-separated list of beam indices in
     * the order of TRACK BEAMS, such as "1,2"; blanks around entries are ignored.
     * @throws OpalException naming WITNESS_CONTAINERS for an empty value or entry, an entry that
     *         is not a whole number, index 0 (the source) or an index named twice.
     */
    static std::vector<std::size_t> parseWitnesses(const std::string& value);

private:
    Settings settings_m;
    BeamBeamReport report_m;
};

#endif  // OPALX_ABS_BEAMLINE_BEAM_BEAM_H
