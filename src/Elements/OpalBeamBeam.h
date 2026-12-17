/**
 * @file OpalBeamBeam.h
 * @brief The BEAMBEAM input element.
 */
#ifndef OPALX_ELEMENTS_OPAL_BEAM_BEAM_H
#define OPALX_ELEMENTS_OPAL_BEAM_BEAM_H

#include "Elements/OpalElement.h"

#include <memory>

/**
 * @class OpalBeamBeam
 * @brief The BEAMBEAM element (BeamBeam): a symmetric head-on collision of the first beam of the
 *        TRACK with its mirror at the middle of the element.
 *
 * Besides the common attributes it takes COPY_TIME, BBRIGID, WITNESS_CONTAINERS and VISUALIZE.
 * build() rejects what the element can tell alone: L not above 0, a negative COPY_TIME and a
 * malformed WITNESS_CONTAINERS (BeamBeam::parseWitnesses()). The rules that need the rest of the
 * run (field solver, binning, emission sources, number of beams, line) are in validate().
 */
class OpalBeamBeam : public OpalElement {
public:
    /// The attributes of class OpalBeamBeam.
    enum {
        COPY_TIME = COMMON,  // Time from which the mirror is on.
        BBRIGID,             // The source receives no field of the solve.
        WITNESS_CONTAINERS,  // Beams that receive the field without depositing.
        VISUALIZE,           // Stored only.
        SIZE
    };

    /// @brief Exemplar constructor.
    OpalBeamBeam();

    ~OpalBeamBeam() override;

    /// @brief Build the runtime element of one occurrence from its attribute values.
    static std::shared_ptr<ElementBase> build(const ObjectValues& values, double p0);

private:
    // Not implemented.
    OpalBeamBeam(const OpalBeamBeam&);
    void operator=(const OpalBeamBeam&);
};

#endif  // OPALX_ELEMENTS_OPAL_BEAM_BEAM_H
