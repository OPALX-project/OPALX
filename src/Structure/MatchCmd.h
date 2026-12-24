//
// Class MatchCmd
//   The MATCH definition: the emittances and the current for which a BEAM on a RING gets the sizes
//   that one turn leaves unchanged.
//
#ifndef OPALX_MatchCmd_HH
#define OPALX_MatchCmd_HH

#include "AbstractObjects/Definition.h"
#include "Algorithms/MatchedBeam.h"
#include "Track/ObjectValues.h"

/**
 * @brief The MATCH definition, named by BEAM MATCH.
 *
 * Before tracking, the particles of the beam get the x, px, y and py sizes that repeat after each
 * turn (BunchReference::findClosedOrbits()). They keep their distribution, z and pz.
 * @note Tracking does not end its steps at fields that end abruptly (quadrupoles, bends with
 *       HGAP = 0). There the tracked sizes repeat only as well as DT resolves the edges.
 */
class MatchCmd : public Definition {
public:
    /// Exemplar constructor.
    MatchCmd();
    ~MatchCmd() override = default;

    /// The attribute values as a matched_beam::Request.
    /// @throws OpalException unless EMITTANCES_N has two numbers above 0 and CURRENT is not
    ///         below 0.
    static matched_beam::Request getRequest(const ObjectValues& values);

    /// Check the values when the MATCH statement is read.
    void execute() override;

private:
    // Not implemented.
    MatchCmd(const MatchCmd&);
    void operator=(const MatchCmd&);
};

#endif  // OPALX_MatchCmd_HH
