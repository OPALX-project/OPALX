//
// Class Ring
//   The RING definition: a beamline list whose end meets its start.
//
#ifndef OPALX_Ring_HH
#define OPALX_Ring_HH

#include <string>

#include "Lines/Line.h"
#include "Utilities/ParseError.h"

/**
 * @brief The RING statement: a LINE whose end meets its start.
 *
 * A RING is parsed like a LINE, but holds named elements only: Line::parseList() refuses
 * -NAME, N*NAME, a list in parentheses, a line macro and a LINE in a RING, and a RING in any
 * line. The elements are placed as in a LINE. During tracking each reference particle counts
 * its forward passes through the plane it started on (BunchReference::setLaunchPlanes()).
 */
class Ring : public Line {
public:
    /// Exemplar constructor.
    Ring()
        : Line("RING",
               "The \"RING\" statement defines a beamline list whose end meets its start.\n"
               "\t<name> : ring = (<list>)") {}

    bool isClosed() const override { return true; }

    /// A RING cannot be defined with arguments.
    Object* makeTemplate(const std::string& name, TokenStream&, Statement&) override {
        throw ParseError("Ring::makeTemplate()", "RING \"" + name + "\" cannot have arguments.");
    }
};

#endif  // OPALX_Ring_HH
