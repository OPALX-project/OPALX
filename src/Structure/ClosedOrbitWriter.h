//
// Class ClosedOrbitWriter
//   Writes the closed orbit of one beam on a RING (*_closedorbit.sdds).
//
#ifndef OPALX_CLOSED_ORBIT_WRITER_H
#define OPALX_CLOSED_ORBIT_WRITER_H

#include "Algorithms/ClosedOrbitFinder.h"
#include "Structure/SDDSWriter.h"

#include <string>

/**
 * @brief The closed orbit of one beam (BunchReference::findClosedOrbits()) as an SDDS file: one
 *        row per plane the closed orbit passes, from the launch plane to the launch plane after
 *        one turn, with the closed orbit there, the optics and the transfer matrix from the
 *        launch plane; the tunes and the turn as parameters. With BEAM MATCH also the matched
 *        rms sizes. Only rank 0 writes.
 */
class ClosedOrbitWriter : public SDDSWriter {
public:
    /// @param fileName The file; an existing one is replaced.
    explicit ClosedOrbitWriter(const std::string& fileName);

    /// Write @p result.
    void write(const closed_orbit::Result& result);
};

#endif  // OPALX_CLOSED_ORBIT_WRITER_H
