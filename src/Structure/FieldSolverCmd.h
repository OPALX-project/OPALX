//
// Class FieldSolverCmd
//   The class for the OPAL FIELDSOLVER command.
//   Stores parsed mesh, boundary, and algorithm attributes. SpaceCharge owns
//   their conversion and solver compatibility validation.
//
// Copyright (c) 200x - 2022, Paul Scherrer Institut, Villigen PSI, Switzerland
//
// All rights reserved
//
// This file is part of OPAL.
//
// OPAL is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// You should have received a copy of the GNU General Public License
// along with OPAL. If not, see <https://www.gnu.org/licenses/>.
//
#ifndef OPAL_FieldSolver_HH
#define OPAL_FieldSolver_HH

#include <string>
#include "AbstractObjects/Definition.h"
#include "Algorithms/PartData.h"
#include "Attributes/Attributes.h"
#include "PartBunch/BCHandler.hpp"
#include "Structure/BinningCmd.h"

#include "Ippl.h"

enum class FieldSolverCmdType : short {
    NONE         = -1,
    FFT          = 0,
    OPEN         = 1,
    CG           = 2,
    P3M          = 3,
    FFT2D5       = 4,
    KV           = 5,
    AXISYMMETRIC = 6
};

// The attributes of class FieldSolverCmd.
namespace FIELDSOLVER {
    enum {
        TYPE,           // The field solver name
        BINS,           // Name of BINNING definition or NONE
        NX,             // mesh size in x
        NY,             // mesh size in y
        NZ,             // mesh size in z
        PARFFTX,        // parallelized grid in x
        PARFFTY,        // parallelized grid in y
        PARFFTZ,        // parallelized grid in z
        BCFFTX,         // Poisson-domain boundary in x
        BCFFTY,         // Poisson-domain boundary in y
        BCFFTZ,         // Poisson-domain boundary in z
        GREENSF,        // Green function for OPEN; P3M selects its kernel internally
        P3MRCUT,        // P3M particle-particle cutoff radius [m]
        P3MRCUTCELLS,   // P3M cutoff in units of the largest mesh spacing
        REPEATS,        // shifted kernel copies on each side along z [OPEN, P3M]
        REPEATSPACING,  // lab-frame spacing of the copies in metres [OPEN, P3M]
        PERIODICBOX,    // edge length of a fixed all-periodic cube [m]; zero follows the particles
        BBOXINCR,       // how much the boundingbox is increased
        FFT2D5MODEL,    // Explicit FFT2D5 model identity; ORIGINAL is currently supported
        PIPEMODE,       // One of OPEN, CIRCULAR, PLATES, NONE [FFT2D5 only]
        BEAMR,          // Beam radius in metres [FFT2D5 only]
        CLOSEDRING,     // TRUE if the ring is closed [FFT2D5 only]
        PIPESIZEX,      // Size of the pipe in meters in the transverse direction [FFT2D5 only]
        PIPESIZEY,      // Size of the pipe in meters in the vertical direction [FFT2D5 only]
        REFPATHFNAME,   // Reference path file name [FFT2D5 only]
        SCATTERLONGITUDINALLY,  // Scatter charge between longitudinal slices [FFT2D5 only]
        CURRENT,                // Explicit coasting current magnitude [A], KV only.
        NR,                     // Radial cell count [AXISYMMETRIC only].
        MIN_GRID,               // Minimum longitudinal cell length [m], AXISYMMETRIC only.
        ASTRA_IMAGE_BPHI,       // Use total Er for Bphi with RZ cathode images.
        RK4_STAGE_SOLVES,       // Fresh AXISYMMETRIC solve at each RK4 stage.
        REUSE_FIELDS,           // Reuse previously solved fields [AXISYMMETRIC only].
        REUSE_MAXSTEPS,         // Limit on steps since the last full solve [AXISYMMETRIC only].
        REUSE_MAXTIME,          // Limit on time since the last full solve [s], AXISYMMETRIC only.
        REUSE_TOL,              // Fractional tolerance for field reuse [AXISYMMETRIC only].
        SIZE
    };
}

/** @brief Parsed FIELDSOLVER attributes; compatibility is validated in SpaceCharge.
 * TYPE=KV selects the transverse infinite-coasting linear RMS closure. CURRENT is
 * an explicit magnitude [A], equal to the source KV MATCH current. It is independent
 * of BCHARGE and longitudinal sample widths. Mesh/PIC/pipe/image controls are rejected.
 */
class FieldSolverCmd : public Definition {
public:
    /// Exemplar constructor.
    FieldSolverCmd();

    virtual ~FieldSolverCmd();

    /// Make clone.
    virtual FieldSolverCmd* clone(const std::string& name);

    /// Find named FieldSolverCmd.
    static FieldSolverCmd* find(const std::string& name);

    std::string getType() const;
    double getCoastingCurrent() const;
    std::string getBinsName() const;
    BinningCmd* getBinningCmd() const;
    std::string getGreensFunction() const;
    double getP3MCutoff() const;
    /// P3M cutoff in units of the largest mesh spacing (default 2 when RCUT is not given).
    double getP3MCutoffCells() const;
    double getPeriodicBox() const;
    /// Whether RCUT or RCUT_CELLS was set in the input, rather than left at its default.
    bool hasP3MCutoff() const;
    bool hasP3MCutoffCells() const;
    /// Copies of the bunch field on each side along z (REPEATS) and their spacing [m].
    int getRepeatCount() const;
    double getRepeatSpacing() const;

    /// Returns solver boundary conditions handler object.
    BCHandler<3> constructBCHandler() const;

    /// Return meshsize
    double getNX() const;

    /// Return meshsize
    double getNY() const;

    /// Return meshsize
    double getNZ() const;

    double getNR() const;
    double getMinimumLongitudinalCellSize() const;
    /// Whether AXISYMMETRIC recomputes the self-field at each RK4 stage.
    bool getRK4StageSolves() const;
    /// Whether the RZ solver derives Bphi from total Er while images are active.
    bool getAstraImageBphi() const;

    /// Whether AXISYMMETRIC may reuse a previously solved field grid.
    bool getReuseFields() const;
    /// Input step limit for field reuse, before integer validation.
    double getReuseMaxSteps() const;
    /// Elapsed tracker time limit [s] for field reuse.
    double getReuseMaxTime() const;
    /// Dimensionless fractional tolerance for field reuse.
    double getReuseTolerance() const;

    void setNX(double);

    void setNY(double);

    void setNZ(double);

    double getBoxIncr() const;

    /// Update the field solver data.
    virtual void update();

    /// Execute (init) the field solver data.
    virtual void execute();

    bool hasBinningCmd() const { return getBinningCmd() != nullptr; }

    FieldSolverCmdType getFieldSolverCmdType() const;

    ippl::Vector<bool, 3> getDomainDecomposition() const;

    Inform& printInfo(Inform& os) const;

    /// Return the configured FFT2D5 identity; ORIGINAL is the default and only supported model.
    std::string getFFT2D5Model() const;
    /// Whether FFT2D5MODEL was explicitly supplied rather than inherited from its default.
    bool hasFFT2D5Model() const;
    /** @brief Set a predefined FFT2D5 model identity.
     * @param model ORIGINAL; invalid predefined values are rejected by attribute validation. */
    void setFFT2D5Model(const std::string& model);
    std::string getPipeMode() const;
    double getBeamRadius() const;
    bool getClosedRing() const;
    bool getScatterLongitudinally() const;
    double getPipeSizeX() const;
    double getPipeSizeY() const;
    std::string getRefPathFileName() const;
    void setPipeMode(const std::string& pipeMode);
    void setBeamRadius(double beamRadius);
    void setClosedRing(bool closedRing);
    void setScatterLongitudinally(bool val);
    void setPipeSizeX(double pipeSizeX);
    void setPipeSizeY(double pipeSizeY);
    void setRefPathFileName(const std::string& refPathFileName);

private:
    // Not implemented.
    FieldSolverCmd(const FieldSolverCmd&);
    void operator=(const FieldSolverCmd&);

    // Clone constructor.
    FieldSolverCmd(const std::string& name, FieldSolverCmd* parent);
};

inline Inform& operator<<(Inform& os, const FieldSolverCmd& fs) { return fs.printInfo(os); }

#endif  // OPAL_FieldSolverCmd_HH
