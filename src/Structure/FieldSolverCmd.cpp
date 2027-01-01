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
#include "Structure/FieldSolverCmd.h"

#include <cmath>

#include <map>

#include "AbstractObjects/Element.h"
#include "AbstractObjects/Expressions.h"
#include "AbstractObjects/OpalData.h"
#include "Attributes/Attributes.h"
#include "Expressions/SAutomatic.h"
#include "Expressions/SRefExpr.h"
#include "Physics/Physics.h"
#include "SpaceCharge/SpaceChargeConfig.h"
#include "Structure/BinningCmd.h"
#include "Utilities/OpalException.h"

using namespace Expressions;

// TODO: o add a FIELD for DISCRETIZATION, MAXITERS, TOL...

FieldSolverCmd::FieldSolverCmd()
    : Definition(
              FIELDSOLVER::SIZE, "FIELDSOLVER",
              "The \"FIELDSOLVER\" statement defines data for a the field solver") {
    itsAttr[FIELDSOLVER::TYPE] = Attributes::makePredefinedString(
            "TYPE", "Name of the attached field solver.",
            {"NONE", "FFT", "P3M", "OPEN", "CG", "FFT2D5", "KV", "AXISYMMETRIC"});
    itsAttr[FIELDSOLVER::CURRENT] =
            Attributes::makeReal("CURRENT", "Explicit coasting current magnitude [A], KV only.");

    itsAttr[FIELDSOLVER::BINS] = Attributes::makeString(
            "BINS", "Name of BINNING definition to be used, or NONE for no binning.", "NONE");

    itsAttr[FIELDSOLVER::NX] = Attributes::makeReal("NX", "Meshsize in x");
    itsAttr[FIELDSOLVER::NY] = Attributes::makeReal("NY", "Meshsize in y");
    itsAttr[FIELDSOLVER::NZ] = Attributes::makeReal(
            "NZ", "Mesh size in z. For TYPE=AXISYMMETRIC, the longitudinal cell count.");
    itsAttr[FIELDSOLVER::NR] =
            Attributes::makeReal("NR", "Radial cell count for TYPE=AXISYMMETRIC.");
    itsAttr[FIELDSOLVER::MIN_GRID] = Attributes::makeReal(
            "MIN_GRID",
            "Minimum rest-frame cell length [m] for TYPE=AXISYMMETRIC. Enlarges the "
            "longitudinal grid if needed to keep NZ fixed.",
            opalx::spacecharge::AxisymmetricRZConfig::defaultMinimumLongitudinalCellSize);
    using ReuseConfig = opalx::spacecharge::AxisymmetricRZReuseConfig;

    itsAttr[FIELDSOLVER::RK4_STAGE_SOLVES] = Attributes::makeBool(
            "RK4_STAGE_SOLVES",
            "Recompute AXISYMMETRIC space charge at every RK4 stage with any cathode fixed.",
            false);
    itsAttr[FIELDSOLVER::ASTRA_IMAGE_BPHI] = Attributes::makeBool(
            "ASTRA_IMAGE_BPHI",
            "Use Bphi = beta_z * Er / c from the total gathered radial field while "
            "AXISYMMETRIC cathode images are active (ASTRA comparison).",
            false);
    itsAttr[FIELDSOLVER::REUSE_FIELDS] = Attributes::makeBool(
            "REUSE_FIELDS", "Reuse solved field grids when eligible [AXISYMMETRIC only].", false);
    itsAttr[FIELDSOLVER::REUSE_MAXSTEPS] = Attributes::makeReal(
            "REUSE_MAXSTEPS",
            "Limit on tracker steps since the last full solve [AXISYMMETRIC only].",
            static_cast<double>(ReuseConfig::defaultMaximumSteps));
    itsAttr[FIELDSOLVER::REUSE_MAXTIME] = Attributes::makeReal(
            "REUSE_MAXTIME",
            "Limit on elapsed tracker time [s] since the last full solve [AXISYMMETRIC only].",
            ReuseConfig::defaultMaximumTime);
    itsAttr[FIELDSOLVER::REUSE_TOL] = Attributes::makeReal(
            "REUSE_TOL", "Fractional tolerance for field reuse [AXISYMMETRIC only].",
            ReuseConfig::defaultTolerance);

    itsAttr[FIELDSOLVER::PARFFTX] =
            Attributes::makeBool("PARFFTX", "True, dimension 0 i.e x is parallelized", false);

    itsAttr[FIELDSOLVER::PARFFTY] =
            Attributes::makeBool("PARFFTY", "True, dimension 1 i.e y is parallelized", false);

    itsAttr[FIELDSOLVER::PARFFTZ] =
            Attributes::makeBool("PARFFTZ", "True, dimension 2 i.e z is parallelized", true);

    itsAttr[FIELDSOLVER::BCFFTX] = Attributes::makePredefinedString(
            "BCFFTX", "Poisson-domain boundary in x; Dirichlet planes are configured separately.",
            {"OPEN", "DIRICHLET", "PERIODIC"}, "OPEN");

    itsAttr[FIELDSOLVER::BCFFTY] = Attributes::makePredefinedString(
            "BCFFTY", "Poisson-domain boundary in y.", {"OPEN", "DIRICHLET", "PERIODIC"}, "OPEN");

    itsAttr[FIELDSOLVER::BCFFTZ] = Attributes::makePredefinedString(
            "BCFFTZ", "Poisson-domain boundary in z; distinct from a Dirichlet plane.",
            {"OPEN", "DIRICHLET", "PERIODIC"}, "OPEN");

    itsAttr[FIELDSOLVER::GREENSF] = Attributes::makePredefinedString(
            "GREENSF", "Green function for TYPE=OPEN; TYPE=P3M selects its kernel internally.",
            {"STANDARD", "INTEGRATED"}, "INTEGRATED");

    itsAttr[FIELDSOLVER::P3MRCUT] = Attributes::makeReal(
            "RCUT",
            "Fixed P3M particle-particle cutoff radius in m (ALPHA = 2/RCUT); excludes "
            "RCUT_CELLS.",
            0.0);

    itsAttr[FIELDSOLVER::P3MRCUTCELLS] = Attributes::makeReal(
            "RCUT_CELLS",
            "P3M cutoff in units of the largest mesh spacing, updated with the mesh (ALPHA = "
            "2/cutoff); used unless RCUT is given.",
            2.0);

    itsAttr[FIELDSOLVER::REPEATS] = Attributes::makeReal(
            "REPEATS",
            "Copies of the bunch field on each side along the beam axis, as for a train of "
            "identical bunches spaced by REPEAT_SPACING; TYPE=OPEN or P3M with open boundaries.",
            0.0);

    itsAttr[FIELDSOLVER::REPEATSPACING] = Attributes::makeReal(
            "REPEAT_SPACING",
            "Lab-frame spacing of the REPEATS copies in m (beta*c/f for bunches "
            "in neighbouring RF buckets).",
            0.0);

    itsAttr[FIELDSOLVER::PERIODICBOX] = Attributes::makeReal(
            "PERIODICBOX",
            "Edge length in m of a fixed all-periodic cube centered on the solve-frame origin; "
            "zero derives the box from the particle extents at every solve.",
            0.0);

    itsAttr[FIELDSOLVER::BBOXINCR] =
            Attributes::makeReal("BBOXINCR", "Increase of bounding box in % ", 2.0);

    // Attributes for FFT2D5 mode
    itsAttr[FIELDSOLVER::FFT2D5MODEL] = Attributes::makePredefinedString(
            "FFT2D5MODEL",
            "FFT2D5 model identity. ORIGINAL retains independent transverse 2D slices "
            "and the PIPEMODE longitudinal closure; numerical behavior is unchanged.",
            {"ORIGINAL"}, "ORIGINAL");
    itsAttr[FIELDSOLVER::PIPEMODE] = Attributes::makePredefinedString(
            "PIPEMODE",
            "Longitudinal-field geometry model; transverse Poisson slices remain open [FFT2D5].",
            {"OPEN", "CIRCULAR", "PLATES", "NONE"}, "OPEN");
    itsAttr[FIELDSOLVER::BEAMR] =
            Attributes::makeReal("BEAMR", "Beam radius in metres [FFT2D5 only]", 1.0);
    itsAttr[FIELDSOLVER::CLOSEDRING] =
            Attributes::makeBool("CLOSEDRING", "TRUE if the ring is closed [FFT2D5 only]", false);
    itsAttr[FIELDSOLVER::SCATTERLONGITUDINALLY] = Attributes::makeBool(
            "SCATTERLONGITUDINALLY",
            "TRUE to scatter charge longitudinally across slices [FFT2D5 only]", true);
    itsAttr[FIELDSOLVER::PIPESIZEX] = Attributes::makeReal(
            "PIPESIZEX", "Beam pipe horizontal size in metres [FFT2D5 only]", 1.0);
    itsAttr[FIELDSOLVER::PIPESIZEY] = Attributes::makeReal(
            "PIPESIZEY", "Beam pipe vertical size in metres [FFT2D5 only]", 1.0);
    itsAttr[FIELDSOLVER::REFPATHFNAME] =
            Attributes::makeString("REFPATHFNAME", "Reference path file name [FFT2D5 only]", "");

    // \todo does not work   registerOwnership(AttributeHandler::STATEMENT);
}

FieldSolverCmd::FieldSolverCmd(const std::string& name, FieldSolverCmd* parent)
    : Definition(name, parent) {}

FieldSolverCmd::~FieldSolverCmd() {}

FieldSolverCmd* FieldSolverCmd::clone(const std::string& name) {
    return new FieldSolverCmd(name, this);
}

void FieldSolverCmd::execute() { update(); }

FieldSolverCmd* FieldSolverCmd::find(const std::string& name) {
    FieldSolverCmd* fs = dynamic_cast<FieldSolverCmd*>(OpalData::getInstance()->find(name));

    if (fs == 0) {
        throw OpalException("FieldSolverCmd::find()", "FieldSolverCmd \"" + name + "\" not found.");
    }
    return fs;
}

std::string FieldSolverCmd::getType() const {
    return Attributes::getString(itsAttr[FIELDSOLVER::TYPE]);
}
double FieldSolverCmd::getCoastingCurrent() const {
    if (itsAttr[FIELDSOLVER::CURRENT].defaultUsed())
        throw OpalException("FIELDSOLVER", "KV requires explicit CURRENT [A].");
    return Attributes::getReal(itsAttr[FIELDSOLVER::CURRENT]);
}

std::string FieldSolverCmd::getBinsName() const {
    return Attributes::getString(itsAttr[FIELDSOLVER::BINS]);
}

std::string FieldSolverCmd::getGreensFunction() const {
    return Attributes::getString(itsAttr[FIELDSOLVER::GREENSF]);
}

double FieldSolverCmd::getP3MCutoff() const {
    return Attributes::getReal(itsAttr[FIELDSOLVER::P3MRCUT]);
}

double FieldSolverCmd::getP3MCutoffCells() const {
    return Attributes::getReal(itsAttr[FIELDSOLVER::P3MRCUTCELLS]);
}

double FieldSolverCmd::getPeriodicBox() const {
    return Attributes::getReal(itsAttr[FIELDSOLVER::PERIODICBOX]);
}

bool FieldSolverCmd::hasP3MCutoff() const { return !itsAttr[FIELDSOLVER::P3MRCUT].defaultUsed(); }

bool FieldSolverCmd::hasP3MCutoffCells() const {
    return !itsAttr[FIELDSOLVER::P3MRCUTCELLS].defaultUsed();
}

int FieldSolverCmd::getRepeatCount() const {
    const double repeats = Attributes::getReal(itsAttr[FIELDSOLVER::REPEATS]);
    if (repeats < 0.0 || repeats != std::floor(repeats)) {
        throw OpalException(
                "FieldSolverCmd::getRepeatCount", "REPEATS must be a non-negative integer.");
    }
    return static_cast<int>(repeats);
}

double FieldSolverCmd::getRepeatSpacing() const {
    return Attributes::getReal(itsAttr[FIELDSOLVER::REPEATSPACING]);
}

BCHandler<3> FieldSolverCmd::constructBCHandler() const {
    using BCH_t = BCHandler<3>;

    BCH_t boundary_conditions(
            BCH_t::strToBCType(Attributes::getString(itsAttr[FIELDSOLVER::BCFFTX])),
            BCH_t::strToBCType(Attributes::getString(itsAttr[FIELDSOLVER::BCFFTY])),
            BCH_t::strToBCType(Attributes::getString(itsAttr[FIELDSOLVER::BCFFTZ])));

    return boundary_conditions;
}

double FieldSolverCmd::getNX() const { return Attributes::getReal(itsAttr[FIELDSOLVER::NX]); }

double FieldSolverCmd::getNY() const { return Attributes::getReal(itsAttr[FIELDSOLVER::NY]); }

double FieldSolverCmd::getNZ() const { return Attributes::getReal(itsAttr[FIELDSOLVER::NZ]); }

double FieldSolverCmd::getNR() const { return Attributes::getReal(itsAttr[FIELDSOLVER::NR]); }

double FieldSolverCmd::getMinimumLongitudinalCellSize() const {
    return Attributes::getReal(itsAttr[FIELDSOLVER::MIN_GRID]);
}

bool FieldSolverCmd::getRK4StageSolves() const {
    return Attributes::getBool(itsAttr[FIELDSOLVER::RK4_STAGE_SOLVES]);
}

bool FieldSolverCmd::getAstraImageBphi() const {
    return Attributes::getBool(itsAttr[FIELDSOLVER::ASTRA_IMAGE_BPHI]);
}

bool FieldSolverCmd::getReuseFields() const {
    return Attributes::getBool(itsAttr[FIELDSOLVER::REUSE_FIELDS]);
}

double FieldSolverCmd::getReuseMaxSteps() const {
    return Attributes::getReal(itsAttr[FIELDSOLVER::REUSE_MAXSTEPS]);
}

double FieldSolverCmd::getReuseMaxTime() const {
    return Attributes::getReal(itsAttr[FIELDSOLVER::REUSE_MAXTIME]);
}

double FieldSolverCmd::getReuseTolerance() const {
    return Attributes::getReal(itsAttr[FIELDSOLVER::REUSE_TOL]);
}

void FieldSolverCmd::setNX(double value) { Attributes::setReal(itsAttr[FIELDSOLVER::NX], value); }

void FieldSolverCmd::setNY(double value) { Attributes::setReal(itsAttr[FIELDSOLVER::NY], value); }

void FieldSolverCmd::setNZ(double value) { Attributes::setReal(itsAttr[FIELDSOLVER::NZ], value); }

double FieldSolverCmd::getBoxIncr() const {
    return Attributes::getReal(itsAttr[FIELDSOLVER::BBOXINCR]);
}

void FieldSolverCmd::update() {}

std::string FieldSolverCmd::getFFT2D5Model() const {
    return Attributes::getString(itsAttr[FIELDSOLVER::FFT2D5MODEL]);
}
bool FieldSolverCmd::hasFFT2D5Model() const {
    return !itsAttr[FIELDSOLVER::FFT2D5MODEL].defaultUsed();
}
void FieldSolverCmd::setFFT2D5Model(const std::string& model) {
    Attributes::setPredefinedString(itsAttr[FIELDSOLVER::FFT2D5MODEL], model);
}
std::string FieldSolverCmd::getPipeMode() const {
    return Attributes::getString(itsAttr[FIELDSOLVER::PIPEMODE]);
}
double FieldSolverCmd::getBeamRadius() const {
    return Attributes::getReal(itsAttr[FIELDSOLVER::BEAMR]);
}
bool FieldSolverCmd::getClosedRing() const {
    return Attributes::getBool(itsAttr[FIELDSOLVER::CLOSEDRING]);
}
bool FieldSolverCmd::getScatterLongitudinally() const {
    return Attributes::getBool(itsAttr[FIELDSOLVER::SCATTERLONGITUDINALLY]);
}
double FieldSolverCmd::getPipeSizeX() const {
    return Attributes::getReal(itsAttr[FIELDSOLVER::PIPESIZEX]);
}
double FieldSolverCmd::getPipeSizeY() const {
    return Attributes::getReal(itsAttr[FIELDSOLVER::PIPESIZEY]);
}
std::string FieldSolverCmd::getRefPathFileName() const {
    return Attributes::getString(itsAttr[FIELDSOLVER::REFPATHFNAME]);
}
void FieldSolverCmd::setPipeMode(const std::string& pipeMode) {
    Attributes::setPredefinedString(itsAttr[FIELDSOLVER::PIPEMODE], pipeMode);
}
void FieldSolverCmd::setBeamRadius(const double beamRadius) {
    Attributes::setReal(itsAttr[FIELDSOLVER::BEAMR], beamRadius);
}
void FieldSolverCmd::setClosedRing(const bool closedRing) {
    Attributes::setBool(itsAttr[FIELDSOLVER::CLOSEDRING], closedRing);
}
void FieldSolverCmd::setScatterLongitudinally(const bool val) {
    Attributes::setBool(itsAttr[FIELDSOLVER::SCATTERLONGITUDINALLY], val);
}
void FieldSolverCmd::setPipeSizeX(const double pipeSizeX) {
    Attributes::setReal(itsAttr[FIELDSOLVER::PIPESIZEX], pipeSizeX);
}
void FieldSolverCmd::setPipeSizeY(const double pipeSizeY) {
    Attributes::setReal(itsAttr[FIELDSOLVER::PIPESIZEY], pipeSizeY);
}
void FieldSolverCmd::setRefPathFileName(const std::string& refPathFileName) {
    Attributes::setString(itsAttr[FIELDSOLVER::REFPATHFNAME], refPathFileName);
}

FieldSolverCmdType FieldSolverCmd::getFieldSolverCmdType() const {
    static const std::map<std::string, FieldSolverCmdType> types = {
            {"NONE", FieldSolverCmdType::NONE}, {"FFT", FieldSolverCmdType::FFT},
            {"P3M", FieldSolverCmdType::P3M},   {"OPEN", FieldSolverCmdType::OPEN},
            {"CG", FieldSolverCmdType::CG},     {"FFT2D5", FieldSolverCmdType::FFT2D5},
            {"KV", FieldSolverCmdType::KV},     {"AXISYMMETRIC", FieldSolverCmdType::AXISYMMETRIC}};
    const auto found = types.find(getType());
    if (found == types.end()) {
        throw OpalException("FieldSolverCmd::getFieldSolverCmdType", "Unknown or missing TYPE.");
    }
    return found->second;
}

ippl::Vector<bool, 3> FieldSolverCmd::getDomainDecomposition() const {
    return {Attributes::getBool(itsAttr[FIELDSOLVER::PARFFTX]),
            Attributes::getBool(itsAttr[FIELDSOLVER::PARFFTY]),
            Attributes::getBool(itsAttr[FIELDSOLVER::PARFFTZ])};
}

BinningCmd* FieldSolverCmd::getBinningCmd() const {
    const std::string binsName = getBinsName();
    if (binsName == "NONE" || binsName.empty()) {
        return nullptr;
    }
    return BinningCmd::find(binsName);
}

Inform& FieldSolverCmd::printInfo(Inform& os) const {
    os << "* ************* F I E L D S O L V E R ********************************************** "
       << endl;
    if (getType() == "KV") {
        os << "* FIELDSOLVER  " << getOpalName() << '\n'
           << "* TYPE         KV (transverse coasting RMS force closure)\n"
           << "* CURRENT      " << getCoastingCurrent() << " [A]\n"
           << "* RANKS        " << ippl::Comm->size() << '\n'
           << "* No longitudinal match; effective forces are not physical self E/B diagnostics.\n"
           << "* "
              "********************************************************************************** "
           << endl;
        return os;
    }
    if (getType() == "AXISYMMETRIC") {
        os << "* FIELDSOLVER  " << getOpalName() << '\n'
           << "* TYPE         AXISYMMETRIC (finite-bunch radial and longitudinal fields)\n"
           << "* RANKS        " << ippl::Comm->size() << '\n'
           << "* NR           " << getNR() << '\n'
           << "* NZ           " << getNZ() << '\n'
           << "* MIN_GRID     " << getMinimumLongitudinalCellSize() << " [m, rest frame]\n"
           << "* BBOXINCR     " << getBoxIncr() << '\n'
           << "* RK4_STAGE_SOLVES " << (getRK4StageSolves() ? "TRUE" : "FALSE") << '\n'
           << "* ASTRA_IMAGE_BPHI " << (getAstraImageBphi() ? "TRUE" : "FALSE") << '\n'
           << "* REUSE_FIELDS " << (getReuseFields() ? "TRUE" : "FALSE") << '\n';
        if (getReuseFields()) {
            os << "* REUSE_MAXSTEPS " << getReuseMaxSteps() << '\n'
               << "* REUSE_MAXTIME  " << getReuseMaxTime() << " [s]\n"
               << "* REUSE_TOL      " << getReuseTolerance() << '\n';
        }
        os << "* "
              "********************************************************************************** "
           << endl;
        return os;
    }
    os << "* FIELDSOLVER  " << getOpalName() << '\n'
       << "* BINS         " << getBinsName() << '\n'
       << "* TYPE         " << getType() << '\n'
       << "* RANKS        " << ippl::Comm->size() << '\n'
       << "* NX           " << Attributes::getReal(itsAttr[FIELDSOLVER::NX]) << '\n'
       << "* NY           " << Attributes::getReal(itsAttr[FIELDSOLVER::NY]) << '\n'
       << "* NZ           " << Attributes::getReal(itsAttr[FIELDSOLVER::NZ]) << '\n'
       << "* BBOXINCR     " << Attributes::getReal(itsAttr[FIELDSOLVER::BBOXINCR]) << '\n'
       << "* GREENSF      " << Attributes::getString(itsAttr[FIELDSOLVER::GREENSF]) << endl;

    if (getType() == "FFT2D5") {
        os << "* FFT2D5MODEL  " << getFFT2D5Model() << endl;
    }

    if (getType() == "P3M") {
        if (hasP3MCutoff()) {
            const double cutoff = getP3MCutoff();
            os << "* RCUT         " << cutoff << " [m]" << '\n'
               << "* ALPHA        " << 2.0 / cutoff << " [1/m]" << endl;
        } else {
            os << "* RCUT_CELLS   " << getP3MCutoffCells() << " [largest mesh spacing]" << '\n'
               << "* ALPHA        2/RCUT, updated with the mesh" << endl;
        }
    }

    if (getRepeatCount() > 0) {
        os << "* REPEATS      " << getRepeatCount() << " on each side, spacing "
           << getRepeatSpacing() << " [m]" << endl;
    }

    if (Attributes::getBool(itsAttr[FIELDSOLVER::PARFFTX])) {
        os << "* XDIM         parallel  " << endl;
    } else {
        os << "* XDIM         serial  " << endl;
    }

    if (Attributes::getBool(itsAttr[FIELDSOLVER::PARFFTY])) {
        os << "* YDIM         parallel  " << endl;
    } else {
        os << "* YDIM         serial  " << endl;
    }

    if (Attributes::getBool(itsAttr[FIELDSOLVER::PARFFTZ])) {
        os << "* ZDIM         parallel  " << endl;
    } else {
        os << "* ZDIM         serial  " << endl;
    }

    os << "* ********************************************************************************** "
       << endl;
    return os;
}
