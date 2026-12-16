//
// Class Distribution
//   This class defines the initial beam that is injected or emitted into the simulation.
//
// Copyright (c) 2008 - 2022, Paul Scherrer Institut, Villigen PSI, Switzerland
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
#include "Distribution/Distribution.h"
#include "AbstractObjects/BeamSequence.h"
#include "AbstractObjects/Expressions.h"
#include "AbstractObjects/OpalData.h"
#include "Attributes/OpalString.h"
#include "BasicActions/Option.h"
#include "Distribution/LaserProfile.h"
#include "Elements/OpalBeamline.h"
#include "OPALTypes.h"
#include "OpalParser/Statement.h"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "Structure/H5PartWrapper.h"
#include "Utilities/OpalException.h"
#include "Utilities/Options.h"
#include "Utilities/ParseError.h"
#include "Utilities/Util.h"
#include "Utility/IpplTimings.h"

#include "Utilities/GSLCompat.h"
#include "Utilities/Random.h"

#include <filesystem>
#include <regex>

#include <sys/time.h>

#include <cfloat>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>

extern Inform* gmsg;

using GeneratorPool = typename Kokkos::Random_XorShift64_Pool<>;

using view_type = typename ippl::detail::ViewType<ippl::Vector<double, Dim>, 1>::view_type;

namespace DISTRIBUTION {
    enum {
        TYPE,
        FNAME,
        SIGMAX,
        SIGMAY,
        SIGMAZ,
        SIGMAPX,
        SIGMAPY,
        SIGMAPZ,
        CORR,
        CUTOFFPX,
        CUTOFFPY,
        CUTOFFPZ,
        CUTOFFX,
        CUTOFFY,
        CUTOFFLONG,
        CORRX,
        CORRY,
        CORRZ,
        CORRT,
        SIGMAT,
        TPULSEFWHM,
        TRISE,
        TFALL,
        FTOSCAMPLITUDE,
        FTOSCPERIODS,
        EMITTED,
        EMISSIONSTEPS,
        /// Optional per-distribution particle count (macroparticles).
        /// If <= 0, this distribution does not specify its own N and
        /// TrackRun/BEAM logic is used instead.
        NPARTDIST,
        MOMENTS,
        SIZE
    };
}

namespace {
    // A distribution may precede its MATCH (COF itself can refer to the beam's
    // source list). Parse the object name without evaluating/looking it up here.
    class MomentsName : public Attributes::String {
    public:
        MomentsName()
            : Attributes::String(
                      "MOMENTS",
                      "Named MATCH population moments; overrides transverse sigmas and all "
                      "correlations.") {}
        void parse(Attribute& attribute, Statement& statement, bool) const override {
            std::string name;
            if ((!statement.word(name) && !statement.str(name)) || name.empty())
                throw ParseError("MOMENTS", "A nonempty MATCH object name is required.");
            Attributes::setString(attribute, Util::toUpper(name));
        }
    };
}  // namespace

Distribution::Distribution()
    : Definition(
              DISTRIBUTION::SIZE, "DISTRIBUTION",
              "The DISTRIBUTION statement defines data for the 6D particle distribution."),
      totalNumberParticles_m(0),
      distrTypeT_m(DistributionType::NODIST),
      avrgpz_m(0.0) {
    itsAttr[DISTRIBUTION::TYPE] = Attributes::makePredefinedString(
            "TYPE", "Distribution type.",
            {"UNIFORM", "GAUSS", "MULTIVARIATEGAUSS", "KV", "FLATTOP", "OPALFLATTOP", "FROMFILE",
             "EMITTEDFROMFILE"});

    itsAttr[DISTRIBUTION::FNAME] =
            Attributes::makeString("FNAME", "File for reading in 6D particle coordinates.", "");

    // Parameters for defining an initial distribution.
    itsAttr[DISTRIBUTION::SIGMAX]  = Attributes::makeReal("SIGMAX", "SIGMAx (m)", 0.0);
    itsAttr[DISTRIBUTION::SIGMAY]  = Attributes::makeReal("SIGMAY", "SIGMAy (m)", 0.0);
    itsAttr[DISTRIBUTION::SIGMAZ]  = Attributes::makeReal("SIGMAZ", "SIGMAz (m)", 0.0);
    itsAttr[DISTRIBUTION::SIGMAPX] = Attributes::makeReal("SIGMAPX", "SIGMApx", 0.0);
    itsAttr[DISTRIBUTION::SIGMAPY] = Attributes::makeReal("SIGMAPY", "SIGMApy", 0.0);
    itsAttr[DISTRIBUTION::SIGMAPZ] = Attributes::makeReal("SIGMAPZ", "SIGMApz", 0.0);

    itsAttr[DISTRIBUTION::CORR] = Attributes::makeRealArray("CORR", "r correlation");

    itsAttr[DISTRIBUTION::CUTOFFPX] = Attributes::makeReal(
            "CUTOFFPX", "Distribution cutoff px dimension in units of sigma.", 3.0);
    itsAttr[DISTRIBUTION::CUTOFFPY] = Attributes::makeReal(
            "CUTOFFPY", "Distribution cutoff py dimension in units of sigma.", 3.0);
    itsAttr[DISTRIBUTION::CUTOFFPZ] = Attributes::makeReal(
            "CUTOFFPZ", "Distribution cutoff pz dimension in units of sigma.", 3.0);

    itsAttr[DISTRIBUTION::CUTOFFX] = Attributes::makeReal(
            "CUTOFFX", "Distribution cutoff x direction in units of sigma.", 3.0);
    itsAttr[DISTRIBUTION::CUTOFFY] = Attributes::makeReal(
            "CUTOFFY", "Distribution cutoff r direction in units of sigma.", 3.0);
    itsAttr[DISTRIBUTION::CUTOFFLONG] = Attributes::makeReal(
            "CUTOFFLONG", "Distribution cutoff z or t direction in units of sigma.", 3.0);

    itsAttr[DISTRIBUTION::CORRX] =
            Attributes::makeReal("CORRX", "x/px correlation, (R12 in transport notation).", 0.0);
    itsAttr[DISTRIBUTION::CORRY] =
            Attributes::makeReal("CORRY", "y/py correlation, (R34 in transport notation).", 0.0);
    itsAttr[DISTRIBUTION::CORRZ] =
            Attributes::makeReal("CORRZ", "z/pz correlation, (R56 in transport notation).", 0.0);
    itsAttr[DISTRIBUTION::CORRT] =
            Attributes::makeReal("CORRT", "t/pt correlation, (R56 in transport notation).", 0.0);

    itsAttr[DISTRIBUTION::SIGMAT] = Attributes::makeReal("SIGMAT", "SIGMAt (m)", 0.0);
    itsAttr[DISTRIBUTION::TPULSEFWHM] =
            Attributes::makeReal("TPULSEFWHM", "Pulse FWHM for emitted distribution.", 0.0);
    itsAttr[DISTRIBUTION::TRISE] =
            Attributes::makeReal("TRISE", "Rise time for emitted distribution.", 0.0);
    itsAttr[DISTRIBUTION::TFALL] =
            Attributes::makeReal("TFALL", "Fall time for emitted distribution.", 0.0);

    itsAttr[DISTRIBUTION::FTOSCAMPLITUDE] = Attributes::makeReal(
            "FTOSCAMPLITUDE",
            "Amplitude of oscillations superimposed "
            "on flat top portion of emitted GAUSS "
            "distribtuion (in percent of flat top "
            "amplitude)",
            0.0);

    itsAttr[DISTRIBUTION::FTOSCPERIODS] = Attributes::makeReal(
            "FTOSCPERIODS",
            "Number of oscillations superimposed on "
            "flat top portion of emitted GAUSS "
            "distribution",
            0.0);

    itsAttr[DISTRIBUTION::EMITTED] = Attributes::makeBool(
            "EMITTED",
            "Emitted beam, from cathode, as opposed to "
            "an injected beam.",
            false);

    itsAttr[DISTRIBUTION::EMISSIONSTEPS] = Attributes::makeReal(
            "EMISSIONSTEPS",
            "Number of OPAL-like time steps to use during OPALFLATTOP or EMITTEDFROMFILE "
            "emission.",
            100.0);

    itsAttr[DISTRIBUTION::NPARTDIST] = Attributes::makeReal(
            "NPARTDIST",
            "Number of macroparticles for this DISTRIBUTION. "
            "If 0 or negative, this distribution does not specify its own count.",
            0.0);

    itsAttr[DISTRIBUTION::MOMENTS] = Attribute(new MomentsName(), nullptr);
    registerOwnership(AttributeHandler::STATEMENT);
}

Distribution::Distribution(const std::string& name, Distribution* parent)
    : Definition(name, parent) {}

Distribution::~Distribution() {}

/**
 * Calculate the local number of particles evenly and adjust node 0
 * such that n is matched exactly.
 * @param n total number of particles
 * @return n / #cores
 * @param
 */

size_t Distribution::getNumOfLocalParticlesToCreate(size_t n) {
    size_t locNumber = n / ippl::Comm->size();

    // make sure the total number is exact
    size_t remainder = n % ippl::Comm->size();
    size_t myNode    = ippl::Comm->rank();
    if (myNode < remainder) ++locNumber;

    return locNumber;
}

/// Distribution can only be replaced by another distribution.
bool Distribution::canReplaceBy(Object* object) { return dynamic_cast<Distribution*>(object) != 0; }

Distribution* Distribution::clone(const std::string& name) { return new Distribution(name, this); }

void Distribution::execute() {
    setAttributes();
    update();
}

Distribution* Distribution::find(const std::string& name) {
    Distribution* dist = dynamic_cast<Distribution*>(OpalData::getInstance()->find(name));

    if (dist == 0) {
        throw OpalException("Distribution::find()", "Distribution \"" + name + "\" not found.");
    }

    return dist;
}

Inform& Distribution::printInfo(Inform& os) const {
    os << "\n"
       << "* ************* D I S T R I B U T I O N ********************************************"
       << endl;
    os << "* " << endl;
    if (OpalData::getInstance()->inRestartRun()) {
        os << "* In restart. Distribution read in from .h5 file." << endl;
    } else {
        switch (distrTypeT_m) {
            case DistributionType::UNIFORM:
                printDistUniform(os);
                break;
            case DistributionType::GAUSS:
                printDistGauss(os);
                break;
            case DistributionType::MULTIVARIATEGAUSS:
                printDistMultiVariateGauss(os);
                break;
            case DistributionType::KV:
                os << "* Distribution type: KV transverse shell; MOMENTS=" << getMomentsName()
                   << "; prescribed longitudinal widths, no longitudinal match." << endl;
                break;
            case DistributionType::FLATTOP:
            case DistributionType::OPALFLATTOP:
                printDistFlatTop(os);
                break;
            case DistributionType::FROMFILE:
            case DistributionType::EMITTEDFROMFILE:
                printDistFromFile(os);
                break;
            default:
                throw OpalException("Distribution Param", "Unknown \"TYPE\" of \"DISTRIBUTION\"");
        }
        os << "* " << endl;
        os << "* Distribution is injected." << endl;
    }
    os << "* " << endl;
    os << "* **********************************************************************************"
       << endl;

    return os;
}

void Distribution::setDistParametersUniform() {
    setSigmaR_m();
    for (unsigned d = 0; d < 3; ++d) {
        if (sigmaR_m[d] <= 0.0) {
            throw OpalException(
                    "Distribution::setDistParametersUniform",
                    "UNIFORM requires SIGMAX, SIGMAY and SIGMAZ to be greater than zero.");
        }
    }
    avrgpz_m = 0.0;
}

void Distribution::setAvrgPz(double avrgpz) { avrgpz_m = avrgpz; }

void Distribution::setTEmission(double tEmission) { tEmission_m = tEmission; }

double Distribution::getTEmission() const { return tEmission_m; }

size_t Distribution::getEmissionSteps() const {
    const double raw = Attributes::getReal(itsAttr[DISTRIBUTION::EMISSIONSTEPS]);
    if (raw <= 0.0) {
        return 100;
    }
    return static_cast<size_t>(std::ceil(raw));
}

void Distribution::setDistParametersGauss() {
    /*
     * Set distribution parameters. Do all the necessary checks depending
     * on the input attributes.
     * In case of DistributionType::MATCHEDGAUSS we only need to set the cutoff parameters
     */

    // Cutoffs in units of sigma. As in OPAL, the transverse cutoffs define an
    // ellipse in (x, y) and in (px, py) while the longitudinal cutoffs are
    // applied per axis (see Gaussian sampler).
    cutoffP_m = ippl::Vector<double, 3>(
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::CUTOFFPX])),
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::CUTOFFPY])),
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::CUTOFFPZ])));

    cutoffR_m = ippl::Vector<double, 3>(
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::CUTOFFX])),
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::CUTOFFY])),
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::CUTOFFLONG])));

    // As in OPAL, a (numerically) zero cutoff means "no cut" for CUTOFFX, CUTOFFY,
    // CUTOFFPX, CUTOFFPY and CUTOFFPZ. CUTOFFLONG is excluded: |z| <= 0 would reject
    // every sample (OPAL loops forever in that case), so it must be positive.
    constexpr double smallestCutoff = 1e-12;
    for (unsigned d = 0; d < 3; ++d) {
        if (d != 2 && cutoffR_m[d] < smallestCutoff) {
            cutoffR_m[d] = std::numeric_limits<double>::max();
        }
        if (cutoffP_m[d] < smallestCutoff) {
            cutoffP_m[d] = std::numeric_limits<double>::max();
        }
    }
    if (cutoffR_m[2] < smallestCutoff) {
        throw OpalException(
                "Distribution::setDistParametersGauss",
                "CUTOFFLONG must be greater than zero (a zero cutoff would reject all samples).");
    }

    setSigmaR_m();
    setSigmaP_m();

    avrgpz_m = 0.0;
}

void Distribution::setDistParametersMultiVariateGauss() {
    cutoffR_m = 3.;
    cutoffP_m = 3.;

    for (unsigned int i = 0; i < 6; ++i) {
        for (unsigned int j = 0; j < 6; ++j) {
            if (i == j)
                correlationMatrix_m[i][j] = 1.0;
            else
                correlationMatrix_m[i][j] = 0.0;
        }
    }

    setSigmaR_m();
    setSigmaP_m();

    // MOMENTS resolves covariance per source. User correlations are deliberately
    // not evaluated, so even an obsolete CORR shape cannot override that result.
    const auto cr = getMomentsName().empty() ? Attributes::getRealArray(itsAttr[DISTRIBUTION::CORR])
                                             : std::vector<double>{};

    if (!cr.empty()) {
        // read off-diagonal correlation coefficients from input file
        if (cr.size() == 15) {
            *gmsg << "* Using CORR to specify off-diagonal correlation coefficients" << endl;
            unsigned int k = 0;
            for (unsigned int i = 0; i < 5; ++i) {
                for (unsigned int j = i + 1; j < 6; ++j, ++k) {
                    correlationMatrix_m[j][i] = cr.at(k);
                    correlationMatrix_m[i][j] = cr.at(k);  // impose symmetry
                }
            }
        } else {
            throw OpalException(
                    "Distribution::SetDistParametersGauss",
                    "Inconsistent set of correlations specified, check manual");
        }
    }

    avrgpz_m = 0.0;
}

void Distribution::setDistParametersFlatTop() {
    // avrgpz_m is not reset here; TrackRun sets it from BEAM (getMomentum()/getMass() = beta*gamma)
    // so that initial and emitted particles get the correct reference momentum.

    cutoffR_m = 3.;
    cutoffP_m = 3.;

    // set diagonal elements first
    setSigmaR_m();
    setSigmaP_m();

    // initialize the covariance matrix to identity
    for (unsigned int i = 0; i < 6; ++i) {
        for (unsigned int j = 0; j < 6; ++j) {
            if (i == j)
                correlationMatrix_m[i][j] = 1.0;
            else
                correlationMatrix_m[i][j] = 0.0;
        }
    }

    cutoffR_m = ippl::Vector<double, 3>(
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::CUTOFFX])),
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::CUTOFFY])),
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::CUTOFFLONG])));

    correlationMatrix_m[1][0] = Attributes::getReal(itsAttr[DISTRIBUTION::CORRX]);
    correlationMatrix_m[3][2] = Attributes::getReal(itsAttr[DISTRIBUTION::CORRY]);
    correlationMatrix_m[5][4] = Attributes::getReal(itsAttr[DISTRIBUTION::CORRT]);

    if (Attributes::getReal(itsAttr[DISTRIBUTION::CORRZ]) != 0.0)
        correlationMatrix_m[5][4] = Attributes::getReal(itsAttr[DISTRIBUTION::CORRZ]);

    emitting_m = Attributes::getBool(itsAttr[DISTRIBUTION::EMITTED]);

    if (emitting_m) {
        sigmaR_m[2] = 0.0;

        sigmaTRise_m       = std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::SIGMAT]));
        sigmaTFall_m       = std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::SIGMAT]));
        tPulseLengthFWHM_m = std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::TPULSEFWHM]));

        FTOSCAmplitude_m = std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::FTOSCAMPLITUDE]));
        FTOSCPeriods_m   = std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::FTOSCPERIODS]));

        // If TRISE and TFALL are defined > 0.0 then these attributes
        // override SIGMAT.
        //
        if (std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::TRISE])) > 0.0
            || std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::TFALL])) > 0.0) {
            double timeRatio =
                    std::sqrt(2.0 * std::log(10.0)) - std::sqrt(2.0 * std::log(10.0 / 9.0));

            if (std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::TRISE])) > 0.0)
                sigmaTRise_m =
                        std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::TRISE])) / timeRatio;

            if (std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::TFALL])) > 0.0)
                sigmaTFall_m =
                        std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::TFALL])) / timeRatio;
        }

        // For an emitted beam, the longitudinal cutoff >= 0.
        cutoffR_m[2] = std::abs(cutoffR_m[2]);
    }
}

void Distribution::printDistGauss(Inform& os) const {
    os << "* Distribution type: GAUSS" << endl;
    os << "* " << endl;
    os << "* SIGMAX     = " << sigmaR_m[0] << " [m]" << endl;
    os << "* SIGMAY     = " << sigmaR_m[1] << " [m]" << endl;
    os << "* SIGMAZ     = " << sigmaR_m[2] << " [m]" << endl;
    os << "* SIGMAPX    = " << sigmaP_m[0] << " [Beta Gamma]" << endl;
    os << "* SIGMAPY    = " << sigmaP_m[1] << " [Beta Gamma]" << endl;
    os << "* SIGMAPZ    = " << sigmaP_m[2] << " [Beta Gamma]" << endl;
    os << "* CUTOFFX    = " << cutoffR_m[0] << " [units of SIGMAX]" << endl;
    os << "* CUTOFFY    = " << cutoffR_m[1] << " [units of SIGMAY]" << endl;
    os << "* CUTOFFLONG = " << cutoffR_m[2] << " [units of SIGMAZ]" << endl;
    os << "* CUTOFFPX   = " << cutoffP_m[0] << " [units of SIGMAPX]" << endl;
    os << "* CUTOFFPY   = " << cutoffP_m[1] << " [units of SIGMAPY]" << endl;
    os << "* CUTOFFPZ   = " << cutoffP_m[2] << " [units of SIGMAPZ]" << endl;
}

void Distribution::printDistUniform(Inform& os) const {
    os << "* Distribution type: UNIFORM" << endl;
    os << "* Uniform ellipsoid semi-axes [m]: " << sigmaR_m << endl;
    os << "* Cold momentum: P = (0, 0, " << avrgpz_m << ") [Beta Gamma]" << endl;
}

void Distribution::printDistMultiVariateGauss(Inform& os) const {
    os << "* Distribution type: MULTIVARIATEGAUSS" << endl;
    if (!getMomentsName().empty()) {
        os << "* MOMENTS = " << getMomentsName() << "; covariance resolved per source.\n"
           << "* Transverse SIGMA and all correlation inputs are overwritten.\n"
           << "* SIGMAZ = " << sigmaR_m[2] << " [m], SIGMAPZ = " << sigmaP_m[2]
           << " [p/(mc)]; population widths after cutoff compensation." << endl;
        return;
    }
    os << "* " << endl;
    os << "* SIGMAX     = " << sigmaR_m[0] << " [m]" << endl;
    os << "* SIGMAY     = " << sigmaR_m[1] << " [m]" << endl;
    os << "* SIGMAZ     = " << sigmaR_m[2] << " [m]" << endl;
    os << "* SIGMAPX    = " << sigmaP_m[0] << " [Beta Gamma]" << endl;
    os << "* SIGMAPY    = " << sigmaP_m[1] << " [Beta Gamma]" << endl;
    os << "* SIGMAPZ    = " << sigmaP_m[2] << " [Beta Gamma]" << endl;

    os << "* input correlation matrix = ";
    for (unsigned int i = 0; i < 6; ++i) {
        for (unsigned int j = 0; j < 6; ++j) {
            os << correlationMatrix_m[i][j] << " ";
        }
        os << endl << "                     ";
    }
}

void Distribution::printDistFlatTop(Inform& os) const {
    os << "* Distribution type: " << distT_m << endl;
    os << "* " << endl;
    os << "* SIGMAX     = " << sigmaR_m[0] << " [m]" << endl;
    os << "* SIGMAY     = " << sigmaR_m[1] << " [m]" << endl;

    if (emitting_m) {
        os << "* Sigma Time Rise               = " << sigmaTRise_m << " [sec]" << endl;
        os << "* TPULSEFWHM                    = " << tPulseLengthFWHM_m << " [sec]" << endl;
        os << "* Sigma Time Fall               = " << sigmaTFall_m << " [sec]" << endl;
        os << "* Longitudinal cutoff           = " << cutoffR_m[2] << " [units of Sigma Time]"
           << endl;
        // os << "* Flat top modulation amplitude = "
        //    << Attributes::getReal(itsAttr[DISTRIBUTION::FTOSCAMPLITUDE])
        //    << " [Percent of distribution amplitude]" << endl;
        // os << "* Flat top modulation periods   = "
        //    << std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::FTOSCPERIODS]))
        //    << endl;
    } else {
        os << "* SIGMAZ                        = " << sigmaR_m[2] << " [m]" << endl;
    }
}

void Distribution::printDistFromFile(Inform& os) const {
    os << "* Distribution type: " << distT_m << endl;
    os << "* " << endl;
    std::string fname = getFilename();
    if (!fname.empty()) {
        os << "* Filename: " << fname << endl;
    } else {
        os << "* Filename: (not set)" << endl;
    }
}

std::string Distribution::getFilename() const {
    return Attributes::getString(itsAttr[DISTRIBUTION::FNAME]);
}

std::string Distribution::getMomentsName() const {
    return Attributes::getString(itsAttr[DISTRIBUTION::MOMENTS]);
}

void Distribution::setAttributes() {
    // Set distribution type and shape-related parameters.
    setDist();

    // Cache per-distribution particle count, if provided.
    // A value <= 0 means \"unspecified\" and will be handled by TrackRun/BEAM.
    const double npartDist = Attributes::getReal(itsAttr[DISTRIBUTION::NPARTDIST]);
    if (!getMomentsName().empty()
        && (!std::isfinite(npartDist) || npartDist <= 0 || std::floor(npartDist) != npartDist
            || npartDist >= static_cast<double>(std::numeric_limits<size_t>::max())))
        throw OpalException("MOMENTS", "NPARTDIST must be an explicit positive integer.");
    totalNumberParticles_m =
            npartDist > 0.0 ? static_cast<size_t>(npartDist) : static_cast<size_t>(0);
}

void Distribution::setDist() {
    // Most distribution types are injected. Reset this state on every setup so
    // a reused definition cannot retain an earlier emitted configuration.
    emitting_m = false;

    // set distribution type
    setDistType();

    // This flag is used for every distribution type during checkpoint restart
    // validation. Initialize it from the input before dispatching to the
    // type-specific setup; otherwise non-flat-top distributions leave it
    // indeterminate.
    emitting_m         = Attributes::getBool(itsAttr[DISTRIBUTION::EMITTED]);
    const auto moments = getMomentsName();
    if (!itsAttr[DISTRIBUTION::MOMENTS].defaultUsed() && moments.empty())
        throw OpalException("MOMENTS", "Explicit MOMENTS must not be empty.");
    if (!moments.empty()) {
        if ((distrTypeT_m != DistributionType::MULTIVARIATEGAUSS
             && distrTypeT_m != DistributionType::KV)
            || emitting_m)
            throw OpalException(
                    "MOMENTS", "Requires TYPE=MULTIVARIATEGAUSS or KV and EMITTED=FALSE.");
        for (const auto attribute : {DISTRIBUTION::SIGMAZ, DISTRIBUTION::SIGMAPZ}) {
            const double value = Attributes::getReal(itsAttr[attribute]);
            if (itsAttr[attribute].defaultUsed() || !std::isfinite(value) || value <= 0)
                throw OpalException(
                        "MOMENTS", "Explicit positive finite SIGMAZ and SIGMAPZ are required.");
        }
    }
    if (distrTypeT_m == DistributionType::KV && moments.empty())
        throw OpalException("KV", "TYPE=KV requires MOMENTS naming a completed MATCH.");

    // set distribution parameters
    switch (distrTypeT_m) {
        case DistributionType::UNIFORM:
            setDistParametersUniform();
            break;
        case DistributionType::GAUSS:
            setDistParametersGauss();
            break;
        case DistributionType::MULTIVARIATEGAUSS:
            setDistParametersMultiVariateGauss();
            break;
        case DistributionType::KV:
            setSigmaR_m();
            setSigmaP_m();
            avrgpz_m = 0;
            break;
        case DistributionType::FLATTOP:
        case DistributionType::OPALFLATTOP:
            setDistParametersFlatTop();
            break;
        case DistributionType::FROMFILE:
            // File-based distributions read their records in the sampler class.
            break;
        case DistributionType::EMITTEDFROMFILE:
            // The file stores sampled particle birth times, but not necessarily the full old-OPAL
            // emission window. Parse the flat-top timing attributes when present so the sampler can
            // reconstruct the original phase shift.
            setDistParametersFlatTop();
            break;
        default:
            throw OpalException("Distribution Param", "Unknown \"TYPE\" of \"DISTRIBUTION\"");
    }
}

void Distribution::setDistType() {
    static const std::map<std::string, DistributionType> typeStringToDistType_s = {
            {"NODIST", DistributionType::NODIST},
            {"UNIFORM", DistributionType::UNIFORM},
            {"GAUSS", DistributionType::GAUSS},
            {"MULTIVARIATEGAUSS", DistributionType::MULTIVARIATEGAUSS},
            {"KV", DistributionType::KV},
            {"FLATTOP", DistributionType::FLATTOP},
            {"OPALFLATTOP", DistributionType::OPALFLATTOP},
            {"FROMFILE", DistributionType::FROMFILE},
            {"EMITTEDFROMFILE", DistributionType::EMITTEDFROMFILE}};

    distT_m = Attributes::getString(itsAttr[DISTRIBUTION::TYPE]);

    if (distT_m.empty()) {
        throw OpalException(
                "Distribution::setDistType",
                "The attribute \"TYPE\" isn't set for the \"DISTRIBUTION\"!");
    } else {
        distrTypeT_m = typeStringToDistType_s.at(distT_m);
    }
}

void Distribution::setSigmaR_m() {
    sigmaR_m = ippl::Vector<double, 3>(
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::SIGMAX])),
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::SIGMAY])),
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::SIGMAZ])));
}

void Distribution::setSigmaP_m() {
    sigmaP_m = ippl::Vector<double, 3>(
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::SIGMAPX])),
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::SIGMAPY])),
            std::abs(Attributes::getReal(itsAttr[DISTRIBUTION::SIGMAPZ])));
}
