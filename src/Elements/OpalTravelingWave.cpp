//
// Class OpalTravelingWave
//   The TRAVELINGWAVE element.
//
// Copyright (c) 200x - 2020, Paul Scherrer Institut, Villigen PSI, Switzerland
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
#include "Elements/OpalTravelingWave.h"
#include <limits>
#include "AbstractObjects/Attribute.h"
#include "Attributes/Attributes.h"
#include "BeamlineCore/TravelingWaveRep.h"
#include "Physics/Physics.h"
#include "Physics/Units.h"
#include "Utilities/GeneralOpalException.h"

OpalTravelingWave::OpalTravelingWave()
    : OpalElement(
              SIZE, "TRAVELINGWAVE",
              "The \"TRAVELINGWAVE\" element defines a traveling wave structure.") {
    itsAttr[VOLT]   = Attributes::makeReal("VOLT", "RF voltage in MV/m");
    itsAttr[DVOLT]  = Attributes::makeReal("DVOLT", "RF voltage error in MV/m");
    itsAttr[FREQ]   = Attributes::makeReal("FREQ", "RF frequency in MHz");
    itsAttr[LAG]    = Attributes::makeReal("LAG", "Phase lag in rad");
    itsAttr[DLAG]   = Attributes::makeReal("DLAG", "Phase lag error in rad");
    itsAttr[FMAPFN] = Attributes::makeString("FMAPFN", "Filename for the fieldmap");
    itsAttr[FAST]   = Attributes::makeBool("FAST", "Faster but less accurate", true);
    itsAttr[APVETO] = Attributes::makeBool(
            "APVETO", "Do not use this cavity in the Autophase procedure", false);
    itsAttr[NUMCELLS] = Attributes::makeReal("NUMCELLS", "Number of cells in a TW structure");
    itsAttr[DESIGNENERGY] =
            Attributes::makeReal("DESIGNENERGY", "the mean energy of the particles at exit", -1.0);
    itsAttr[MODE] = Attributes::makeReal(
            "MODE", "The phase shift between neighboring cells in 2*pi", 1.0 / 3.0);

    itsAttr[RADIALEXPANSION] = Attributes::makePredefinedString(
            "RADIALEXPANSION", "Radial order of the transverse RF fields.", {"CUBIC", "LINEAR"},
            "CUBIC");

    itsAttr[RECONSTRUCTION] = Attributes::makePredefinedString(
            "RECONSTRUCTION", "Longitudinal TW field representation.", {"FOURIER", "ASTRA"},
            "FOURIER");
    itsAttr[ASTRASMOOTH] =
            Attributes::makeReal("ASTRASMOOTH", "Native ASTRA TW map smoothing passes.", 0.0);

    registerOwnership();

    setElement(new TravelingWaveRep("TRAVELINGWAVE"));
}

OpalTravelingWave::OpalTravelingWave(const std::string& name, OpalTravelingWave* parent)
    : OpalElement(name, parent) {
    setElement(new TravelingWaveRep(name));
}

OpalTravelingWave::~OpalTravelingWave() {}

OpalTravelingWave* OpalTravelingWave::clone(const std::string& name) {
    return new OpalTravelingWave(name, this);
}

void OpalTravelingWave::update() {
    OpalElement::update();

    TravelingWaveRep* rfc = dynamic_cast<TravelingWaveRep*>(getElement());

    double length      = Attributes::getReal(itsAttr[LENGTH]);
    double vPeak       = Attributes::getReal(itsAttr[VOLT]);
    double vPeakError  = Attributes::getReal(itsAttr[DVOLT]);
    double phase       = Attributes::getReal(itsAttr[LAG]);
    double phaseError  = Attributes::getReal(itsAttr[DLAG]);
    double freq        = Physics::two_pi * Attributes::getReal(itsAttr[FREQ]) * Units::MHz2Hz;
    std::string fmapfm = Attributes::getString(itsAttr[FMAPFN]);
    bool fast          = Attributes::getBool(itsAttr[FAST]);
    bool apVeto        = Attributes::getBool(itsAttr[APVETO]);

    //    std::string type = Attributes::getString(itsAttr[TYPE]);
    double kineticEnergy = Attributes::getReal(itsAttr[DESIGNENERGY]);

    rfc->getGeometry().setElementLength(length);

    rfc->setFieldMapFN(fmapfm);
    rfc->setFast(fast);
    rfc->setAutophaseVeto(apVeto);
    rfc->setAmplitudem(vPeak);
    rfc->setAmplitudeError(vPeakError);
    rfc->setPhasem(phase);
    rfc->setPhaseError(phaseError);
    const bool astra    = Attributes::getString(itsAttr[RECONSTRUCTION]) == "ASTRA";
    const double passes = Attributes::getReal(itsAttr[ASTRASMOOTH]);
    const double cells  = Attributes::getReal(itsAttr[NUMCELLS]);
    if (passes < 0 || passes > std::numeric_limits<int>::max() || passes != std::floor(passes)
        || (!astra && passes != 0))
        throw GeneralOpalException(
                "OpalTravelingWave::update",
                "ASTRASMOOTH requires ASTRA and a nonnegative integer.");
    if (astra
        && (cells < 4 || cells > std::numeric_limits<int>::max() || cells != std::floor(cells)))
        throw GeneralOpalException("OpalTravelingWave::update", "Invalid ASTRA TW cell count.");
    // Discard the previous map before assigning the new table's frequency.
    rfc->setAstraReconstruction(astra, static_cast<int>(passes));
    rfc->setFrequencym(freq);
    rfc->setNumCells(static_cast<int>(cells));
    rfc->setLinearRadialExpansion(Attributes::getString(itsAttr[RADIALEXPANSION]) == "LINEAR");
    rfc->setMode(Attributes::getReal(itsAttr[MODE]));
    rfc->setDesignEnergy(kineticEnergy);

    // Transmit "unknown" attributes.
    OpalElement::updateUnknown(rfc);
}
