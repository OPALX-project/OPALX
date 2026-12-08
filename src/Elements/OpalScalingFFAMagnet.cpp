//
// Class OpalScalingFFAMagnet
//   The class provides the user interface for the SCALINGFFAMAGNET object.
//
// Copyright (c) 2017 - 2023, Chris Rogers, STFC Rutherford Appleton Laboratory, Didcot, UK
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
#include "Elements/OpalScalingFFAMagnet.h"

#include <cmath>
#include <memory>
#include <string>

#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbsBeamline/EndFieldModel/Tanh.h"
#include "AbsBeamline/ScalingFFAMagnet.h"
#include "Attributes/Attributes.h"
#include "Utilities/OpalException.h"

OpalScalingFFAMagnet::OpalScalingFFAMagnet()
    : OpalElement(
              SIZE, "SCALINGFFAMAGNET",
              "The \"ScalingFFAMagnet\" element defines a FFA scaling magnet. Placement: the pose "
              "X, Y, Z, THETA, PHI, PSI is the frame at the start of the centre length, with the "
              "centre of the ring at x = -R0. With ELEMEDGE the magnet is placed along the "
              "reference path as an arc of its centre length with radius R0, like an SBEND.") {
    itsAttr[B0] = Attributes::makeReal("B0", "The nominal dipole field of the magnet [T].");

    itsAttr[R0] = Attributes::makeReal("R0", "Radial scale [m].");

    itsAttr[FIELD_INDEX] = Attributes::makeReal("FIELD_INDEX", "The scaling magnet field index.");

    itsAttr[LENGTH] = Attributes::makeReal(
            "L",
            "The centre length of the spiral FFA, if END_FIELD_MODEL is not defined [m]. If "
            "END_FIELD_MODEL is defined, LENGTH is taken from the END_FIELD_MODEL.");

    itsAttr[TAN_DELTA] = Attributes::makeReal(
            "TAN_DELTA", "Tangent of the spiral angle; set to 0 to make a radial sector magnet.",
            0.0);

    itsAttr[MAX_Y_POWER] = Attributes::makeReal(
            "MAX_Y_POWER",
            "The maximum power in y that will be considered in the field expansion (default 3).",
            3);

    itsAttr[END_FIELD_MODEL] = Attributes::makeString(
            "END_FIELD_MODEL",
            "Names the end field model of the magnet, giving the field magnitude along a line of "
            "constant radius. If blank, uses the 'FRINGE_LENGTH' and 'L' parameters to construct a "
            "tanh model. If 'END_FIELD_MODEL' is not blank, OpalX will seek "
            "an END_FIELD_MODEL corresponding to the name defined in this string.");

    itsAttr[FRINGE_LENGTH] = Attributes::makeReal(
            "FRINGE_LENGTH",
            "The fringe field e-fold length of the spiral FFA, if END_FIELD_MODEL is not defined "
            "[m]. This determines the fringe field taper if no END_FIELD_MODEL is defined. "
            "Ignored if END_FIELD_MODEL is defined.",
            0.1);

    itsAttr[RADIAL_NEG_EXTENT] = Attributes::makeReal(
            "RADIAL_NEG_EXTENT",
            "Particles are considered outside the tracking region if "
            "radius is less than R0-RADIAL_NEG_EXTENT relative to the FFA centre [m].",
            1);

    itsAttr[RADIAL_POS_EXTENT] = Attributes::makeReal(
            "RADIAL_POS_EXTENT",
            "Particles are considered outside the tracking region if "
            "radius is greater than R0+RADIAL_POS_EXTENT relative to the FFA centre [m].",
            1);

    itsAttr[HEIGHT] = Attributes::makeReal(
            "HEIGHT",
            "Full height of the magnet. Particles moving more than height/2. "
            "off the midplane (either above or below) are out of the aperture [m].",
            1);

    itsAttr[AZIMUTHAL_EXTENT] = Attributes::makeReal(
            "AZIMUTHAL_EXTENT",
            "The field will be assumed zero if particles have S more than AZIMUTHAL_EXTENT "
            "from the magnet centre. Default is CENTRE_LENGTH/2.+5.*FRINGE_LENGTH [m].");

    registerOwnership();
}

OpalScalingFFAMagnet::~OpalScalingFFAMagnet() {}

std::shared_ptr<ElementBase> OpalScalingFFAMagnet::build(
        const ObjectValues& values, double /*p0*/) {
    auto magnet = std::make_shared<ScalingFFAMagnet>(values.getName());
    fill(*magnet, values);
    return magnet;
}

void OpalScalingFFAMagnet::fill(ScalingFFAMagnet& magnet, const ObjectValues& values) {
    const std::string name = values.getName();
    const auto reject      = [&name](const std::string& message) {
        throw OpalException("OpalScalingFFAMagnet::build", name + ": " + message);
    };

    if (values.hasValue("APERTURE") && !values.getString("APERTURE").empty()) {
        reject("a SCALINGFFAMAGNET does not use APERTURE. Remove APERTURE.");
    }
    const double r0Signed = values.getReal("R0");
    if (r0Signed == 0.0) {
        reject("R0 must not be 0.");
    }
    if (values.hasValue("AZIMUTHAL_EXTENT") && values.getReal("AZIMUTHAL_EXTENT") < 0.0) {
        reject("AZIMUTHAL_EXTENT must be > 0.0");
    }

    // The named end field model, or a tanh made from L and FRINGE_LENGTH that is not stored
    // under a name.
    std::shared_ptr<endfieldmodel::EndFieldModel> endField;
    if (values.hasValue("END_FIELD_MODEL")) {
        const std::string model = values.getString("END_FIELD_MODEL");
        try {
            if (!model.empty()) {
                endField = endfieldmodel::EndFieldModelManager::getEFMManager()->getEndFieldModel(
                        model);
            }
        } catch (const OpalException&) {
            // Not defined: rejected below.
        }
        if (!endField) {
            reject("END_FIELD_MODEL \"" + model
                   + "\" is not defined, or its definition has an error.");
        }
    } else {
        // x0 is the distance between B = 0.5 * B0 and B = B0, i.e. half the centre length.
        auto tanh = std::make_shared<endfieldmodel::Tanh>();
        tanh->setLambda(values.getReal("FRINGE_LENGTH"));
        tanh->setX0(values.getReal("L") / 2.);
        endField = tanh;
    }

    setCommonFields(magnet, values);

    const double r0Abs = std::abs(r0Signed);
    magnet.setR0(r0Signed);
    magnet.setDipoleConstant(values.getReal("B0"));
    magnet.setFieldIndex(values.getReal("FIELD_INDEX"));
    magnet.setTanDelta(values.getReal("TAN_DELTA"));
    const int maxOrder = std::floor(values.getReal("MAX_Y_POWER"));
    magnet.setMaxOrder(maxOrder);
    magnet.setRMin(r0Abs - values.getReal("RADIAL_NEG_EXTENT"));
    magnet.setRMax(r0Abs + values.getReal("RADIAL_POS_EXTENT"));
    // The vertical extent is half the height.
    magnet.setVerticalExtent(values.getReal("HEIGHT") / 2.);
    if (values.hasValue("AZIMUTHAL_EXTENT")) {
        magnet.setAzimuthalExtent(values.getReal("AZIMUTHAL_EXTENT") / r0Abs);
    } else {
        // setupEndField() sets it from the end field model.
        magnet.setAzimuthalExtent(-1);
    }

    magnet.setupEndField(*endField);
    magnet.initialise();
}
