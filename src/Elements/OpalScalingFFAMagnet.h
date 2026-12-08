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
#ifndef OPALX_OpalScalingFFAMagnet_HH
#define OPALX_OpalScalingFFAMagnet_HH

#include <memory>

#include "Elements/OpalElement.h"

class ScalingFFAMagnet;

/**
 * @class OpalScalingFFAMagnet
 * @brief The SCALINGFFAMAGNET element: a sector magnet of a scaling FFA with spiral ends
 *        (ScalingFFAMagnet).
 *
 * The end field comes from the END_FIELD_MODEL named (ENGE, TANH or ASYMMETRIC_ENGE). Without
 * END_FIELD_MODEL it is a tanh with centre length L and end length FRINGE_LENGTH. The pose X, Y,
 * Z, THETA, PHI, PSI is the frame at the start of the centre length, with the centre of the ring
 * at x = -R0. With ELEMEDGE the magnet is placed along the reference path as an arc of its centre
 * length with radius R0, like an SBEND. APERTURE is rejected.
 */
class OpalScalingFFAMagnet : public OpalElement {
public:
    /// The attributes of class OpalScalingFFAMagnet.
    enum {
        B0 = COMMON,        // The nominal dipole field.
        R0,                 // The radius of the centre of the magnet.
        FIELD_INDEX,        // The field index k.
        TAN_DELTA,          // Tangent of the spiral angle.
        MAX_Y_POWER,        // Highest power of y in the field expansion.
        END_FIELD_MODEL,    // Name of the end field model.
        FRINGE_LENGTH,      // End length of the default tanh end field.
        RADIAL_NEG_EXTENT,  // Field region inside R0.
        RADIAL_POS_EXTENT,  // Field region outside R0.
        HEIGHT,             // Full height of the field region.
        AZIMUTHAL_EXTENT,   // Field region along the magnet from its centre.
        SIZE
    };

    /// @brief Exemplar constructor.
    OpalScalingFFAMagnet();

    ~OpalScalingFFAMagnet() override;

    /**
     * @brief Build the runtime element of one occurrence from its attribute values.
     * @param values The attribute values of the occurrence.
     * @param p0 Not used.
     * @return A ScalingFFAMagnet.
     * @throws OpalException if a value is not valid; see fill().
     */
    static std::shared_ptr<ElementBase> build(const ObjectValues& values, double p0);

private:
    /**
     * @brief Check @p values and set the fields of @p magnet from them.
     *
     * Rejects APERTURE, R0 = 0, AZIMUTHAL_EXTENT < 0 and an END_FIELD_MODEL that is not
     * defined. The end field model is the named one, or a tanh made from L and FRINGE_LENGTH.
     * @param magnet The element to fill.
     * @param values The attribute values of the occurrence.
     */
    static void fill(ScalingFFAMagnet& magnet, const ObjectValues& values);

    // Not implemented.
    OpalScalingFFAMagnet(const OpalScalingFFAMagnet&);
    void operator=(const OpalScalingFFAMagnet&);
};

#endif  // OPALX_OpalScalingFFAMagnet_HH
