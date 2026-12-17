/**
 * @file SelfFieldRequest.h
 * @brief Per-step request for field sources and receivers beyond the ordinary self-field.
 */

#ifndef OPALX_SPACE_CHARGE_SELF_FIELD_REQUEST_H
#define OPALX_SPACE_CHARGE_SELF_FIELD_REQUEST_H

#include "Types/Vector.h"

#include <optional>

namespace opalx::spacecharge {

    /**
     * @brief The z-mirror of the source bunch (the first particle container) about a plane.
     *
     * The plane is normal to the z axis of the solve frame of the step and passes through
     * @c pointLab. The mirrored bunch carries @c chargeSign times the charge of the source, the
     * source's rest-frame field reflected in z, and the mean momentum (px, py, -pz) of each
     * energy bin.
     */
    struct MirrorSource {
        /// A point of the mirror plane in the lab frame [m].
        ippl::Vector<double, 3> pointLab = ippl::Vector<double, 3>(0.0);
        /// +1: the charge of the source; -1: the opposite charge. A solve rejects other values.
        int chargeSign = 1;
    };

    /** @brief What a caller adds to, or leaves out of, the space-charge solve of one step. */
    struct SelfFieldRequest {
        std::optional<MirrorSource> mirror;
        /// False: the source still deposits and the solve runs, but its E and B stay zero.
        bool sourceReceives = true;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_SELF_FIELD_REQUEST_H
