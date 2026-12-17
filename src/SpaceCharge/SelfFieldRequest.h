/**
 * @file SelfFieldRequest.h
 * @brief Per-step request for field sources and receivers beyond the ordinary self-field.
 */

#ifndef OPALX_SPACE_CHARGE_SELF_FIELD_REQUEST_H
#define OPALX_SPACE_CHARGE_SELF_FIELD_REQUEST_H

#include "Types/Vector.h"

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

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

    /**
     * @brief A box in the lab frame [m] with arbitrary orientation.
     *
     * A point p lies inside when |(p - centre) . axes[k]| <= half[k] for k = 0, 1, 2. The axes
     * must be orthonormal; a solve rejects others.
     */
    struct OrientedBox {
        ippl::Vector<double, 3> centre              = ippl::Vector<double, 3>(0.0);
        std::array<ippl::Vector<double, 3>, 3> axes = {
                ippl::Vector<double, 3>(1.0, 0.0, 0.0), ippl::Vector<double, 3>(0.0, 1.0, 0.0),
                ippl::Vector<double, 3>(0.0, 0.0, 1.0)};
        ippl::Vector<double, 3> half = ippl::Vector<double, 3>(0.0);  ///< Half extents [m].
    };

    /** @brief What a caller adds to, or leaves out of, the space-charge solve of one step. */
    struct SelfFieldRequest {
        std::optional<MirrorSource> mirror;
        /// False: the source still deposits and the solve runs, but its E and B stay zero.
        bool sourceReceives = true;
        /**
         * Containers that receive the field of the solve (source and mirror) without
         * depositing, each in its own reference frame. Indices into the solver's containers;
         * never 0, the source. SpaceChargeSolver::gatherOntoWitnesses() hands them the field.
         */
        std::vector<std::size_t> witnesses;
        /// Only witness particles inside it widen the mesh and receive a field; absent: all.
        std::optional<OrientedBox> witnessRegion;
        /**
         * Non-empty: the solve hands the charge density of the source with this label to
         * DataSink::writeChargeDensity(), as deposited for the last energy bin (the whole bunch
         * unbinned) before the Poisson solve overwrites it, if DataSink::takesChargeDensity()
         * says it is written. A solve whose only deposit includes image charges hands none, and a
         * step whose solve is skipped (MINBINEMITTED) loses it.
         */
        std::string snapshotLabel;
    };

}  // namespace opalx::spacecharge

#endif  // OPALX_SPACE_CHARGE_SELF_FIELD_REQUEST_H
