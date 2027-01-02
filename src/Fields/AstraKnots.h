#pragma once

#include "Fields/AstraSlope.h"

#include <Kokkos_Core.hpp>
#include <Kokkos_DualView.hpp>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace opalx {
    /// On-axis sample and its first three derivatives with respect to z [m].
    struct AstraKnot {
        double z, f[4];
    };

    /**
     * @brief Build an ASTRA-compatible table once per cached map on each rank.
     *
     * Use the original, possibly nonuniform grid in metres. The derivative
     * at an interior knot is the unweighted mean of adjacent secant slopes.
     * At either end extrapolate the missing slope from four slope midpoints.
     * Repeat on each new derivative, without any additional smoothing.
     * The host and device tables are read-only during tracking.
     */
    inline Kokkos::DualView<AstraKnot*> prepareAstraKnots(
            std::vector<AstraKnot>& nodes, bool normalize, double unit,
            const std::string& filename) {
        const auto fail = [&](const std::string& reason) {
            throw GeneralOpalException("prepareAstraKnots", filename + ": " + reason);
        };
        const int n = static_cast<int>(nodes.size());
        if (n < 5) fail("expected at least five axial samples");
        double peak = 0.0;
        for (int i = 0; i < n; ++i) {
            const auto& v = nodes[i];
            if (!std::isfinite(v.z) || !std::isfinite(v.f[0]) || (i && v.z <= nodes[i - 1].z))
                fail("expected finite, strictly increasing axial samples");
            peak = std::max(peak, std::abs(v.f[0]));
        }
        if (peak == 0.0) fail("zero peak field");
        if (normalize)
            for (auto& v : nodes)
                v.f[0] /= peak;

        std::vector<double> slope(n - 1);
        for (int j = 1; j <= 3; ++j) {
            for (int i = 0; i < n - 1; ++i)
                slope[i] =
                        (nodes[i + 1].f[j - 1] - nodes[i].f[j - 1]) / (nodes[i + 1].z - nodes[i].z);
            for (int i = 1; i < n - 1; ++i)
                nodes[i].f[j] = 0.5 * (slope[i - 1] + slope[i]);
            nodes.front().f[j] = 0.5 * (slope.front() + opalx::astraGhostSlope(nodes, slope, 0, 1));
            nodes.back().f[j] =
                    0.5 * (slope.back() + opalx::astraGhostSlope(nodes, slope, n - 2, -1));
        }
        for (auto& node : nodes)
            for (double& value : node.f) {
                value *= unit;
                if (!std::isfinite(value)) fail("non-finite field or derivative");
            }
        Kokkos::DualView<AstraKnot*> table("ASTRA axial knots", n);
        for (int i = 0; i < n; ++i)
            table.view_host()(i) = nodes[i];
        table.modify_host();
        table.sync_device();
        return table;
    }

    /// Interpolate each nodal array independently for z within the map.
    template <class Table>
    KOKKOS_INLINE_FUNCTION void interpolateAstraKnots(
            const Table& table, double z, double (&f)[4]) {
        int lo = 0, hi = table.extent_int(0) - 1;
        while (hi - lo > 1) {
            const int mid = (lo + hi) / 2;
            if (z < table(mid).z)
                hi = mid;
            else
                lo = mid;
        }
        const auto& a  = table(lo);
        const auto& c  = table(hi);
        const double u = (z - a.z) / (c.z - a.z);
        for (int j = 0; j < 4; ++j)
            f[j] = (1 - u) * a.f[j] + u * c.f[j];
    }
}  // namespace opalx
