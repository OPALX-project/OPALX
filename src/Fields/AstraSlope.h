#pragma once

#include "Utilities/GeneralOpalException.h"

#include <cmath>
#include <vector>

namespace opalx {
    /// Least-squares quadratic through four slope midpoints evaluated at the
    /// reflected midpoint. A centred, scaled basis avoids large powers of z.
    template <class Node>
    double astraGhostSlope(
            const std::vector<Node>& rows, const std::vector<double>& slope, int start,
            int direction) {
        double x[4], y[4];
        const double z = rows[start + (direction < 0)].z;
        const double h = rows[start + 1].z - rows[start].z;
        double sx = 0, sy = 0;
        for (int i = 0; i < 4; ++i) {
            const int j = start + i * direction;
            x[i]        = ((rows[j].z - z) + (rows[j + 1].z - z)) / (2 * h);
            y[i]        = slope[j];
            sx += x[i] / 4;
            sy += y[i] / 4;
        }
        double xx = 0, xy = 0, xxx = 0, xxy = 0, xxxx = 0;
        for (int i = 0; i < 4; ++i) {
            const double t = x[i] - sx, u = y[i] - sy;
            xx += t * t;
            xy += t * u;
            xxx += t * t * t;
            xxy += t * t * u;
            xxxx += t * t * t * t;
        }
        if (!(xx > 0) || !std::isfinite(xx) || !std::isfinite(xxxx))
            throw GeneralOpalException("astraGhostSlope", "Invalid endpoint slope moments.");
        const double denom = xxxx - xx * xx / 4 - xxx * xxx / xx;
        if (!(denom > 0) || !std::isfinite(denom))
            throw GeneralOpalException("astraGhostSlope", "Singular endpoint slope fit.");
        const double a = (xxy - xxx * xy / xx) / denom;
        const double b = (xy - a * xxx) / xx, t = -x[0] - sx;
        return sy + b * t + a * (t * t - xx / 4);
    }
}  // namespace opalx
