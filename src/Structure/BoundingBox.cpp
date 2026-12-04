//
// Class BoundingBox
//
// This class provides functionality to compute bounding boxes and to compute if a position
// is inside the box.
//
// Copyright (c) 201x - 2021, Paul Scherrer Institut, Villigen PSI, Switzerland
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
#include "BoundingBox.h"
#include "Ippl.h"

#include <algorithm>
#include <iomanip>
#include <limits>

BoundingBox::BoundingBox()
    : lowerLeftCorner_m(std::numeric_limits<double>::max()),
      upperRightCorner_m(std::numeric_limits<double>::lowest()) {}

BoundingBox BoundingBox::getBoundingBox(const std::vector<Vector_t<double, 3>>& positions) {
    BoundingBox boundingBox;
    for (const Vector_t<double, 3>& position : positions) {
        boundingBox.enlargeToContainPosition(position);
    }

    return boundingBox;
}

void BoundingBox::enlargeToContainPosition(const Vector_t<double, 3>& position) {
    for (unsigned int d = 0; d < 3; ++d) {
        lowerLeftCorner_m[d]  = std::min(lowerLeftCorner_m[d], position[d]);
        upperRightCorner_m[d] = std::max(upperRightCorner_m[d], position[d]);
    }
}

bool BoundingBox::isInside(const Vector_t<double, 3>& position) const {
    Vector_t<double, 3> relPosition = position - lowerLeftCorner_m;
    Vector_t<double, 3> dimensions  = upperRightCorner_m - lowerLeftCorner_m;
    for (unsigned int d = 0; d < 3; ++d) {
        if (relPosition[d] < 0 || relPosition[d] > dimensions[d]) return false;
    }
    return true;
}

bool BoundingBox::isHitByRay(
        const Vector_t<double, 3>& position, const Vector_t<double, 3>& direction) const {
    // The ray parameters where the ray enters and leaves the slab of each axis; the ray meets the
    // box where the three intervals overlap ahead of the start.
    double enter = 0.0;
    double leave = std::numeric_limits<double>::infinity();
    for (unsigned d = 0; d < 3; ++d) {
        const double lower = lowerLeftCorner_m[d];
        const double upper = upperRightCorner_m[d];
        if (!(lower <= upper)) return false;
        if (direction[d] == 0.0) {
            if (position[d] < lower || position[d] > upper) return false;
            continue;
        }
        const double t1 = (lower - position[d]) / direction[d];
        const double t2 = (upper - position[d]) / direction[d];
        enter           = std::max(enter, std::min(t1, t2));
        leave           = std::min(leave, std::max(t1, t2));
        if (enter > leave) return false;
    }
    return true;
}

void BoundingBox::print(std::ostream& output) const {
    int prePrecision = output.precision();
    output << std::setprecision(8);
    output << "Bounding box\n"
           << "lower left corner: " << lowerLeftCorner_m << "\n"
           << "upper right corner: " << upperRightCorner_m << std::endl;
    output.precision(prePrecision);
}
