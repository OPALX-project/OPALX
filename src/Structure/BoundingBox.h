//
// Class BoundingBox: defines a 3D box and provides functionality to determine whether a point
//                    is in- or outside it.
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
#ifndef BOUNDINGBOX_H
#define BOUNDINGBOX_H

#include "OPALTypes.h"

#include <utility>
#include <vector>

class BoundingBox {
public:
    BoundingBox();

    static BoundingBox getBoundingBox(const std::vector<Vector_t<double, 3>>& positions);

    void enlargeToContainPosition(const Vector_t<double, 3>& position);

    bool isInside(const Vector_t<double, 3>& position) const;

    /// Whether the ray from @p position along @p direction meets the box, also from inside it.
    bool isHitByRay(
            const Vector_t<double, 3>& position, const Vector_t<double, 3>& direction) const;

    void print(std::ostream& output) const;

    std::pair<Vector_t<double, 3>, Vector_t<double, 3>> getCorners() const;

private:
    Vector_t<double, 3> lowerLeftCorner_m;
    Vector_t<double, 3> upperRightCorner_m;
};

inline std::pair<Vector_t<double, 3>, Vector_t<double, 3>> BoundingBox::getCorners() const {
    return std::make_pair(lowerLeftCorner_m, upperRightCorner_m);
}
#endif
