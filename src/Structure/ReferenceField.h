/**
 * @file ReferenceField.h
 * @brief The external field at the reference particle of one particle container.
 */

#ifndef OPALX_REFERENCE_FIELD_H
#define OPALX_REFERENCE_FIELD_H

#include "VectorMath.h"

/// @brief External E and B at the reference particle of one container, in lab coordinates.
struct ReferenceField {
    /// Electric field (V/m).
    Vector_t<double, 3> E = Vector_t<double, 3>(0.0);

    /// Magnetic field (T).
    Vector_t<double, 3> B = Vector_t<double, 3>(0.0);
};

#endif  // OPALX_REFERENCE_FIELD_H
