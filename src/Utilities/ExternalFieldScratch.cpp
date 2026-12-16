// Copyright (c) 2026, Paul Scherrer Institut, Villigen PSI, Switzerland
#include "Utilities/ExternalFieldScratch.h"
#include <algorithm>
#include <limits>
#include "Utilities/OpalException.h"

namespace {
    std::size_t grownCapacity(std::size_t current, std::size_t needed, std::size_t elementSize) {
        const auto limit = std::numeric_limits<std::size_t>::max() / elementSize;
        if (needed > limit)
            throw OpalException("ExternalFieldScratch::prepare", "Scratch capacity overflow");
        const auto increment = std::min(current / 2, limit - current);
        return std::max(needed, current + increment);
    }
}  // namespace

ExternalFieldScratch::~ExternalFieldScratch() { release(); }

ExternalFieldScratch::Views ExternalFieldScratch::prepare(
        std::size_t count, std::size_t derivativeColumns) {
    const auto limit = std::numeric_limits<std::size_t>::max();
    if (derivativeColumns == 0 || derivativeColumns > limit / sizeof(double)
        || count > limit / (derivativeColumns * sizeof(double))
        || count > limit / sizeof(ippl::Vector<double, 5>))
        throw OpalException("ExternalFieldScratch::prepare", "Invalid scratch dimensions");
    const auto bytes           = DerivativeView::required_allocation_size(count, derivativeColumns);
    const auto derivativeCount = bytes / sizeof(double);
    const bool growParticles   = count > particleCapacity();
    const bool growDerivatives = derivativeCount > derivativeCapacity();
    if (growParticles || growDerivatives) {
        // Borrowed views may still be in queued kernels from a previous element.
        Kokkos::fence("ExternalFieldScratch: grow storage");
        if (growParticles) {
            const auto capacity =
                    grownCapacity(particleCapacity(), count, sizeof(ippl::Vector<double, 5>));
            CylindricalView cylindrical(
                    Kokkos::view_alloc(Kokkos::WithoutInitializing, "FieldScratch::cylindrical"),
                    capacity);
            CartesianView field(
                    Kokkos::view_alloc(Kokkos::WithoutInitializing, "FieldScratch::field"),
                    capacity);
            ScalarView phi(
                    Kokkos::view_alloc(Kokkos::WithoutInitializing, "FieldScratch::phi"), capacity);
            cylindrical_m = cylindrical;
            field_m       = field;
            phi_m         = phi;
        }
        if (growDerivatives) {
            const auto capacity =
                    grownCapacity(derivativeCapacity(), derivativeCount, sizeof(double));
            derivatives_m = ScalarView(
                    Kokkos::view_alloc(Kokkos::WithoutInitializing, "FieldScratch::derivatives"),
                    capacity);
        }
        ++allocationEpoch_m;
    }
    return {CylindricalView(cylindrical_m.data(), count), CartesianView(field_m.data(), count),
            ScalarView(phi_m.data(), count),
            DerivativeView(derivatives_m.data(), count, derivativeColumns)};
}

void ExternalFieldScratch::release() {
    if (particleCapacity() || derivativeCapacity()) {
        Kokkos::fence("ExternalFieldScratch: release storage");
        derivatives_m = {};
        phi_m         = {};
        field_m       = {};
        cylindrical_m = {};
    }
}
