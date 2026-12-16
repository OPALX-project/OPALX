// Copyright (c) 2026, Paul Scherrer Institut, Villigen PSI, Switzerland
#ifndef OPALX_EXTERNAL_FIELD_SCRATCH_H
#define OPALX_EXTERNAL_FIELD_SCRATCH_H

#include <Kokkos_Core.hpp>
#include <cstddef>
#include "Types/Vector.h"

/** Reusable transient field storage, owned by one particle container.
 * Calls for that container must be serialized on Kokkos's default execution
 * queue, like its field accumulators. No contents survive as physical state.
 * Capacity grows on demand and never follows particle sorting or migration.
 * Returned pointer-wrapped views have exact active extents and borrow storage;
 * they must not outlive the owner or a subsequent growth/release operation.
 */
class ExternalFieldScratch {
public:
    using CylindricalView = Kokkos::View<ippl::Vector<double, 5>*>;
    using CartesianView   = Kokkos::View<ippl::Vector<double, 3>*>;
    using ScalarView      = Kokkos::View<double*>;
    using DerivativeView  = Kokkos::View<double**>;
    struct Views {
        CylindricalView cylindrical;
        CartesianView field;
        ScalarView phi;
        DerivativeView derivatives;
    };

    ExternalFieldScratch() = default;
    ~ExternalFieldScratch();
    ExternalFieldScratch(const ExternalFieldScratch&)            = delete;
    ExternalFieldScratch& operator=(const ExternalFieldScratch&) = delete;

    /** Ensure capacity and return exact-count/column views. Contents are scratch.
     * Growth waits for queued users before replacing storage. Steady-state calls
     * do not allocate, clear storage or fence; the evaluator initializes every
     * value its kernels read. An empty rank needs no allocation.
     */
    Views prepare(std::size_t count, std::size_t derivativeColumns);
    void release();  ///< Wait for queued users, then relinquish all capacity.
    std::size_t particleCapacity() const { return cylindrical_m.extent(0); }
    std::size_t derivativeCapacity() const { return derivatives_m.extent(0); }
    std::size_t allocationEpoch() const { return allocationEpoch_m; }

private:
    CylindricalView cylindrical_m;
    CartesianView field_m;
    ScalarView phi_m, derivatives_m;
    std::size_t allocationEpoch_m = 0;
};

#endif
