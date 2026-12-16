# Reusable particle field scratch

ScalingFFA particle application shares one `ExternalFieldScratch` owned by its
particle container. Containers/species have independent storage; successive
lattice elements use the same workspace. There is no per-magnet or global cache.
Raw batch lookups retain the public API and use a temporary workspace.

Cylindrical positions, cylindrical fields and azimuths retain a high-water
particle capacity. A flat derivative allocation retains its high-water scalar
capacity. Pointer-wrapped views expose exactly the live particle count and
requested derivative columns using the original Kokkos view layout. Changing
counts/orders repacks the active view without resizing when capacity suffices.
Unused capacity never enters the field calculation and scratch is not physical
particle state: sorting, deletion and migration require no history remapping.

Each call completely overwrites positions, azimuths and cylindrical fields.
Active derivative entries are reset to zero with the default execution instance,
preserving the previous zero-initialized allocation semantics for generic fringe
fallbacks too. This work is charged to `Ext FFA alloc`, together with capacity
checks/growth. No field formula, support test or derivative order changes.

Kernels for a container must be submitted serially to the default Kokkos queue,
as its accumulators already require. Steady-state workspace preparation neither
allocates nor fences. Growth waits for prior borrowed-view users before replacing
storage. Release waits before freeing storage; container destruction explicitly
releases scratch while its particle attributes are alive. Allocation and cleanup
are defined out of line in libopalx. Retained allocations use no initialization;
only active values which need initialization are cleared.

`Ext FFA release` measures release of temporary call views. Retained storage is
freed once on container cleanup (or explicit release), rather than per element;
raw batch calls release their temporary storage within the timer scope. Profile
these semantics with the same inputs and completed-device timers, and compare
unprofiled runtime separately when requested.

Regression checks verify exact active extents/layout on CPU and GPU, allocation
reuse, growth/shrink and order changes, queued-reader completion at growth/release,
independent containers, repeated element calls, invalid dimensions, empty ranks,
and bitwise equality of cached/fresh field results for Tanh, arbitrary-polynomial
Enge, asymmetric Enge and the generic fringe fallback. Existing scalar/reference,
accumulation/overwrite, aperture and MPI field checks remain unchanged. Run these
and relevant particle-container suites on 1, 2 and 4 MPI ranks with profiling off
and on. No numerical tolerance is relaxed.
