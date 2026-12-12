# Register-local apertures and bounded FFT plan reuse

`ParallelTracker` retains the existing candidate query, element order and
misalignment composition for aperture enforcement. It passes the composed
source-to-element transform to the frame-aware virtual
`markOutsideAperture(pc, toLocal)` overload. Kernels calculate local positions
in registers, update `InvalidMask`, and leave R/P/E/B/polarization untouched.
Disabled deletion flags are skipped before frame construction. The same global
newly-marked count and end-of-step deletion remain in place.

The old one-argument virtual entry point remains available for already-local
particles and delegates with a null transform. A null transform performs no
identity arithmetic, preserving that entry point's original position reads.
ElementBase, Box, SBend and MultipoleT implement both entries; box interception,
arc geometry, geometric body windows and strict aperture boundaries are
unchanged. Custom elements with specialized aperture predicates must implement
the frame-aware overload too; otherwise the base geometric predicate is used.
The existing repository overrides have all been migrated. This C++ interface
change does not change OPAL input syntax or physical apertures.

The former transform/inverse round trips were only approximate identities in
floating point. Removing them can change the accumulated rounding of particle
coordinates, momenta and fields. Regression runs must compare particle IDs,
retention, moments, RF/longitudinal diagnostics and quantitative particle
differences, rather than require identical full tracking output. No physical
cutoff, field order or numerical tolerance is changed.

For batched Poisson evaluation the public `solveBatched()` owns the electric
grid reset, including empty occupancy and optional potential output. The outer
algorithm omits its duplicate reset only for paths that call that solver.
The one-rank serial slice fallback keeps its original reset. MPI diagnostic
slab solves also use the batch-owned reset. There is still exactly one complete
reset before writing any occupied slice, so stale fields in unoccupied slices
cannot survive.

Native x/y row executors are cached in at most four plan pairs. The full-capacity
entry, when present, is pinned; arbitrary remainder sizes use LRU eviction.
The bound limits backend objects independently of tracking duration or the
sequence of occupancies. A single shared scratch allocation grows to the largest
workspace required by retained/requested plans. Transverse shape or batch-capacity
changes invalidate all entries and release that workspace. Spacing changes do
not require different FFT executors. Eviction drains queued users before native
plan destruction. The same kernels, FFT sizes and normalization are used on hits
and misses; no remainder is padded to a lattice-specific size.

`Apt frames` and the batched physical `Psn reset` timer should become zero in
the profiled PRAB case. `Apt mark` now includes the register coordinate transform.
The plan histogram records executions and misses without changing its semantics;
repeated remainders should reuse plans. Existing serial and diagnostic paths can
still enter their own reset scopes. Do not add inclusive parents and children.

Tests compare transformed masks against legacy local-frame dispatch for all four
predicate families, check pre-existing marks/disabled/empty inputs and exact
preservation of R/P/E/B/spin. Cache tests exercise arbitrary counts, LRU eviction,
full-plan retention, capacity/shape invalidation and fresh-versus-cached fields
and potential, including empty slices. Run on 1, 2 and 4 MPI ranks and both CPU
and GPU backends, followed by the unchanged PRAB short profile and a companion
with opt-in profiling disabled.
