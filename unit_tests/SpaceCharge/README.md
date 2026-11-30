# FFT2D5 unit checks

`TestFFT2D5Algorithm` checks that a fixed laboratory source gives the same
physical fields when the moving reference frame changes. It also covers
multiple active containers, repeated solves, inactive containers and restoration
of coordinates and time steps after an open-path coverage error.

The complete solve prepares path geometry and particle projections once. A
focused comparison against the uncached diagnostic stages checks deposited
density and all electric/magnetic field components on nonuniform paths, including
zero-length segments, corner ties, periodic-seam probes, invalid particles and
changes of particle count, ordering and momentum. Standalone diagnostic stages
recompute projections; cached entries are refreshed for every complete solve.

The parallel segment/leaf build and team-parallel hierarchy are checked entry by
entry against the previous serial device build: all six geometry columns and every
used/padded bounding box must match exactly. Arc lengths retain the original
increasing-index addition order; no parallel scan reassociates the sum.

The nearest-segment hierarchy is checked directly against an independent exhaustive
scan: segment indices and all three cached coordinates must match exactly, with
no numerical tolerance. Probes include self-intersections, repeated segments and
vertices, corner/seam ties, adjacent floating-point coordinates, stale seeds after
movement/reordering, allocation changes, large translations and very small/large
coordinate scales (including subnormal squared lengths). Bounding-box pruning is
conservative; neither the previous segment nor path-index proximity restricts the
search. The existing field/density checks also compare the complete cached solve
with the uncached conversion.

`TestFFT2D5Numerics` checks the transverse slice solver against independent
rectangular-cell logarithmic-potential quadrature and analytic Gaussian fields. It covers
anisotropic cells, changes of length unit, boundary-cell self-force, potential
halos, mesh convergence and reuse of the slice workspace. Empty slices must
clear their fields; neutral slices with nonzero charge density must still be
solved.

The potential reference is the logarithmic Green function averaged over a
rectangular source cell, including its finite self term. The force is the
centered difference of that potential. Older snapshots of a point-sampled
kernel with a zero self term are replaced by this independent reference;
passing the tests does not establish convergence of a tracking simulation.

`TestSpaceChargeConfig` checks the supported solver settings, including the
explicit `FFT2D5MODEL="ORIGINAL"` selection. The original slice model does not
include a finite-source 3D operator or a curvature-correction operator.

Build and run the normal targets, for example:

```sh
cmake --build build-omp --target TestFFT2D5Algorithm TestFFT2D5Numerics TestSpaceChargeConfig --parallel 4
OMP_NUM_THREADS=1 OMP_PROC_BIND=false ctest --test-dir build-omp -R '^(TestSpaceChargeConfig|TestFFT2D5Algorithm|TestFFT2D5Numerics)$' --output-on-failure
OMP_NUM_THREADS=4 OMP_PROC_BIND=false ctest --test-dir build-omp -R '^(TestSpaceChargeConfig|TestFFT2D5Algorithm|TestFFT2D5Numerics)$' --output-on-failure
```

FFT2D5 supports MPI decomposition along the reference-path coordinate with
`PARFFTX=FALSE, PARFFTY=FALSE, PARFFTZ=TRUE`. Each rank owns complete transverse
planes and uses private heFFTe plans. Particle migration and field halo exchange
reuse the same IPPL particle packing and field halo infrastructure as OPEN.
The solver factory selects IPPL's Alltoall particle-count exchange for FFT2D5;
other solvers retain the default RMA count exchange. IPPL must provide
`ParticleSpatialLayout::setCountExchangeMode` and complete metadata copies before
host consumption, independently of timer fences. The small global
line-density profile is reduced separately for the longitudinal derivative.

`TestFFT2D5Parallel` checks both count modes with timer fences disabled, empty
and uneven ranks, particle ID and momentum preservation, and more than 5,000
updates per mode to exercise tag wrap. Run it with one, two and four MPI ranks.
`TestMultiContainerPartBunch` checks solver-factory count-mode selection and
restoration of the RMA default when selecting the Cartesian solver.

`TestFFT2D5Parallel` compares the distributed fields with direct discrete Coulomb
convolution using the cell-integrated logarithmic Green function, independently
of FFT execution. It checks open/closed paths, the periodic seam, slab boundaries,
both longitudinal deposition shapes, empty ranks and repeated migration. It also
checks all particle electric/magnetic components and restoration of coordinates,
momenta and IDs. Run it on 1, 2 and 4 ranks:

```sh
OMP_NUM_THREADS=1 mpiexec -n 1 build-omp/unit_tests/SpaceCharge/TestFFT2D5Parallel
OMP_NUM_THREADS=1 mpiexec -n 2 build-omp/unit_tests/SpaceCharge/TestFFT2D5Parallel
OMP_NUM_THREADS=1 mpiexec -n 4 build-omp/unit_tests/SpaceCharge/TestFFT2D5Parallel
```

Tracking inputs, published plots and the analytic ZeroSC comparison are stored
in the separate `OPALX-project/opalx-documents` repository under
`examples/2026/2d5-1`.

### Optional OPALX-side slice batching

`opalx case.in --2D5BatchSize 8` groups eight independent transverse slice
transforms using existing heFFTe R2C and complex row executors. One R2C
operation handles every x row across the batch; a transpose makes the y columns
contiguous for a second batched transform. The inverse reverses these steps.
Only x and y are transformed. Plans are cached for the full batch and current
remainder; source normalization is folded into the Green multiplication.
The option requires a positive integer; without it the serial slice path remains active. It is a
CPU and CUDA optimization and does not transform the longitudinal axis.
With z decomposition it batches each rank's local planes. If no batch size is
specified, multiple ranks use a local batch size of one. No IPPL source changes
are required. Inspection policies retain per-slice potential callbacks; with MPI,
callbacks receive local slice views and global longitudinal indices.

The batch tests compare potential including its transverse halo, all field
components, unchanged input charge and cleared empty/vacated slices with the
serial solver for sizes 1, 8, 32 and 64. They cover neutral sources, incomplete
batches, anisotropic rectangular grids, grid/spacing changes and the complete
solve under both open and closed longitudinal boundary modes. CLI parsing,
normalization and the same 100-step tracking pilot are checked separately.

### FFT2D5 timing and warmup

Like OPEN, FFT2D5 prepares its backend on a zero source before physical solves.
`2D5 Initialize` measures storage/path initialization; `2D5 Warmup` measures
backend preparation, including the separately reported `2D5 Plan` and
`2D5 Green Init` subphases. Warmup does not move particles, advance tracking,
or increment physical backend-solve counts. FFT execution during warmup is
excluded from runtime phase counters without resetting other instances' samples.

`2D5 First Solve` measures the first physical call, including first-use particle
and projection storage. `2D5 Solve` measures subsequent complete space-charge
calls, from frame entry through frame restoration and moments. A 100-step run
therefore has one first-solve sample and 99 steady-state samples. No physical
step is discarded. The old `mainTimer - OrbThreader` difference also includes
other tracking and output work and is not a solver-only measurement.

Phase timers cover geometry/projections, migration, deposition, density/field
halos, line density, transverse Poisson work, packing, forward/inverse FFTs,
Green multiplication, field extraction and gathering. They use the existing
IPPL timing output (`timing.dat` and the log), with local Kokkos fences so CUDA
measurements include completed device work. No extra MPI barrier is added.
Timers are inclusive: do not add parent and child totals. Phase totals include
all physical calls; geometry also includes post-migration projection refresh.
With `PIPEMODE=NONE`, the line-density timer measures only clearing disabled
longitudinal-field buffers. The batch path has no separate `2D5 Extract` work;
its field extraction is included in `2D5 Field`.

Finer geometry timers separate `2D5 Path Transform` (reference-path copy and
lab-to-solve transform, outside `2D5 Geometry`), `2D5 Segments` (directions,
lengths and leaf bounds), `2D5 Hierarchy` (arc-length prefix and bounds tree),
`2D5 Project First` (before migration), and `2D5 Project Post` (after migration;
zero on a single rank). Both projection timers include per-container projection
view allocation/resizing. Segments, hierarchy and projections are children of
`2D5 Geometry`; the post-migration projection is also inside `2D5 Migration`.
All names are registered in the same order on every rank, including empty slabs.
The distributed direct-convolution regression checks their per-solve sample
counts while retaining its field/particle oracles. The added completed-device
timing boundaries introduce synchronization overhead; they do not change the
geometry algorithm, numerical tolerances, discretization or MPI operation order.

For comparison with OPEN, `2D5 Poisson` is the backend timer; `2D5 Solve` has the
broader complete-space-charge scope described above. The warmup/timer regression
also checks that warming a second solver does not erase earlier measurements.

### Optional heFFTe slice-batching microbenchmark

`BenchmarkFFT2D5Batch` is an explicit, non-CTest experiment using the existing
heFFTe public plan and executor factories. It compares transverse potential and
fields with the actual `FFT2D5Poisson::solveBatched()` before timing. It does not
modify the production solver or transform the longitudinal coordinate.

Build only this target in the existing backend build directory, then run it from
an empty output directory. `--validate-only` checks rectangular, partial, sparse,
neutral and empty batches; `--quick` adds one small timing sweep. The default
measures 64×64×256/512 with batch sizes 1, 8, 32 and 64 and writes
`validation.csv` and `samples.csv`. Setup and warmup are excluded. The pinned
heFFTe no-reorder option is tested only at batch size one because multi-batch
numerical equivalence fails. This executable requires one MPI rank; it measures
local Poisson work, not MPI exchange or full tracking.

### Batched longitudinal density

The longitudinal profile uses one team reduction over all local transverse planes,
including deposited source ghosts, and one small host transfer. The existing
ordered global-bin accumulation, MPI profile sum, boundary ghosts, cell-area
scaling and centered gradient remain unchanged. Separate local scratch slots
preserve multiple ghost contributions that wrap to one global bin; an independent
host mirror prevents aliasing on CPU backends.

`BatchedLineDensityMatchesHostSumsOnTinySlabs` compares density and gradient with
independent host sums for signed nonuniform data, open/periodic boundaries,
unchanged input and nonzero-to-empty reuse. Tiny two/three-slice cases exercise
repeated global-bin mappings. This component test initializes storage directly:
IPPL's full halo exchange does not support one-plane local slabs. The existing
larger-grid distributed test separately checks all three fields against direct
convolution. Numerical tolerances are unchanged.

## Native solver cleanup and stage boundaries

### Ordered prefix and parallel bounds levels

Geometry preparation stores each device-computed segment length in a reusable
contiguous scalar buffer. It copies those lengths to a reusable host buffer,
computes the exclusive prefix in the original increasing-index addition order,
and copies the prefixes back. The 32768-segment PRAB path transfers 256 KiB each
way per solve. This replaces a long serial GPU-thread loop without reassociating
the floating-point sum. Two buffers add 16 bytes per segment (host plus device);
there are no per-step allocations after geometry storage is sized.

Independent bounds nodes run across the device in one kernel per tree level.
All levels use the same execution-space instance, so children complete before
their parent kernels; the existing phase fence completes the whole hierarchy
before projection. Each node retains the original left/right min/max operation,
including padded empty leaves and exact tie handling. All boxes and prefixes are
rebuilt from the current transformed path each solve. MPI operations, units,
boundary conditions and numerical tolerances are unchanged.

The original exact serial-device geometry and exhaustive projection oracles are
retained. `LargeHierarchyAndRepeatedPrefixMatchSerialDeviceExactly` additionally
checks every geometry entry and bounds node for 32768/32769 segments, repeated
zero-length segments and reused prefix buffers. The existing distributed field
and migration tests cover the completed hierarchy on 1, 2 and 4 MPI ranks.

FFT2D5 now has one transverse backend: the native cell-integrated free-space
solver. The compile-time IPPL comparison switch and its unused parameter wiring
are removed. Row batching still uses the existing heFFTe executors; MPI Green
initialization allocates one transform workspace, rather than one per batch slot.

The batch orchestrator delegates validation, buffers, Green preparation, row
plans, packing, transforms, multiplication and field extraction. Path preparation
separates storage, segments, hierarchy and projection; projection keeps the same
scoring, conservative bounds, fallback and tie order. Migration separates domain
checks, registered-coordinate staging, ownership transfer and restoration.
Deposition, line-density reduction and gathering have equivalent smaller stages.
These internal helpers stay in the existing files/classes; CUDA-launching stages
remain public for NVCC extended-lambda accessibility and carry internal Doxygen
contracts. Existing exact component oracles and independent field checks cover
these boundaries without changing tolerances.

### External-field stage profiling

For opt-in completed-device timers around external fields, including zero-field
FFA arithmetic and monitor passes, see
[external-field profiling](../Algorithms/ExternalFieldProfiling.md).

## Bounded row-plan cache and reset ownership

`TestFFT2D5PlanCache` checks arbitrary remainder reuse, fixed-size LRU eviction,
full-plan pinning, capacity/shape invalidation and fresh-versus-cached fields and
potential. Seeded inactive/empty slices must be reset by `solveBatched()`. Run on
1, 2 and 4 MPI ranks; each rank uses independent complete planes for these
backend checks. Existing `TestFFT2D5Numerics` verifies the serial fallback and
independent physical references on one rank; `TestFFT2D5Parallel` covers slab
ownership and halo behavior. See `../Algorithms/ApertureAndFFTCacheOptimization.md`
for reset ownership, memory/lifetime bounds and unchanged physics contracts.
