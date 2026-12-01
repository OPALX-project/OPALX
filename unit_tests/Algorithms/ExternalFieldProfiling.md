# External-field stage profiling

Set `OPALX_PROFILE_EXTERNAL_FIELDS=1` before starting OPALX. The value is read
once per process and must be identical on all MPI ranks. The default is off.
When off, the instrumentation registers no extra IPPL timers and adds no fences.

```bash
export OPALX_PROFILE_EXTERNAL_FIELDS=1
export OMP_NUM_THREADS=1
srun --ntasks=1 --gpus-per-task=1 --gpu-bind=map_gpu:0 \
  --gres-flags=allow-task-sharing --cpu-bind=cores \
  /path/to/instrumented/opalx --info 1 --2D5BatchSize 128 benchmark.in
```

This is the one-rank launch fragment for the existing LUMI allocation; use its
normal module, MPICH and input setup. Fencing changes scheduling and adds
overhead. Profile to locate costs; compare speedups in a separate run with this
variable unset. No MPI barriers are added. Physics formulas, units, supports,
element order and numerical tolerances are unchanged.

## Native timer groups

All 23 stage names are registered together on every tracker rank, including
unused stages. They appear in `timing.dat`; no `timing.json` is needed. Every
active scope fences before starting and before stopping, so completed device
work is measured. The parent external-field timer also drains prior queued PIC
work before starting in profiling mode.

| Group | Names beginning with `Ext ` | Interpretation |
|---|---|---|
| Passes | `source loss`, `field pass`, `monitor pass` | Separate field and monitor traversals |
| Traversal | `bounds`, `candidates`, `path query`, `candidate order`, `frame setup`, `frame to local`, `element apply`, `frame to bunch` | Shared across the field and monitor passes |
| Candidate children | `candidate alloc`, `candidate scan`, `candidate copy`, `candidate host` | Active-flag allocation/initialization, device support search, copy to host, host set construction |
| FFA classes | `FFA zero`, `FFA nonzero` | Inclusive calls with zero/nonzero B0, including allocation and release |
| FFA children | `FFA alloc`, `FFA coordinates`, `FFA phi copy`, `FFA fringe`, `FFA field`, `FFA release` | Scratch allocation/initialization, chart conversion, phi packing, fringe derivatives, polynomial/rotation/accumulation, scratch release |

Traversal timers are active only within `computeExternalFields`, so the shared
aperture traversal is excluded. Passive PROBEs remain independent diagnostics.
FFA scratch allocation/kernel order is retained; profiling measures releases
explicitly in the same reverse declaration order. Bounds include their existing
MPI reductions and waits. Uninstrumented host work and fence overhead remain in
inclusive parents; child sums are not an exact partition. Rank maxima across
different timers need not occur on the same rank.

Rank peers within each group using:

```bash
~/.venv-h6/bin/python tools/analyse_external_fields.py /path/to/timing.dat \
  --out /path/to/external-ranking
```

The script writes a CSV with maximum, minimum and average rank wall times and
keeps overlapping groups separate. CPU unit-test timings establish timer wiring,
not the ranking of LUMI GPU costs.

## Skips implemented after measuring the baseline

The tracker caches whether the prepared beamline contains any
`ElementType::MONITOR`, then guards the ordinary monitor pass and the
accepted-step monitor pass under boundary control. This removes its bounds
reduction and frame round trips when no MONITOR exists. Actual MONITOR elements
still run, and passive PROBEs remain enabled. The cache is refreshed for each
prepared beamline without per-step scans or new MPI collectives. Removing unused
frame round trips can change floating-point rounding; beam regressions therefore
compare quantitative differences without relaxing numerical tolerances.

For zero-field FFA elements, an early return from the accumulating particle
`ScalingFFAMagnet::apply(pc)` when `config_m.Bz_m == 0` skips scratch allocation,
fringe and field arithmetic. The element's geometry and aperture handling remain.
The raw batch field getter has an overwrite contract: a shared zero-field fast
path there would have to clear its output rather than simply return. This change
leaves that getter untouched. The scalar getter already handles zero field.
The zero-field element's frame transforms are retained to isolate the arithmetic
change.

With profiling enabled, a monitor-free lattice leaves `Ext monitor pass` at zero,
and skipped particle applications do not enter `Ext FFA zero`. Explicit raw batch
lookups can still enter that timer. Measure optimization speedups with profiling
disabled, using unchanged inputs and the clean pre-skip baseline.

## Frame-aware field accumulation

The ordinary external-field pass can now accumulate ScalingFFAMagnet and
VariableRFCavity contributions directly in the bunch frame. Each element remains
an individual object, applied once in the existing candidate order with its own
placement and misalignment. For parent-to-element transform `(R,o)`, evaluate at
`r_local = R(r-o)` and add `R^T B_local` (or `R^T E_local`) to the existing parent
field. The position transform is fused into that element's coordinate kernel;
the new-contribution rotation is fused into its final field kernel. Separate
elements, candidate selection and fringe kernels are not fused.

This eliminates whole-container position, momentum, accumulated-field and spin
round trips for those field applications. Arbitrary supported fringe coefficients
and orders, exact native support, SI units, and RF midpoint time are unchanged.
No extra particle buffers, host particle transfers, MPI calls or steady-state
kernel launches are introduced. The internal capability rejects unimplemented
models and subclasses without mutation; their virtual applications retain the
existing frame path. Aperture and monitor callbacks remain independent.

Removing redundant round trips changes floating-point rounding and reduces
spurious drift in the stored particle state. Boundary points use the native
support formula at the transformed input position; repeated old round trips can
move a point across a support face. Tests compare scalar fields, ordered additive
fields and legacy round trips on interior points, with exact preservation of
positions, momentum and spin. New frame tests cover composed three-dimensional
placement/misalignment/bunch transforms, both FFA radius signs, Tanh/Enge/
AsymmetricEnge models, orders 0–12, RF time models, zero fields, empty local ranks
and unsupported subclasses. No existing numerical tolerances are changed.

## Verification

Run `TestExternalFieldTiming` and `TestScalingFFAMagnet` with the variable both
unset and set to `1`, on one, two and four MPI ranks. The former checks context
lifetime, fixed timer registration and completed work recorded once. The latter
checks exact profiling-on/off batch fields, accumulation/overwrite behavior,
zero fields and empty local ranks. A counting fringe model also verifies that
zero-field particle application never evaluates the fringe, retains seeded E/B,
preserves aperture marking, and leaves raw getter overwrite behavior intact.
Existing device-field, monitor, passive-probe, aperture and 2D5 MPI tests cover
the surrounding behavior. No numerical tolerance is loosened.

## Retained particle scratch

ScalingFFA particle application now reuses per-container storage. `Ext FFA alloc`
includes capacity checks/growth and active derivative zeroing; `Ext FFA release`
releases borrowed call views (raw lookup still frees temporary storage). Retained
arrays are released at container cleanup, outside per-element timing. See
`../AbsBeamline/FieldScratchReuse.md` for ownership, execution and test contracts.
