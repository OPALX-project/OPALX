# Whole-tracker and Poisson profiling

Set `OPALX_PROFILE_TRACKING=1` identically on every MPI rank before starting
OPALX. This adds fixed-name native `timing.dat` scopes with Kokkos completion
fences, no profiling MPI barriers, and a rank-zero batch-size/cache-miss histogram
in the run log. The default is off: no new timer registration, profiling fences
or histogram updates. Combine with `OPALX_PROFILE_EXTERNAL_FIELDS=1` for the
existing external-field details. Neither mode is an uninstrumented speed test.

`Trk setup`, `Trk loop` and `Trk final` cover execute's setup, tracking and final
output. `Trk step` is an inclusive inner-loop iteration. Its adjacent phase scopes
are `Trk control`, `Trk space charge`, `Trk external`, `Trk spin`,
`Trk transport 1/2`, `Trk processes`, `Trk reference`, `Trk apertures`,
`Trk losses`, `Trk probes`, `Trk probe save`, `Trk output` and `Trk end step`.
For boundary-controlled tracking, `Trk boundary` replaces ordinary preparation
and includes its drift, self-field/external evaluations and boundary trials;
it is not a standalone self-field timer. Transport 2 includes the second spin
half-step when enabled. Control may have several occurrences per iteration.
These timings include small adjacent host bookkeeping; transitions/fences and
code outside the inner loop leave a small parent-minus-child residual.

Children separate `Trk SC prepare` (frame/context preparation), `Ref advance`,
`Ref frame`, `Apt query`, `Apt frames`, `Apt mark`, `Out moments`, `Out log`,
`Out fields` and `Out write`. Aperture children are enabled only in the aperture
traversal, not in shared external-field traversal. A query includes bounds,
lookup and ordering; frame setup and final collective remain in its parent.
Probe children are `Probe reset`, `Probe kernel`, `Probe validate`, `Probe copy`
and `Probe records`; their totals also include the initial endpoint in setup.
`Trk probe save` measures buffered files saved inside the loop; final saving is
inside `Trk final`. These are the native PROBEs used for particle tune output.

Poisson children are `Psn reset`, `Psn flags` (allocation and clearing),
`Psn occupancy`, `Psn host copy`, `Psn select`, `Psn batch reset`,
`Psn slice upload`, `Psn Green copy` and `Psn ghosts`. Existing FFT/packing/field
phase timers remain unchanged. The select timer covers the NullDiagnostic batch
selection path; alternative diagnostic/slab paths retain the parent timer.
`Plan initial`, `Plan buffers`, `Plan full` and `Plan tail` are children of the
existing `2D5 Plan`, which itself overlaps startup warmup and physical solves.
Do not add all Plan time to a physical-solve partition. The histogram counts
calls to row-executor preparation and misses by actual batch count, including
warmup, locally on rank zero. It is not an MPI-global histogram. Repeated runs
within one process accumulate counts.

Never add inclusive parents and children together. `computeMoments` crosses
multiple callers and is not a disjoint top-level phase. Ordinary HDF5 timers do
not cover native PROBE loss-sink writes. A full `Trk output` scope captures
statistics preparation, reference field sampling and writing. A zero timer
means a scope was not used or its time rounds to zero, not that a feature has
no cost in other cases.

Run `TestTrackingTiming`, the field/aperture/probe and FFT2D5 suites with the
new variable both off and on at 1, 2 and 4 MPI ranks. The helper test checks fixed
registration, disabled behavior, completed kernels across adjacent phases,
exception cleanup, inactive aperture scopes and histogram hits/misses. Real
tracker runs must verify timer wiring and unchanged particle/diagnostic output.
For elapsed runtime, use an otherwise identical companion with both profiling
variables unset. No physics, field support, observation cadence or tolerance is
changed by this instrumentation.
