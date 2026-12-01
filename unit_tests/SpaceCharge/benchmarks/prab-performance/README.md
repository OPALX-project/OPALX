# PRAB 2D5 performance checkpoint

This checkpoint contains ordered-prefix/parallel-hierarchy construction, general
Enge recurrence, per-container external-field scratch reuse, absent-monitor and
zero-field FFA skips, register-local aperture checks, batch-owned field reset,
and bounded FFT row-plan caching. Optional native timers expose external-field,
whole-tracker, probe and Poisson costs. GPU field fusion is a proposal only; it
is not implemented here.

![Optimization progress](progress-overview.png)

## Frozen benchmark

| Parameter | Value |
|---|---|
| Beam | 300 MeV protons, transverse KV, 50 pi mm mrad |
| Macroparticles | 131072 |
| Physical bunch population | 2.08e13 |
| Initial longitudinal distribution | Gaussian, rms length 1.5 m, rms energy spread 0.6 MeV |
| RF | Two 60 kV gaps |
| Step / window | 20 ps; 22854 steps, 1.2500481521083 nominal turns |
| Mesh / batching | 128 x 128 x 763 full-ring cells; about 128 longitudinal cells across the bunch; batch 128 |
| Field order | MAX_Y_POWER=5 |
| Longitudinal space charge | Disabled |
| Latest allocation | One MPI rank/GPU, seven CPUs, 64 GiB; OMP/BLAS threads=1 |
| Build | Release, -O3 -DNDEBUG, HIP gfx90a |

All 22 frozen input/data hashes match across the compared campaigns. These are
short single-run/node measurements, including startup; no repeated-run
uncertainty or new long-term NAFF convergence is established.

Matched one-GPU runs with extra profiling disabled changed from **1061.56 to
320.23 s/nominal turn: 3.315x faster, 69.83% less time**. The broader starting
run used two GPUs and 1207.15 s/turn, so its 3.770x wall-time comparison also
includes a hardware/rank change. The latest change alone is 416.54 to 320.23
s/turn (23.12% less time).

Current full profiling gives 348.79 s/turn: external fields 157.51 (45.16%),
space charge including preparation 102.80 (29.47%), native probes 40.70
(11.67%), apertures 27.92 (8.00%), other work 19.86 (5.69%). Fringe derivatives
61.21 and external frame transforms 43.04 s/turn are nested within external
fields. Profiling adds completion fences; do not mix its component times or
intermediate speedup ratios with extra-profiling-off measurements.

## Validation and provenance

`validation.csv` records 79 local OpenMP and 79 LUMI HIP MPI launches, including
one/two/four-rank tests, profiling off/on, full single-rank 2D5 numerics and
multi-rank field/migration coverage. Six real tracker CLI checks also exercise
MONITOR-present/absent inputs on one/two/four ranks. All 131072 particles survive
both latest benchmark runs. RF/longitudinal gates pass; relative final-width and
emittance-history changes are below 9e-10, and matched-particle RMS differences
are below 4e-9 of beam width. No numerical tolerances were changed.

The frozen test matrix excluded the pre-existing working-tree fixture
`CyclotronProbeTest.ClippedCrossingsAdvanceHistoryWithoutConsumingPassages`,
which expects a crossing with zero interpolated normal momentum. That unrelated
uncommitted test edit is not part of this checkpoint; the other 13 probe tests
in the frozen working tree passed. Thus the CSV records the tested frozen
working tree, not a claim that an unfiltered new-checkout suite has been run.

- OPALX starting commit: `89288ced694b96d0f50e71c69469f49ae57264e3`.
- Tested IPPL commit: `78651d0ba01a831333bf515cf37c2349a2511135`, plus
  [`ippl-migration.patch`](../../../../cmake/patches/ippl-migration.patch) (SHA256
  `764b5261b1815b17e8e072276c6da49e8be68516cb341a835d3be6b5de4db0dd`).
- Kokkos Kernels starting commit: `a77a71ebe3939db7f1d855e22511e605e08677ac`;
  the frozen build also has its existing CMake unused-variable cleanup.
- Frozen OPALX source fingerprint:
  `5230a6bb062f47363fc9d02cd191a6e0e00a010ee13c37f06b3d1f06eca1c328`.
- HIP executable SHA256:
  `127a5171566a519dffd6addbdcd6999e911d981b2a5f7e05967a299234568569`.
- Build/test job: 24153506; full profile: 24153507; extra profiling off: 24153508.
- Evidence archive SHA256:
  `f4600ba6d12d9eeaa8767c8a8487c604baf54b14f83e940267184f112709683e`.

Full input decks, raw outputs, build setup, manifests and validation scripts stay
on LUMI under:

```text
/flash/project_465002453/2d5-PRAB-PAPER/analysis/benchmarks/tracker-opt-89288ced6-20261130
```

Use `summary/` for the published report and tables; run outputs are under
`emittance-50/outputs/`. Local full evidence is in
`/Users/adelmann/git/opalx/output/prab-tracker-opt-20261130/`.

## Dependency and run instructions

The new count-mode calls in SpaceChargeFactory require the bundled
`cmake/patches/ippl-migration.patch`; an unpatched IPPL at the recorded commit
does not provide that API. The patch also completes asynchronous migration
metadata copies before host consumption, independently of profiling fences.
OPALX now applies the complete patch to its fetched dependency during CMake
configuration and accepts an already patched dependency on repeated runs.
An incompatible or partially patched source stops configuration with a diagnostic.

An explicit `FETCHCONTENT_SOURCE_DIR_IPPL` checkout is never modified by this
step and must already contain the complete patch. This preserves the existing
patched benchmark checkout and other user-managed IPPL sources.

For a fresh reproduction, create a separate IPPL checkout at the recorded
commit, then check/apply the patch there (do not reapply to the existing patched
benchmark checkout):

```sh
git clone https://github.com/IPPL-framework/ippl.git /path/to/ippl-prab
git -C /path/to/ippl-prab checkout 78651d0ba01a831333bf515cf37c2349a2511135
git -C /path/to/ippl-prab apply --check /path/to/OPALX/cmake/patches/ippl-migration.patch
git -C /path/to/ippl-prab apply /path/to/OPALX/cmake/patches/ippl-migration.patch
```

Configure OPALX with the platform's existing dependencies/options and
`-DFETCHCONTENT_SOURCE_DIR_IPPL=/path/to/ippl-prab`. The exact tested local
`build_openmp` and frozen LUMI configure scripts retain their patched dependency
paths; building this commit does not require changing those paths.

For tests, build/run `TestFFT2D5Algorithm`, `TestFFT2D5Numerics`,
`TestFFT2D5Parallel`, `TestFFT2D5PlanCache`, `TestEnge`, `TestAsymmetricEnge`,
`TestScalingFFAMagnet`, `TestMarkOutsideAperture`, `TestExternalFieldTiming`,
`TestTrackingTiming`, `TestParticleContainer`, `TestMultiContainerPartBunch`,
`TestMonitor`, `TestPassiveRingProbe` and `TestDeviceExternalField` as relevant.
Full numerics and generic device-field suites run on one rank; the frozen
matrix in validation.csv specifies the remaining rank/mode combinations.

Use the frozen LUMI module/configuration scripts, executable and smoke deck for
the identical profile. A one-rank allocation's launch fragment is:

```sh
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OPALX_PROFILE_EXTERNAL_FIELDS=1
export OPALX_PROFILE_TRACKING=1
srun --ntasks=1 --gpus-per-task=1 --gpu-bind=map_gpu:0 \
  --gres-flags=allow-task-sharing --cpu-bind=cores \
  /path/to/opalx --info 1 --2D5BatchSize 128 /path/to/smoke.in
```

Run from the same per-case output-directory layout as the frozen run so relative
lattice/particle paths resolve. For performance validation use a separate output
directory and unset both profiling variables. Timing comes from native
`timing.dat`; no timing.json or timing wrapper is used.

Recompute this checkpoint's headline and cost tables:

```sh
~/.venv-h6/bin/python unit_tests/SpaceCharge/benchmarks/prab-performance/analyse.py
```

Use `tools/analyse_external_fields.py /path/to/timing.dat --out /path/to/results`
for detailed external timer groups. See `unit_tests/Algorithms/ExternalFieldProfiling.md`,
`TrackingProfiling.md`, `ApertureAndFFTCacheOptimization.md`, and the fringe/scratch
design notes under `unit_tests/AbsBeamline/` for behavior and lifetime contracts.
