# Axisymmetric space charge

`FIELDSOLVER, TYPE=AXISYMMETRIC` computes the self-fields of one finite bunch about
the fixed longitudinal axis of a straight `LINE`. It is intended for round,
approximately on-axis beams in guns and injectors. Particles retain their full
three-dimensional positions and momenta and experience the usual beamline fields.
`RUN` rejects this solver on a `RING`.

## Input

Define the solver before `TRACK` and reference it from `RUN`. In this fragment,
`GunLine` and `Beam1` are existing definitions. `MINBINEMITTED=0` enables the
self-field update as soon as the first macroparticle is present.

```opal
OPTION, MINBINEMITTED=0;

GunSC: FIELDSOLVER, TYPE=AXISYMMETRIC, NR=16, NZ=32,
    MIN_GRID=1e-7, BBOXINCR=2.0,
    PARFFTX=FALSE, PARFFTY=FALSE, PARFFTZ=TRUE;

TRACK, LINE=GunLine, BEAM=Beam1, DT={1e-12}, MAXSTEPS={1000}, ZSTOP={0.25};
    RUN, METHOD=PARALLEL, FIELDSOLVER=GunSC, SCFIELDUPDATE="MIDPOINT";
ENDTRACK;
```

For collective RK4, set `TIMEINTEGRATOR="RK4"` on `TRACK` and omit
`SCFIELDUPDATE` from `RUN`. The mover inserts newborns at their birth
positions and by default holds one gathered self-field through the four stages.
Time-dependent external fields use stage times measured from each particle's
birth or the step start, whichever is later, through the common endpoint.
This mode uses a `LINE` with continuous external fields and unpolarized beams.

For four fresh RZ solves on each eligible step, add `RK4_STAGE_SOLVES=TRUE`
to `FIELDSOLVER`. Leave `REUSE_FIELDS` false.
Each stage uses the current particle state and the same laboratory cathode
position. The image cutoff counts whole steps. During emission the fractional
charge weights still span the whole step, so convergence through particle
births requires a separate check.

| Setting | Meaning |
| --- | --- |
| `NR`, `NZ` | Required positive integer radial and longitudinal grid sizes. Use at least as many longitudinal cells as MPI ranks. |
| `MIN_GRID` | Minimum longitudinal cell spacing in the bunch frame, in metres. The default is `1e-7`. Short bunches use a wider mesh at the specified `NZ`. |
| `BBOXINCR` | Percentage padding for the adaptive bunch bounds. The default is `2.0`. |
| `PARFFTX`, `PARFFTY`, `PARFFTZ` | The default `FALSE`, `FALSE`, `TRUE` selects longitudinal MPI decomposition. Keep this combination for multi-rank tracking. |

For a planar conducting cathode, enable either `ZEROFACE_R0Z=TRUE` or
`SHIFTED_GREENS_FUNCTION=TRUE` on the `EMISSIONSOURCE`, with `R0Z` specifying the
plane position. Both flags select the same annular image calculation for this
solver. Only one plane is supported per run. `ZEROFACE_MAXSTEPS` limits how many
global steps use the images, with `0` keeping them active throughout the run.
While images are active, the interpolated tangential electric field vanishes at
`R0Z` even when the plane lies inside a mesh cell. Leave `ZEROFACEPLANEDUMP` at `0`.

During emission, a particle born at the end of a tracking step contributes to
the mesh bounds and source charge starting with the next step.

## Reuse fields after emission

By default, OPALX solves for a fresh space-charge field at each eligible update.
To reuse fields for a slowly evolving bunch after emission, add these settings
to its `FIELDSOLVER` definition.

```opal
REUSE_FIELDS=TRUE, REUSE_MAXSTEPS=8, REUSE_MAXTIME=24e-12, REUSE_TOL=0.01
```

| Setting | Default | Meaning |
| --- | --- | --- |
| `REUSE_FIELDS` | `FALSE` | Enable post-emission field reuse. |
| `REUSE_MAXSTEPS` | `8` | Positive integer cap on consecutive updates that can reuse one full solve. |
| `REUSE_MAXTIME` | `24e-12` | Positive, finite limit in seconds between the tracker step-start time at the last full solve and the current step-start time. |
| `REUSE_TOL` | `0.01` | Limit on the log change in rest-frame aspect ratio, the change in each lab electric amplitude factor from unity, and the L1 change in the signed normalized charge profile. |

The electric amplitude check in `REUSE_TOL` plays the role of ASTRA's
`Max_scale`. The radial and longitudinal lab electric scaling factors must
each remain within `1 ± REUSE_TOL`. `REUSE_MAXSTEPS` plays the role of ASTRA's
`Max_count`. OPALX derives its scaling factors from an affine rescaling of the
cached bunch-frame potential and the current boost. ASTRA uses fitted
aspect-ratio-dependent exponents. OPALX also checks the aspect ratio and the
coarse charge profile and limits the elapsed time since the full solve.
[ASTRA V3.2 manual, §4.4.7](https://www.desy.de/~mpyflo/Astra_manual/Astra-Manual_V3.2.pdf#page=18)

Reuse follows the changing bunch size and velocity. Each update gathers fields
at the current particle positions. Reuse requires a single charge sign and
positive radial and axial RMS sizes. Emission, active cathode images, population
or charge changes, gaps in the update sequence, and particles outside the
rescaled mesh support require a fresh solve. A finite `ZEROFACE_MAXSTEPS` allows
reuse after the images expire and a fresh free-space field is available.

The settings apply to `TYPE=AXISYMMETRIC`. Both LF2/Boris and collective RK4
make a reuse decision at each collective field update. Use a tolerance
between zero and one, excluding the endpoints. To measure the numerical effect,
compare the observables of interest against the same input with `REUSE_FIELDS=FALSE`.

The strict setting used in the 10,000-particle injector benchmark is

```opal
REUSE_FIELDS=TRUE, REUSE_MAXSTEPS=2, REUSE_MAXTIME=6e-12, REUSE_TOL=0.001
```

## Developer reference

The Doxygen model page derives the particle and field
discretization, cathode images, Lorentz transformation, reuse criteria, and
MPI execution.
Build the repository's Doxygen target to open the rendered equations.

    cmake -S . -B build_openmp -DOPALX_BUILD_DOCS=ON
    cmake --build build_openmp --target opalx_docs

Open `build_openmp/docs/html/pages.html` and select **Axisymmetric space charge**.
