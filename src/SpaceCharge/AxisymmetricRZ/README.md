# Axisymmetric space charge

`FIELDSOLVER, TYPE=AXISYMMETRIC` computes the self-fields of one finite bunch about
the fixed longitudinal axis of a straight `LINE`. It is intended for round,
approximately on-axis beams in guns and injectors. Particles retain their full
three-dimensional positions and momenta and experience the usual beamline fields.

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
Leave `ZEROFACEPLANEDUMP` at `0`.

## Developer reference

The Doxygen model page derives the particle and field
discretization, cathode images, Lorentz transformation, and MPI execution.
Build the repository's Doxygen target to open the rendered equations.

    cmake -S . -B build_openmp -DOPALX_BUILD_DOCS=ON
    cmake --build build_openmp --target opalx_docs

Open `build_openmp/docs/html/pages.html` and select **Axisymmetric space charge**.
