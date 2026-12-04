# FFT2D5 unit checks

The FFT2D5 solver (`src/SpaceCharge/FFT2D5/`) is tested component by component and as a
whole. CTest runs every executable on one rank; tests that need another rank count skip.

- `TestSlicePoisson`: the cell-averaged logarithmic kernel (self term, anisotropic cells,
  far-field quadrature branch, length unit) against independent 32-point quadrature; the
  potential of a unit source and of an elliptical disc; no self-force in boundary cells;
  second-order force convergence for a Gaussian; batched planes equal single planes; the
  bounded plan cache.
- `TestReferencePath`: the nearest-segment search against an exhaustive scan, with exact
  equality of segment and coordinates (self-intersections, repeated vertices, ties, extreme
  scales, 32768 and 32769 segments); hand-computed coordinates on lines, corners and an arc;
  file errors.
- `TestSliceGrid`: cloud-in-cell deposit and gather values, the transverse box, the ring fold,
  longitudinal profile sampling, the line density of one particle, the PIPEMODE coupling, the
  transverse field against direct convolution in every batch, active slices, charge halos and
  field ghosts, the line density on any rank count, and slab migration.
- `TestFFT2D5Algorithm`: complete solves with charge in both storage modes, the two-particle
  force and `B = beta t x E / c`, Gauss law of a uniform cylinder, smooth Gaussian slices on
  straight and curved paths, a parabolic line density, the ring seam, particles outside the
  transverse box, open-path coverage errors, rigid motions of path and bunch, several
  containers, repeated solves and batch sizes.
- `TestFFT2D5Parallel`: densities, fields, the line-density gradient and particle fields
  against direct convolution, with migration across slab boundaries and the ring seam.

Run the multi-rank tests by hand, for example:

```sh
for n in 1 2 4; do mpirun -n $n unit_tests/SpaceCharge/TestFFT2D5Parallel; done
for n in 2 4; do mpirun -n $n unit_tests/SpaceCharge/TestSliceGrid; done
```

The solver reports the IPPL timers `2D5 Initialize` (path, grid and FFT plans, built on the
first solve), `2D5 Solve` and, inside it, `2D5 Project`, `2D5 Migration`, `2D5 Scatter`,
`2D5 Line density`, `2D5 Poisson` and `2D5 Gather`. They add no fences: on GPUs they measure
launch time unless a stage synchronises.
