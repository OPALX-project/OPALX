# LUMI Track-12 validation

PR #300's Kokkos witness-gather fix completed the full Track-12 run on one
MPI rank and one MI250 GPU (Slurm job `24536345`). The run used the archived
deck and checksum-verified inputs with 400,000 fixed primary electron
macroparticles, a 256 × 256 × 128 mesh and 1,501 steps of 6.00415 fs. Tracking
took 380.45 s. All six witness electrons and six witness positrons survived
to the final recorded time of 9.01223 ps.

Against the archived LUMI run, all 13,008 witness records matched by species,
particle ID, step and timestamp. The lab-frame position difference was
0.453 pm RMS and 2.64 pm at maximum. The maximum momentum difference was
1.03 × 10⁻⁸ in units of the electron mass times the speed of light. The
[earlier LUMI validation](lumi-validation-20261120/STATUS.md) describes the
same Track-12 setup.

## Vertical symmetry

The smooth manufactured solution has zero vertical displacement for every
witness. Across the 13,008 recorded states and four input birth states, the
vertical RMS difference was 1.737 µm overall, 2.455 µm for electrons and
0.05946 µm for positrons. Electrons accounted for 99.94% of the summed
squared vertical differences.

The fixed finite sample has local charge-density asymmetry about `y = 0`
despite its near-zero global vertical centroid. This gives the first witness
pair equal and opposite vertical kicks. The primary electron beams defocus
witness electrons and focus witness positrons, so the electrons drift farther
from the symmetry plane while the positrons oscillate near it.

The archived full-length controls (Slurm job `24128024`) support this
diagnosis. Reflecting the source in vertical position and momentum reversed
the vertical trajectories to within 1.66 pm. Centering the bounds by moving
the two extreme source particles changed the first kick by 0.58%. Pairing
every source particle with its reflection at fixed total charge reduced the
electron vertical RMS below 5 × 10⁻¹⁹ m.

The LUMI run directory is
`/flash/project_465002453/bb-track12-pr300-97b88ac7.AOkpKmYE/track12/`.
It contains the input deck, execution fingerprint, witness histories and both
comparison reports. The symmetry controls are under
`/flash/project_465002453/bb-y-symmetry-20261130/`.
