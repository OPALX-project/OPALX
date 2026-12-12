# General Enge derivative recurrence

Enge point evaluation uses factorial-normalized Taylor coefficients for arbitrary
polynomial coefficient arrays and every supported derivative order, 0–12. The
same helper serves symmetric and asymmetric Enge evaluation on host and device.
There is no lattice-specific coefficient or order branch.

For `h(x+t) = sum H[k] t^k`, Horner multiplication by `(x+t)/lambda` produces
the complete requested prefix. Exponential and reciprocal coefficients satisfy

```
E[0] = exp(H[0])
E[n] = sum(k=1..n) k*H[k]*E[n-k] / n
V[0] = 1/(1+E[0])
V[n] = -V[0]*sum(k=1..n) E[k]*V[n-k]
```

When `h(x)>=0`, evaluate `exp(-h)` and recover the function as
`exp(-h)/(1+exp(-h))`; higher derivatives are those of `-1/(1+exp(-h))`.
This keeps the exponential constant term at most one. Multiply Taylor
coefficients by `n!` to return derivatives. Preserve both edge contributions
and their parity, angular rescaling, requested order and exact support.
Extreme intermediate derivatives still depend on the parameter range.

The production recurrence avoids derivative-index lookups and general powers.
Existing index tables and `setupWorkspace`/`hN`/`gN` helpers remain available.
`getEnge` treats its workspace as scratch; its completed derivative prefix is
`ws.enge`. Call `setupWorkspace` before using the separate `gN` helper.

Symmetric point evaluation retains only the first edge's completed derivative
prefix, then reuses one recurrence workspace for the second edge. It declares
one 320-byte workspace and one 104-byte derivative array instead of two
320-byte workspaces. This changes automatic-storage lifetimes, not recurrence
arithmetic, edge-combination order, supported orders, coefficients or GPU launch
geometry. Compiler register/private-memory allocation and runtime must still be
measured; a smaller declared footprint alone does not establish a speedup.

The floating-point evaluation order changes. Regression checks use the existing
independent product-rule reference and absolute monomial-sum roundoff bound
(128 double epsilons); no prior tolerance is relaxed. Tests cover arbitrary
polynomials through degree 13, all requested prefixes 0–12, several scales,
zeros, tails, output shapes, workspace guards, host mirrors and model mutation.
Asymmetric Enge and complete ScalingFFA field tests cover integration. Run the
suites on one, two and four MPI ranks, with the HIP runs using distinct GPUs.

For performance comparisons retain frozen source and input hashes, and repeat
the one-GPU profile against the previous detailed profile. Completed-device
timers add fences, so a profiling comparison establishes stage cost rather
than unprofiled runtime. Quantify particle, statistics, RF and longitudinal
changes with unchanged inputs and engineering gates. Scratch-buffer reuse,
support masking and interpolation are separate changes.
