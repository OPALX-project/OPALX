# OPALX

## Continuous Integration

[![CPU Serial](https://github.com/OPALX-project/OPALX/actions/workflows/cpu-serial.yml/badge.svg)](https://github.com/OPALX-project/OPALX/actions/workflows/cpu-serial.yml)
[![CPU Serial Smoke Tests](https://github.com/OPALX-project/OPALX/actions/workflows/smoke-tests.yml/badge.svg)](https://github.com/OPALX-project/OPALX/actions/workflows/smoke-tests.yml)
[![CPU OpenMP](https://github.com/OPALX-project/OPALX/actions/workflows/cpu-openmp.yml/badge.svg)](https://github.com/OPALX-project/OPALX/actions/workflows/cpu-openmp.yml)
[![GPU CUDA](https://github.com/OPALX-project/OPALX/actions/workflows/gpu-cuda.yml/badge.svg)](https://github.com/OPALX-project/OPALX/actions/workflows/gpu-cuda.yml)
[![GPU HIP](https://github.com/OPALX-project/OPALX/actions/workflows/gpu-hip.yml/badge.svg)](https://github.com/OPALX-project/OPALX/actions/workflows/gpu-hip.yml)
[![GPU SYCL](https://github.com/OPALX-project/OPALX/actions/workflows/gpu-sycl.yml/badge.svg)](https://github.com/OPALX-project/OPALX/actions/workflows/gpu-sycl.yml)
<a href="https://my.cdash.org/index.php?project=OPALX">
    <img alt="CI/CD CSCS" height="20" src="https://my.cdash.org/img/cdash.svg">
</a>

OPALX uses GitHub Actions to check pull requests to `master`. Checks run only on non-draft pull requests and only for the newest commit: a new push, or converting the pull request to draft, cancels checks that are still running.

- `Check clang-format` and `CPU Serial` run on every non-draft pull request.
- `CPU Serial Smoke Tests`, `CPU OpenMP`, `GPU CUDA`, `GPU HIP`, and `GPU SYCL` run only while the `smoke-compile-checks` label is set. Add the label when the change is ready for these checks; removing it cancels the running checks.

The `Build & Unit Tests` job of `CPU Serial` is the only required check and has to pass before a PR can be merged. The other checks provide additional feedback.

### Formatting Checks

- `Check clang-format`: checks the formatting of changed source and unit test files in the pull request using clang-format 21.1.8. This check is **not required**.

See [IPPL's formatting documentation](https://ippl-framework.github.io/Manual/sections/for-developers/workflow/index.html#automatic-code-formatting) for instructions on setting up pre-commit hooks.

### Compilation

- `CPU Serial`: compiles debug OPALX and the unit tests with `PLATFORMS=SERIAL`. This check is **required**.
- `CPU OpenMP`: compiles debug OPALX and the unit tests with `PLATFORMS=OPENMP`. This check needs the label and is **not required**.
- `GPU CUDA`: compiles debug OPALX and the unit tests with CUDA for NVIDIA `AMPERE80`. This check needs the label and is **not required**.
- `GPU HIP`: compiles debug OPALX and the unit tests with HIP for AMD `AMD_GFX90A`. This check needs the label and is **not required**.
- `GPU SYCL`: compiles release OPALX and the unit tests with SYCL for Intel `INTEL_PVC`. This check needs the label and is **not required**.

The GPU workflows only compile, because the CI runner cannot execute GPU code.

### Running Tests

- Unit tests run with the `CPU Serial` build.
- Unit tests run with the `CPU OpenMP` build.
- A subset of fast regression tests from [OPALX-project/regression-tests-x](https://github.com/OPALX-project/regression-tests-x) runs in `CPU Serial Smoke Tests` and checks results against the tests' `.rt` metrics. This workflow builds its own debug `PLATFORMS=SERIAL` binary without the unit tests, needs the label, and is **not required**. The current regression subset is:
  - `Drift-1-fromfile`
  - `Drift-4-multi-emit-open`
  - `FodoCell-fromfile`

### Quick start with Docker

A CPU (OpenMP) build of OPALX is published as a Docker image for x86-64 and
ARM64. It runs on Linux, on Windows with WSL 2, and on Intel and Apple Silicon
Macs, with nothing to compile. With [Docker](https://docs.docker.com/get-started/get-docker/)
installed, this runs one of the [regression tests](https://github.com/OPALX-project/regression-tests-x):

```bash
git clone --depth=1 https://github.com/OPALX-project/regression-tests-x.git
cd regression-tests-x/RegressionTests/Drift-1-fromfile
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/data" ghcr.io/opalx-project/opalx:cpu Drift-1-fromfile.in --info 2
```

The results, such as `Drift-1-fromfile.stat`, are written next to the input
file. To run your own input file, use the same command in its directory with
its name. [docker/README.md](docker/README.md) covers MPI and OpenMP settings,
image tags, building the image, a development container and a step-by-step
guide for Macs.


## Manual and Documentation

[OPALX documentation](https://opalx-project.github.io/opalx-manual)

[Axisymmetric space charge for photoinjectors](src/SpaceCharge/AxisymmetricRZ/README.md)


## Dependencies

In order to compile OPALX, make sure you have the following dependencies installed on your system:

```
cmake/3.25.2
openmpi/4.1.5_slurm
gcc/12.3.0             
gnutls/3.5.19
cuda/12.8.1
```

Other dependencies are fetched and installed in the opalx installation.

A Fortran compiler (for example `gfortran`) is also required. Reference
BLAS/LAPACK and LAPACKE 3.12.1 are fetched with a pinned archive checksum;
no separate LAPACK installation is needed. Select a non-default compiler with
`-DCMAKE_Fortran_COMPILER=/path/to/compiler`.

```
ippl/3.6.0
hdf5/1.10.8_slurm  
H5hut/2.0.0rc6_slurm  
gtest/1.13.0-1
```

## Building OPALX

```bash
git clone https://github.com/OPALX-project/OPALX.git
cd OPALX/tools
./gen_OPALXrevision # Note that this step is (now) optional
```

### Setting up cmake

Phase-space output requires IPPL with standalone H5Part writing, reading and
rewind support. Until these extensions reach upstream master, use the local
`codex/standalone-h5part` checkout. From the OPALX repository root, run

```bash
cmake -S . -B build_openmp -DPLATFORMS=OPENMP -DOPALX_ENABLE_UNIT_TESTS=ON \
    -DFETCHCONTENT_SOURCE_DIR_IPPL="$HOME/git/ippl-io"
```

Use the same source override for other build configurations. IPPL supplies
parallel HDF5 1.14.6 and H5hut for the bundled build. All HDF5 consumers
share these libraries.


For single-configuration generators, use `-DCMAKE_BUILD_TYPE=Debug` (or
`Release`, `RelWithDebInfo`, `MinSizeRel`). When no build type is specified, OPALX
defaults to `RelWithDebInfo`. An existing cached value is preserved until changed
with `-DCMAKE_BUILD_TYPE=<type>`; setting `-DCMAKE_BUILD_TYPE=` restores the default.
The former `BUILD_TYPE` option has been removed; use `CMAKE_BUILD_TYPE` instead.
Multi-configuration generators select the configuration at build time with
`cmake --build <dir> --config Debug`; OPALX does not force a single build type for them.

#### cmake command for CPU build

Building OPALX without multi-threading (only MPI):
```bash
mkdir build_serial && cd build_serial
cmake .. \
    -DCMAKE_BUILD_TYPE=Debug \
    -DPLATFORMS=SERIAL
```

and for multi-threading with OpenMP:

```bash
mkdir build_openmp && cd build_openmp
cmake .. \
    -DCMAKE_BUILD_TYPE=Debug \
    -DPLATFORMS=OPENMP
```

In order to enable the compilation of unit tests, set `-DOPALX_ENABLE_UNIT_TESTS=ON` in the cmake command. The resulting executables will appear in `unit_tests` directory.


#### cmake command for GPU build
```bash
mkdir build_cuda && cd build_cuda
```

For example, for A100 with Amper80 Architecture (Gwendolen), and the debug mode, the cmake should be something like:

```bash
cmake .. \
    -DCMAKE_BUILD_TYPE=Debug \
    -DPLATFORMS=CUDA \
    -DARCH=AMPERE80
```

For the release mode, use `Release` instead of `Debug` as the argument for `-DCMAKE_BUILD_TYPE`. For other GPUs use the correct flag for their corresponding architecture. For example, for P100 or GTX 1080 with Pascal61 architecture on Merlin login node, use `-DARCH=PASCAL61` instead of `-DARCH=AMPERE80`.

#### Notes:

- Use -DCMAKE_BUILD_TYPE=Release for optimized builds.
- ARCH is required for CUDA builds so OPALX can configure Kokkos properly.
- Distributed GPU space-charge solves require GPU-aware MPI. FFT communication and field
  mirroring pass device buffers directly to MPI; field mirroring has no host-staging fallback.
- All IPPL/Kokkos flags (FFT, solvers, tests, ALPINE, `Kokkos_ARCH_*`, etc.) are now set automatically.

#### Further Options
| Flag | Default | Description |
|------|---------|-------------|
| `OPALX_EMBED_BUILD_METADATA` | OFF | Embeds user, machine, and date metadata into `BuildInfo.h`; leave OFF to reduce rebuild churn. |
| `OPALX_USE_INSTALLED_HDF5` | OFF | Uses an existing HDF5 installation. |
| `OPALX_USE_INSTALLED_H5HUT` | OFF | Uses an existing H5hut installation. |
| `OPALX_USE_INSTALLED_GTEST` | OFF |  Disables the use of system-built GoogleTest dependency. |
| `OPALX_ENABLE_UNIT_TESTS` | OFF | Disables building unit tests using GoogleTest. |
| `OPALX_ENABLE_EXAMPLES` | OFF | Disables building the Example module. |
| `OPALX_ENABLE_COVERAGE` | OFF | Disables code coverage instrumentation. |
| `OPALX_ENABLE_HIP_PROFILER` | OFF | Enables the HIP Systems Profiler on HIP builds and adds the corresponding compile definition. |
| `OPALX_ENABLE_NSYS_PROFILER` | OFF | Disables Nvidia Nsight Systems Profiler; requires CUDA platform and adds compile definition -DOPALX_ENABLE_NSYS_PROFILER. |
| `OPALX_ENABLE_SANITIZER` | OFF | Disables sanitizer tools (e.g., AddressSanitizer). |
| `OPALX_USE_ALTERNATIVE_VARIANT` | OFF | Disables modified variant implementation; required for CUDA 12.2 + GCC 12.3.0 compatibility. |
| `OPALX_USE_STANDARD_FOLDERS` | OFF | Places generated binaries and libraries under the build tree `bin/` and `lib/` folders. |
| `OPALX_ENABLE_SCRIPTS` | OFF | Disables generation of job script templates for benchmarks/tests. |
| `OPALX_FIELD_DEBUG` | OFF | Disables FieldSolver field-dump debug code; emits field dumps during simulation when enabled. |
| `OPALX_USE_KOKKOS_MATH_CONSTANTS` | ON | Sources `Physics.h` mathematical constants such as `pi`, `e`, and `log10e` from `Kokkos::numbers`; turn OFF to use literal fallback values. |

For an existing parallel H5hut installation, enable both installed dependency
options and use the HDF5 and MPI installations that H5hut was built against.
Add the dependency prefixes to `CMAKE_PREFIX_PATH`. For an H5hut installation
without a CMake package, set `H5hut_ROOT` to its installation prefix. Set `H5hut_DIR` to the directory
containing `H5hutConfig.cmake` if CMake cannot find the package in its prefix.

IPPL options such as `IPPL_ENABLE_TESTS` and `IPPL_ENABLE_ALPINE` are not OPALX
options: given on the command line or by a preset, they reach the IPPL build
unchanged, and otherwise IPPL's defaults apply (both OFF). OPALX itself always sets
`IPPL_ENABLE_FFT`, `IPPL_ENABLE_SOLVERS` and `IPPL_ENABLE_H5HUT` to ON and `IPPL_PLATFORMS` to
`OPALX_PLATFORMS`.

Dependency version/ref options:

| Flag | Default | Description |
|------|---------|-------------|
| `IPPL_GIT_TAG` | `master` | IPPL branch, tag, commit, or release version to fetch. Numeric release shorthand such as `3.6.0` is resolved to `IPPL-3.6.0`. |
| `Kokkos_VERSION` | `5.2.0` | Kokkos version requested by IPPL. A plain version asks CMake to use an installed Kokkos of that version or newer; use `git.<tag>`, `git.<branch>`, or `git.<sha>` to request a source checkout ref. |
| `Heffte_VERSION` | `2.4.0` | Heffte version requested by IPPL when FFT support is enabled. A plain version asks CMake to use an installed Heffte of that version or newer; use `git.<tag>`, `git.<branch>`, or `git.<sha>` to request a source checkout ref. |

Enable flags with `-D<FLAG>=ON` during CMake configuration.

### Compilation

Finally, compile OPALX with 
```bash
make
```
using single thread, and
```bash
make -j 4
```
using `4` threads for example.


## Job scripts
To execute opalx on merlin's gpus (compile for PASCAL61), the job script should looks like
```bash
#!/bin/bash
#SBATCH --error=merlin.error
#SBATCH --output=merlin.out
#SBATCH --time=00:10:00
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cluster=gmerlin6
#SBATCH --partition=gpu-short
#SBATCH --account=merlin
##SBATCH --exclusive
#SBATCH --gpus=2
#SBATCH --nodelist=merlin-g-001

##unlink core
ulimit -c unlimited

srun ./opalx DriftTest-1.in  --info 10 --kokkos-map-device-id-by=mpi_rank
```

and for Gwendolen (compile for AMPERE80)
```bash
#!/bin/bash
#SBATCH --error=gwendolen.error
#SBATCH --output=gwendolen.out
#SBATCH --time=00:02:00
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --clusters=gmerlin6
#SBATCH --partition=gwendolen # Mandatory, as gwendolen is not the default partition
#SBATCH --account=gwendolen   # Mandatory, as gwendolen is not the default account
##SBATCH --exclusive
#SBATCH --gpus=2

##unlink core
ulimit -c unlimited

srun ./opalx DriftTest-1.in  --info 10 --kokkos-map-device-id-by=mpi_rank
```

The documentation has been moved to the [OPAL Landing Page](https://amas.pages.psi.ch/opal/).

## TPS map library

`src/tps` provides C++20 Taylor-series algebra, context-bearing polynomial maps,
and immutable prepared maps for device evaluation. Include `<tps/tps.hpp>`;
`OPALX::opalx` links `TPS::tps` publicly. The library reuses IPPL's Kokkos backend
and uses Kokkos Kernels for dense linear algebra. OPALX uses first-order TPS for
ordered segment-map composition and the COF linearization passed to eigenanalysis.
The runtime beamline owns a complete immutable TPS pass, including ownerless
field-tail segments; element attachments share segment handles with separate
local ordinals. Reporting matrices are derived Jacobians. Finite-difference ray
construction and Richardson refinement retain their existing algorithms. The 6D
input solve and diagnostics use TPS/Kokkos host kernels with the existing pivot
and condition policies.
COF retains its existing Newton QR, LAPACK spectrum and full-tune winding policies.

Host map construction, composition and analysis are serialized per MPI rank.
Retained snapshots survive recalculation, but polynomial use ends at explicit
`releaseTransferMapStorage()` or Kokkos finalization. Call the release function
before IPPL finalization; a Kokkos hook also revokes payloads in retained handles.
Prepared maps can be evaluated in parallel with separate workspace per particle.
Coordinate/reference conversion, tracking orchestration, apertures and space-charge
splitting remain OPALX integration tasks. Design reports and mathematical documentation
are archived separately in `opalx-documents/prs/693/tps-docs`.
Host algebra failures use OPALX's `OpalException` hierarchy: `CLRangeError` for
indices/orders, `LogicalError` for incompatible dimensions/preconditions, and the
existing divide/domain/format categories. `SingularMatrixError` derives from
`ArithmeticError` and identifies singular or rejected-pivot LU factorizations.
Catch `OpalException` explicitly; it does not derive from `std::exception`.
Map/context validation retains standard exceptions and device evaluation returns
status values. `TPS::tps` links the shared `opalx_exceptions` implementation.
The repository license is provided in root `LICENSE`.
The historical baseline remains in the standalone test bed; it is not built here.

With `OPALX_ENABLE_UNIT_TESTS=ON`, run `ctest --test-dir <build> -L tps
--output-on-failure`. This includes standalone numerical regressions, independent
header compilation, and OPALX/IPPL integration on one and two MPI ranks.
Configure `OPALX_BUILD_DOCS=ON` and build `tps_docs` or `opalx_docs` for HTML
references under `<build>/docs/tps/html` and `<build>/docs/html`, respectively.
