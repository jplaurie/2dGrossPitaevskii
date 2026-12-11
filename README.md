# 2D Gross–Pitaevskii pseudo-spectral solver

A C++20 solver for a complex Gross–Pitaevskii field on a doubly periodic
domain. A shared numerical model is available through OpenMP, hybrid
MPI/OpenMP, and CUDA backends.

Current release: `v0.6.0` (2026-11-30).
Release notes are recorded in [CHANGELOG.md](CHANGELOG.md).

Five executables share one model, parameter format, set of time integrators,
and output format:

| Executable | Backend | Use case |
| --- | --- | --- |
| `gross_pitaevskii_cpu_serial` | Serial FFTW | Single-core reference and benchmarking |
| `gross_pitaevskii_cpu` | FFTW, with optional OpenMP | Shared-memory runs |
| `gross_pitaevskii_mpi` | FFTW-MPI, with optional OpenMP | Distributed-memory runs |
| `gross_pitaevskii_cuda` | FP64 CUDA and cuFFT | Full-double NVIDIA GPU runs |
| `gross_pitaevskii_cuda_mixed` | FP64 state/integration, FP32 FFT path | Faster NVIDIA GPU runs when mixed precision is acceptable |

When HDF5 is available, `gp2d_hdf5_export` converts field snapshots back to
solver text fields or directly plottable gnuplot tables.

The solver provides dealiased pseudo-spectral nonlinear evaluation, four
fixed-step exponential or integrating-factor schemes, reproducible stochastic
forcing, atomic checkpoints, automatic restart, and cross-backend regression
tests.

Online spectrum/flux averages can sample independently of field output and
persist across restarts. Optional vortex diagnostics include persistent
trajectories, periodic unwrapping, and finite-difference velocities.

## Equation, forcing, and dissipation

The solver evolves a complex field $\psi(\boldsymbol{x},t)$ on the doubly
periodic domain $L_x=2\pi A_r$, $L_y=2\pi$, where $A_r$ is
`aspectRatio`. Before the spectral truncation described below, its
Fourier-space equation is

```math
\partial_t\widehat{\psi}_{\boldsymbol{k}}
=\frac{
  \left(-c\lvert\boldsymbol{k}\rvert^2+\mu\right)
  \widehat{\psi}_{\boldsymbol{k}}
  +g\,\widehat{|\psi|^2\psi}_{\boldsymbol{k}}
}{i-\Gamma_{\boldsymbol{k}}}
-D_{\boldsymbol{k}}\widehat{\psi}_{\boldsymbol{k}}
+F_{\boldsymbol{k}}(t).
```

With Ginzburg–Landau damping, spectral damping, and forcing disabled, this is
the standard Gross–Pitaevskii/nonlinear Schrödinger equation

```math
i\,\partial_t\psi
=c\,\Delta\psi+g|\psi|^2\psi+\mu\psi.
```

The corresponding conserved wave action and Hamiltonian are

```math
\mathcal{N}=\int_\Omega\lvert\psi\rvert^2\,d^2x,
\qquad
H=\int_\Omega\left[-c\lvert\nabla\psi\rvert^2
+\mu\lvert\psi\rvert^2+\frac{g}{2}\lvert\psi\rvert^4\right]d^2x.
```

The optional Ginzburg–Landau factor is

```math
\Gamma_{\boldsymbol{k}}
=\Gamma\,\mathbf{1}_{\{\lvert\boldsymbol{k}\rvert>k_\Gamma\}},
```

where $\Gamma$ and $k_\Gamma$ are `ginzburgLandauDamping` and
`ginzburgLandauCutoff`. The separately applied spectral damping rate is

```math
D_{\boldsymbol{k}}
=\nu\lvert\boldsymbol{k}\rvert^{2p}\,C_\nu(\boldsymbol{k})
+\alpha\lvert\boldsymbol{k}\rvert^{2q}\,C_\alpha(\boldsymbol{k}),
```

where $(\nu,p)$ are `hyperviscosity` and `hyperviscosityOrder`, while
$(\alpha,q)$ are `hypoviscosity` and `hypoviscosityOrder`. By default the
cutoff factors $C_\nu=C_\alpha=1$. If the corresponding cutoff flag is
enabled,

```math
C_\nu=\mathbf{1}_{\{\lvert\boldsymbol{k}\rvert>k_\nu\}},
\qquad
C_\alpha=\mathbf{1}_{\{\lvert\boldsymbol{k}\rvert<k_\alpha\}},
```

with `hyperviscosityCutoff` $=k_\nu$ and `hypoviscosityCutoff`
$=k_\alpha$. For a negative $q$, the singular zero mode is explicitly
suppressed.

### Forcing profiles

For every stochastic profile the forcing term means

```math
d\widehat{\psi}_{\boldsymbol{k}}\big\rvert_{\mathrm{force}}
=f(\lvert\boldsymbol{k}\rvert)\,dW_{\boldsymbol{k}},
\qquad
\mathbb{E}[dW_{\boldsymbol{k}}]=0,
\qquad
\mathbb{E}[dW_{\boldsymbol{k}}dW_{\boldsymbol{k}'}^*]
=\delta_{\boldsymbol{k}\boldsymbol{k}'}\,dt,
```

with independent circular complex Wiener processes. The selectable envelopes
are

```math
\begin{aligned}
f_{\mathrm{annulus}}(k)
  &=A\,\mathbf{1}_{\{\lvert k-k_f\rvert<\Delta k\}},\\
f_{\mathrm{gaussian}}(k)
  &=A\exp\!\left[-\frac12\left(\frac{k-k_f}{\sigma_f}\right)^2\right],\\
f_{\mathrm{exponential}}(k)
  &=A\left(\frac{k}{k_f}\right)^s
    \exp\!\left[-\left(\frac{k}{k_f}\right)^s\right],\\
f_{\mathrm{logNormal}}(k)
  &=A\exp\!\left[-\frac12
    \left(\frac{\log(k/k_f)}{\sigma_{\log}}\right)^2\right].
\end{aligned}
```

The parameters $A,k_f,\Delta k=\sigma_f,s,\sigma_{\log}$ are
`forcingAmplitude`, `forcingWavenumber`, `forcingWidth`,
`forcingShapeOrder`, and `forcingLogWidth`. A positive
`targetWaveActionInjectionRate` rescales the stochastic amplitudes; when it is
positive, the common positive `forcingAmplitude` cancels during normalization.
`singleMode` is instead deterministic: it applies amplitude $A$ at the four
Fourier-index pairs $(m_x,m_y)=(\pm m,\pm m)$, with
$m=\texttt{forcingWavenumber}$.

### Parameter-symbol map and discretization

| Symbol | Parameter key | Meaning |
| --- | --- | --- |
| $N_x,N_y$ | `nx`, `ny` | Physical-grid dimensions |
| $A_r$ | `aspectRatio` | Domain aspect ratio $L_x/L_y$ |
| $\Delta t$ | `timeStep` | Fixed timestep |
| $c,g,\mu$ | `dispersionCoefficient`, `nonlinearityCoefficient`, `chemicalPotential` | Conservative equation coefficients |
| $\Gamma,k_\Gamma$ | `ginzburgLandauDamping`, `ginzburgLandauCutoff` | Ginzburg–Landau damping and onset |
| $\nu,p,k_\nu$ | `hyperviscosity`, `hyperviscosityOrder`, `hyperviscosityCutoff` | Small-scale damping |
| $\alpha,q,k_\alpha$ | `hypoviscosity`, `hypoviscosityOrder`, `hypoviscosityCutoff` | Large-scale damping |

The cubic term uses a two-pass 3/2-rule treatment:
`psi` is embedded on the padded grid, `rho = |psi|^2` is transformed and
filtered, and that filtered density is multiplied by `psi` before the final
transform. Thus the discrete nonlinearity is `P_psi[P_rho[|psi|^2] psi]`.
The density projector retains `|kx_index| < nx/2` and `|ky_index| < ny/2`;
both Nyquist planes are excluded so the filtered density remains real.
The wavefunction retains its full, half-open Fourier band. Each quadratic
product is dealiased. The conservative spatial discretization preserves wave
action, momentum, and the Hamiltonian with quartic term
`(g/2) * integral |P_rho[|psi|^2]|^2`; time integration introduces numerical
conservation error. This is the density-projected truncated GP formulation,
which differs at finite resolution from projecting the full cubic only once.
See [Krstulovic and Brachet, Eq. 18](https://doi.org/10.1103/PhysRevE.83.066311)
for the density-projected formulation and its conservation properties.

Fixed-step integrators are ETDRK2 (`etd2`), ETDRK3 (`etd3`), ETDRK4-B
(`etd4`), and second-order integrating-factor Runge–Kutta (`rk2`). The full
linear operator is integrated analytically. Stochastic forcing uses the exact
linear covariance over one step, and its generator state is checkpointed.
Each step draws one shared generator key; Gaussian increments are indexed by
that key and the global Fourier mode, so MPI ranks generate only local modes
while preserving the same noise across backends and rank counts.

Version 0.6.0 uses `projected_density_v1` and
`exact_linear_covariance_indexed_modes_v2`, recorded in resolved parameters and
run segments. These change the nonlinear model and seeded trajectories relative
to v0.5.0's filtered `psi^2` and sequential Gaussian sampling. Existing
checkpoints can resume, but continue with the current model and noise algorithm.
Use new run directories when comparing the two implementations.

## Requirements

The CPU build requires CMake 3.20+, a C++20 compiler, and FFTW3 development
headers and libraries. OpenMP and FFTW's threads library are optional. The
hybrid executable also needs MPI and FFTW-MPI. The CUDA executables need the
NVIDIA CUDA Toolkit and cuFFT, plus an NVIDIA GPU at run time. Python 3 enables
the end-to-end regression tests. HDF5 is optional and enables compressed field
snapshots, HDF5 initial conditions, and the `gp2d_hdf5_export` utility.

For example, the required packages can be installed on Arch Linux with:

```bash
sudo pacman -S cmake gcc fftw hdf5 openmpi fftw-openmpi cuda python
```

## Build and test

Start with a portable CPU build:

```bash
cmake -S . -B build/cpu -DCMAKE_BUILD_TYPE=Release \
  -DGP2D_MPI=OFF -DGP2D_CUDA=OFF
cmake --build build/cpu -j
ctest --test-dir build/cpu --output-on-failure
```

To build every backend supported by the local toolchain and enable the MPI and
CUDA regression tests:

```bash
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release \
  -DGP2D_BACKEND_TESTS=ON
cmake --build build/release -j
ctest --test-dir build/release --output-on-failure
```

CMake omits MPI if MPI or FFTW-MPI is unavailable and omits the CUDA executables if no CUDA
compiler is found. GitHub Actions validates CPU-only and MPI builds, including
the new sampling, restart, tracking, and notebook checks. CUDA validation runs
locally when `GP2D_BACKEND_TESTS=ON` and GPU runtime access is available.
Useful options are:

```text
-DGP2D_OPENMP=OFF
-DGP2D_MPI=OFF
-DGP2D_CUDA=OFF
-DGP2D_HDF5=OFF
-DGP2D_CUDA_ARCHITECTURES=<CUDA architecture>
-DGP2D_BACKEND_TESTS=ON
```

Backend tests are opt-in because they require a working MPI launcher and, for
CUDA, a visible GPU. Convenience targets are `make cpu`, `make mpi`, `make cpu-serial`,
`make cuda`, `make cuda-mixed`, `make benchmark-backends`, and `make test`; set `BUILD_DIR`
if desired.

For a local GPU with CMake 3.24 or newer, use `native` with the GPU visible.
For a build shared across machines, supply a quoted list of compute capabilities
supported by your CUDA Toolkit. Explicit targets also work on build hosts without
a GPU. The setting applies to both precisions and their benchmarks.

```bash
make cuda cuda-mixed BUILD_DIR=build/cuda-native CUDA_ARCHITECTURES=native
make cuda cuda-mixed BUILD_DIR=build/cuda-portable 'CUDA_ARCHITECTURES=86;120'
```

With direct CMake, pass `'-DGP2D_CUDA_ARCHITECTURES=86;120'` at configure time.
A fresh build with no override uses CMake's CUDA architecture setting. An existing
build directory retains its configured selection.

## Performance benchmark

The benchmark measures complete ETD4-B timesteps on square grids. Each timestep evaluates
the cubic term four times, with four complex FFTs per evaluation on a 3/2-padded grid.
The December 2026 run used a Release build on an AMD Ryzen 9 9900X (12 physical cores,
24 logical CPUs) and one NVIDIA GeForce RTX 5070. Each point is the median of five trials,
with bars spanning the observed minimum and maximum. Speedups use the serial CPU median
for the same grid.

![Timestep time and speedup for serial CPU, 12-thread OpenMP, 12-rank MPI, and both CUDA precisions](benchmarks/backend_scaling.svg)

| Grid | CPU serial | OpenMP, 12 threads | MPI, 12 ranks | CUDA FP64 | CUDA mixed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 × 64 | 0.4938 ms | 0.573 ms | 0.3804 ms | 0.2927 ms | 0.0987 ms |
| 128 × 128 | 4.86 ms | 6.657 ms | 1.432 ms | 0.4986 ms | 0.1224 ms |
| 256 × 256 | 39.5 ms | 36.51 ms | 4.403 ms | 0.9055 ms | 0.2072 ms |
| 512 × 512 | 253.5 ms | 130.6 ms | 23.96 ms | 4.481 ms | 0.6678 ms |
| 1,024 × 1,024 | 1.955 s | 334.9 ms | 180.8 ms | 21.37 ms | 2.935 ms |
| 2,048 × 2,048 | 4.535 s | 801.3 ms | 982.4 ms | 95.77 ms | 20.99 ms |

At 2,048 × 2,048, mixed CUDA took 20.99 ms per step, a speedup of 216× over serial CPU,
28.2× over the fastest CPU configuration (24 OpenMP threads), and 4.56× over FP64 CUDA.

![CPU speedup by worker count for all six grids](benchmarks/worker_scaling.svg)

The CPU sweep used 1, 2, 4, 6, 8, 12, and 24 OpenMP threads or single-threaded MPI ranks.
The 24-worker points use both SMT hardware threads per core. The open markers show
two hybrid MPI/OpenMP layouts that each use 12 workers. The runner restricts each process
or MPI rank to its assigned CPUs while letting both OpenMP and FFTW's pthread workers use
the full assigned mask.

MPI had the lowest CPU median through 1,024 × 1,024. The fastest MPI rank count rose from
4 at 64 × 64 to 6 at 128 × 128 and 8 at 256 × 256. At 512 × 512, 24 ranks had a slightly
lower median than 12 ranks, with a wider range of 23.1–42.5 ms versus 23.8–24.9 ms.
At 2,048 × 2,048, OpenMP led the CPU results. Its 24-thread median was 592.7 ms per step
(7.65× over serial), and the fastest MPI median was 838.9 ms with 24 ranks.

Trials ran sequentially in shuffled configuration order within each grid. CPU and GPU activity
was sampled about every two seconds with the desktop session active. Across 929 samples, no other
GPU compute processes were observed. Peak sampled background CPU use was about 40% of one logical
CPU.

Timing starts after runtime startup, FFT planning, allocation, coefficient/state upload, and
warm-up. Each trial targets 0.75 seconds of timed work, with a minimum of three steps through
1,024 × 1,024 and one at 2,048 × 2,048. Timing includes synchronization and excludes diagnostics,
file output, and final GPU download. Raw trials, build and activity metadata, and reproduction
commands are in [benchmarks/](benchmarks/).

The mixed backend retains the spectral state, ETD stages and coefficients, forcing, stochastic
increments, and extracted nonlinear result in FP64. Only the padded FFT fields and pointwise cubic
products use FP32. It supports the same rectangular geometries, integrators, forcing profiles,
damping, output, and restart path as full CUDA. Across those configurations plus a 64-step
rectangular ETD4 case, the largest observed relative difference from the CPU FP64 reference was
4.68e-10. Long chaotic trajectories should not be expected to remain identical to full FP64; use
`gross_pitaevskii_cuda` when full-double nonlinear evaluation is required.

## Quick start

[`examples/quickstart.params`](examples/quickstart.params) is a small,
repeatable forced run:

```bash
./build/cpu/gross_pitaevskii_cpu examples/quickstart.params
```

It writes snapshots and checkpoints under `data/quickstart/` and CSV
diagnostics under `output/quickstart/`. Remove those directories or change the
paths before starting a fresh run.

All executables accept an optional parameter-file path and otherwise read
`params.txt`:

```bash
./build/release/gross_pitaevskii_cpu run.params

mpirun -n 2 ./build/release/gross_pitaevskii_mpi run.params

./build/release/gross_pitaevskii_cuda run.params

./build/release/gross_pitaevskii_cuda_mixed run.params
```

`threadCount` selects OpenMP and threaded-FFTW threads per process; zero uses
the OpenMP runtime default, including `OMP_NUM_THREADS` when it is set. For
MPI, plan for `ranks * threadCount` CPU cores. Spectral state and ETD stage
fields remain slab-distributed; full fields are gathered to rank zero only at
output frames. Only rank zero writes files.
CUDA keeps time-integration stages and nonlinear FFTs on the device; host
transfers occur for output. Stochastic increments retain the shared host RNG
sequence but upload only forced-mode values before being scattered on the
device. Set `GP2D_CUDA_PROFILE=1` to report average GPU step and noise
preparation times. `GP2D_CUDA_FULL_NOISE=1` restores the full-field transfer
for performance comparisons. Set `cudaGraphEnabled true` to capture and replay
the fixed GPU timestep as a CUDA graph. This is most useful for long production
runs, where its one-time setup cost is amortized over many steps. Large FFTs may
limit the speedup, so compare elapsed time between representative output frames;
leave it disabled when inspecting individual kernel launches.

## Parameter files

Each nonempty line is `key value` or `key = value`; `#` begins a comment. Keys
are case-sensitive, and invalid keys, values, or extra fields stop the run.

| Key | Purpose |
| --- | --- |
| `nx`, `ny` | Even physical-grid dimensions, each at least four |
| `aspectRatio` | Positive `Lx/(2*pi)` |
| `timeStep`, `numberOfSteps` | Fixed step and additional steps this invocation |
| `outputIntervalSteps` | Save cadence; the final step is always saved |
| `diagnosticSampleIntervalSteps` | Independent spectrum/flux sample cadence; `0` samples at output frames |
| `integrator` | `etd2`, `etd3`, `etd4`, or `rk2` |
| `dispersionCoefficient` | `c` in the equation |
| `nonlinearityCoefficient` | Cubic coefficient `g` |
| `chemicalPotential` | Linear coefficient `mu` |
| `hyperviscosity`, `hyperviscosityOrder` | `nu` and positive-scale spectral power `p` |
| `hyperviscosityCutoffEnabled`, `hyperviscosityCutoff` | Apply hyperviscosity only above the cutoff |
| `hypoviscosity`, `hypoviscosityOrder` | `alpha` and spectral power `q` (negative is allowed) |
| `hypoviscosityCutoffEnabled`, `hypoviscosityCutoff` | Apply hypoviscosity only below the cutoff |
| `ginzburgLandauDamping`, `ginzburgLandauCutoff` | `Gamma_k` strength and lower wavenumber threshold |
| `forcingEnabled` | Enable or disable forcing |
| `forcingProfile` | `annulus`, `gaussian`, `exponential`, `logNormal`, or `singleMode` |
| `forcingWavenumber` | Profile center; an integer Fourier-mode index for `singleMode` |
| `forcingWidth` | Annulus half-width or Gaussian standard deviation |
| `forcingAmplitude` | Spectral forcing amplitude |
| `forcingShapeOrder` | Exponent for `exponential` forcing |
| `forcingLogWidth` | Log-space sigma for `logNormal` forcing |
| `targetWaveActionInjectionRate` | Normalize stochastic forcing when positive |
| `randomSeed` | Reproducible 64-bit seed; zero chooses and records a time-based seed |
| `writeModeDiagnostics` | Write selected complex Fourier modes |
| `writeVortexDiagnostics` | Write winding counts, sub-cell positions, and persistent vortex tracks |
| `vortexTrackingMaxDisplacement` | Maximum physical displacement per detection frame; `0` chooses a grid-based default |
| `fieldOutputFormat` | Physical snapshots: `text`, `hdf5`, or `both` |
| `hdf5CompressionLevel` | Deflate level from 0 (off) through 9 |
| `fftwPlanning` | FFTW planner: `estimate`, `measure`, or `patient` |
| `fftwWisdomFile` | Optional FFTW wisdom file to import and update |
| `cudaGraphEnabled` | Capture/replay the CUDA timestep (CUDA backends only) |
| `threadCount` | Host threads per process; zero uses the runtime default |
| `overwriteOutput` | Permit frame replacement; it does not disable restart detection |
| `initialConditionFile` | Optional physical complex field |
| `dataDirectory`, `outputDirectory` | State and diagnostic locations |

Booleans accept `true`/`false` or `1`/`0`. `singleMode` is deterministic at
the four modes with `|kx index| = |ky index| = forcingWavenumber`; the other
profiles use circular complex Gaussian, white-in-time forcing.
Forcing-specific numeric constraints are checked only when `forcingEnabled` is
true; disabled forcing parameters are parsed but otherwise ignored.
`measure` and `patient` spend more time planning but can improve repeated FFT
performance; `fftwWisdomFile` persists those plans and MPI broadcasts/gathers
wisdom across ranks.
For negative `hypoviscosityOrder`, the hypoviscous multiplier is singular at
`k=0`. The mean mode is therefore explicitly set to zero on initialization,
including restart, and at every integration stage.

An initial-condition file may be either an HDF5 snapshot or contain `2*nx*ny`
whitespace-delimited numbers ordered as row-major `real imag` pairs. Both
`wavefunction_NNNNNNNN.dat` and `.h5` snapshots can be used directly as an
initial condition. Relative paths are resolved from the directory in which the
executable is launched.

## Output and restart

Fresh runs save frame zero, then the requested cadence and final step.

| Location | Contents |
| --- | --- |
| `dataDirectory/wavefunction_NNNNNNNN.dat` | Physical `real imag` pairs (`ny` by `2*nx`) |
| `dataDirectory/wavefunction_NNNNNNNN.h5` | Optional physical `[ny,nx,2]` double dataset and metadata |
| `dataDirectory/checkpoint_NNNNNNNN.bin` | Normalized complex spectral state |
| `dataDirectory/restart_state.txt` | Latest time, frame, grid identity, RNG, sample sums, step counter, and active vortex tracks |
| `outputDirectory/diagnostics.csv` | Hamiltonian components, wave action, and damping rates |
| `outputDirectory/vortices.csv` | Optional positive/negative phase-winding counts |
| `outputDirectory/vortex_positions.csv` | Optional charge and sub-cell position of every detected vortex |
| `outputDirectory/vortex_tracks.csv` | Optional persistent IDs, wrapped/unwrapped positions, velocities, and observed ages |
| `outputDirectory/vortex_events.csv` | Optional new/lost track records |
| `outputDirectory/spectra.csv` | Wave-action and quadratic-energy shell spectra |
| `outputDirectory/fluxes.csv` | Wave-action and full Hamiltonian-energy fluxes |
| `outputDirectory/averages.csv` | Cumulative sample means of spectra and fluxes, with sample counts |
| `outputDirectory/modes.csv` | Optional selected complex Fourier modes |
| `outputDirectory/forcing_*.csv` | Forcing summary and spectrum |
| `outputDirectory/segments/` | Per-invocation resolved parameters and forcing records |

HDF5 snapshots are written atomically as one file per output frame. The
`/wavefunction` dataset stores real and imaginary components in its last
dimension; grid dimensions, physical lengths, time, and frame are attributes.
For production runs, `fieldOutputFormat hdf5` avoids the larger text snapshots;
`both` is convenient while checking an analysis workflow.

Convert an HDF5 frame back to a solver-compatible field or to a table that
gnuplot can read directly:

```bash
./build/release/gp2d_hdf5_export wavefunction_00000010.h5 frame.dat
./build/release/gp2d_hdf5_export wavefunction_00000010.h5 frame.gnuplot \
  --format gnuplot
gnuplot -e "plot 'frame.gnuplot' using 1:2:5 with image"
```

The gnuplot table columns are `x y real imag density phase`. Existing CSV
columns remain available and can still be plotted directly.

### Diagnostic sampling and cumulative averages

`diagnosticSampleIntervalSteps` separates online spectrum/flux averaging from
field output. Its default, `0`, keeps the previous behavior of sampling at
each output frame, including a final partial interval. A positive value samples
only at multiples of the cumulative completed-step counter, which is saved
across restarts. For example:

```text
outputIntervalSteps 1000
diagnosticSampleIntervalSteps 10
```

This takes 100 samples between field files. Sampling-only events do not append
CSV rows, save wavefunctions, or run vortex detection. Instantaneous diagnostics
are still evaluated and written at every output frame; coincident sampling and
output reuse one evaluation. A final step outside the sampling schedule does
not add an extra sample when the interval is positive.

`averages.csv` is written at output frames. Its `sample_count` and four
`sample_mean_*` columns include all scheduled samples since the current
averaging epoch began. Sums and counts are committed with the spectral state,
so they survive restarts and interrupted output recovery. These are arithmetic
sample means, rather than time-weighted means; changing the timestep, sampling
interval, or physical coefficients does not reset the history. Use a new run
directory for an independent averaging epoch. The existing `segment_mean_*`
columns in `spectra.csv` and `fluxes.csv` use the same sampling schedule but
reset at each invocation. Before the first scheduled sample, mean fields are
empty and `sample_count` is zero.

Version-one restart metadata remains readable. Because it has no saved sample
sums or step counter, its first continuation starts a new averaging and tracking
epoch and reports this on stdout. Older saved frames can still be averaged with
[`scripts/time_average.ipynb`](scripts/time_average.ipynb).
New restart metadata uses version two and requires this or a newer solver to
continue the run.

### Vortex positions and tracking

Vortex positions are obtained from phase winding around each periodic grid
plaquette, followed by a bilinear solve for the zero of the complex field
inside that plaquette. `core_residual` records the magnitude left at the
estimated zero and is useful for filtering poorly resolved cores. The
`index` is local to one frame; persistent identities are recorded separately in
`vortex_tracks.csv` when `writeVortexDiagnostics true` is enabled.
The first six columns use the existing PointVortex trajectory schema
(`time,frame,index,x,y,circulation`), so `vortex_positions.csv` can be passed
directly to the vortex-imprint tooling with `--frame`.

Tracking uses a deterministic global one-to-one assignment separately for each
circulation sign. It first maximizes the number of matches within the permitted
minimum-image displacement, then minimizes their total squared distance.
`vortexTrackingMaxDisplacement` is a physical distance between consecutive
output frames. Its default `0` chooses four times the larger grid spacing,
capped at 49% of the shorter domain length; an explicit value must be smaller
than half that length. Save frames frequently enough to resolve the motion and
keep this gate smaller than typical same-sign separations. Dense same-sign
groups and large displacements can make identity assignments ambiguous. The
assignment has cubic worst-case runtime in the number of vortices of one sign;
tracking remains optional through `writeVortexDiagnostics`.

`track_id` is retained through restarts and never reused within a tracking epoch.
Unwrapped positions accumulate shortest periodic displacements, and velocities
are finite differences over the actual time between detection frames. New
tracks have empty velocity fields. `age` measures time since first detection,
rather than physical time since creation. `vortex_events.csv` labels unmatched
detections `new` and missing tracks `lost`; a loss alone does not establish an
annihilation. Lost-event coordinates give the last detected position and their
age is measured at the first missing frame. Disabling and re-enabling vortex
diagnostics starts new identities after the gap, while retaining the ID counter.

Here `quadratic_energy` means the kinetic-plus-chemical-potential part,
`area * sum_k (-c*|k|^2 + mu)*|psi_k|^2`. The diagnostics keep its kinetic
and potential components in separate columns; total energy additionally
includes the quartic nonlinear contribution. For consistency with the
two-pass de-aliased cubic term, quartic energy is evaluated from the retained
spectrum of the filtered density `|psi|^2`. The energy flux includes both the
quadratic and quartic transfers and uses the legacy low-wavenumber cumulative convention. The
`total_energy_dissipation_hypo` and
`total_energy_dissipation_hyper` columns include each operator's effect on
both the quadratic and quartic Hamiltonian energy; the similarly named
`quadratic_energy_*` columns retain the quadratic-only values. The
`expected_full_energy_injection` column is the instantaneous expected forcing
rate for the full Hamiltonian, including the state-dependent quartic Ito
contribution for stochastic forcing.

When `restart_state.txt` exists, the solver resumes automatically.
`numberOfSteps` means additional steps, CSV files append, and frame numbering
continues. Matching `nx`, `ny`, and `aspectRatio` are required; physical
parameters may change between invocations. The original initial-condition file
is not needed to resume a checkpoint. Output frames are journaled and
committed atomically, so a partially written frame is rolled back on restart.
Launch the replacement executable from the same working directory, or change
`dataDirectory` and `outputDirectory` to absolute paths, so relative paths still
refer to the original run.
Use new data and output directories for an independent run. Existing restart
metadata always resumes that run; `overwriteOutput` only permits replacement
of colliding output files.

## Point-vortex initial conditions

The [`initial_conditions/`](initial_conditions/) directory provides a modern
bridge from the current
[`2dPointVortex`](https://github.com/jplaurie/2dPointVortex) output formats.
`gp2d_vortex_imprint` converts a generated PointVortex initial-condition file
or a `trajectory.csv` frame into a doubly periodic GP wavefunction with
accurate Padé vortex cores.
`gp2d_relax` then performs CPU imaginary-time relaxation, optionally in a
uniformly moving frame for vortex dipoles. It reuses this solver's production
FFTW/OpenMP nonlinear backend and writes a field that can be passed directly
as `initialConditionFile`. See the
[`initial-condition guide`](initial_conditions/README.md) for equations,
examples, drift conventions, and commands.

## Plotting and movies

The [`scripts/`](scripts/) directory contains Jupyter notebooks for physical
wavefunction maps, spectra, fluxes, and time diagnostics, plus command-line
movie generators for the same data.  The notebooks support individual frames,
multiple frames, and frame averages and write publication-ready PDF figures
using Matplotlib and LaTeX.  Movie output can use H.264 or H.265/HEVC through
ffmpeg.  See [`scripts/README.md`](scripts/README.md) for configuration and
examples.

## Code structure

```text
src/
  main.cpp                    shared executable entry point
  benchmark.cpp               warmed-up complete-timestep benchmark entry point
  parameters.cpp/.hpp         parse, validate, and record settings
  spectral.cpp/.hpp           Fourier indexing and retained-band rules
  fftw_utils.cpp/.hpp         base-grid complex FFTW transforms
  solver.cpp/.hpp             linear operator, forcing, and time stepping
  host_stepper.hpp            shared host ETD/RK timestep orchestration
  integrator.cpp/.hpp         shared ETD coefficients and CPU/CUDA stage formulas
  diagnostics.cpp             energies, spectra, fluxes, and forcing records
  vortex_diagnostics.cpp      phase winding and sub-cell vortex positions
  vortex_tracking.cpp         periodic matching and persistent vortex identities
  hdf5_io.cpp/.hpp            optional HDF5 field reader/writer
  hdf5_export.cpp             HDF5-to-field/gnuplot conversion utility
  output.cpp/.hpp             snapshots, checkpoints, and restart loading
  output_files.hpp            diagnostic CSV schemas and frame path declarations
  output_transaction.cpp      atomic output recovery and run history
  backend.hpp                 common nonlinear-backend interface
  backend_cpu.cpp             FFTW/OpenMP cubic backend
  backend_mpi.cpp             FFTW-MPI/OpenMP cubic backend
  backend_cuda.cu             FP64 and mixed CUDA/cuFFT device backends
benchmarks/
  run_benchmarks.py           calibrated multi-backend benchmark runner
  plot_benchmarks.py          README plot generator
  results*.csv, system*.json  raw trials and machine/build metadata
initial_conditions/
  vortex_imprint.cpp          periodic point-vortex to GP-field command
  imaginary_time.cpp          CPU comoving imaginary-time relaxation
  vortex_field.cpp/.hpp       input parsing, periodic phase, Padé core profile
tests/
  parameters.cpp              parameter parsing and validation tests
  numerics.cpp                direct-DFT nonlinear verification
  runtime_guards.cpp          transaction ordering and workspace reuse tests
  vortex_tracking.cpp         tracking checks against exhaustive assignment
  diagnostic_sampling.py      sampling, persistent averages/tracks, and recovery
  time_average.py             notebook averaging and ASCII-export validation
  initial_conditions.cpp      periodic-phase and core-profile tests
  regression.py               restart and cross-backend comparisons
  convergence.py              exact-solution temporal-order checks
  hdf5_output.py              HDF5 round-trip and exporter tests
```

Configuration text is converted at the input boundary into typed `Integrator`
and `ForcingProfile` values. Parsing, assignment, and cross-parameter
validation are separate steps, so the numerical code never interprets raw
configuration strings.

The `Solver` owns the shared run state and delegates the dealiased cubic term—and,
for CUDA, device-resident time stepping—to the selected backend. Named ETD
stages make the CPU and CUDA implementations follow the same sequence, while
run preparation, restart restoration, diagnostics, and state output remain
focused operations.

## Version history

Earlier versions were assigned retrospectively to the main development
milestones. Release dates correspond to the version tags.

| Version | Date | Changes |
| --- | --- | --- |
| `v0.6.0` | 2026-11-30 | Independent spectrum/flux sampling, restartable cumulative averages, persistent periodic vortex tracks and events, offline averaging notebook/ASCII exports, and CPU/MPI CI coverage. See [CHANGELOG.md](CHANGELOG.md). |
| `v0.5.0` | 2026-10-08 | Unified backend time stepping, distributed MPI state, FFTW planning/wisdom, CUDA graphs, convergence and CI coverage, HDF5 field I/O/export, periodic 2D vortex detection, and defensive provenance, exporter, transaction, and workspace checks. |
| `v0.4.0` | 2026-10-04 | Added the mixed-precision CUDA path, reproducible multi-backend benchmarks, performance plots and mixed/full-precision regression coverage. |
| `v0.3.0` | 2026-09-30 | Added vortex-imprinted initial-condition generation and comoving imaginary-time relaxation, with tests and examples; reorganized the solver for readability. |
| `v0.2.0` | 2026-09-16 | Reduced CUDA transfers for stochastic forcing and added reusable plotting, diagnostic-notebook and movie tools. |
| `v0.1.1` | 2026-09-08 | Corrected the dissipation implementation and expanded numerical regression checks. |
| `v0.1.0` | 2026-09-07 | Introduced the modern C++20 codebase with shared CPU/OpenMP, MPI/OpenMP and CUDA implementations, unified builds, validated parameters, restartable output and tests. |

## License and citation

Copyright (c) 2022–2026 Jason Laurie. This project is distributed under the
[BSD 3-Clause License](LICENSE). Third-party dependencies, including FFTW,
remain subject to their own license terms.

If this software contributes to research or a publication, please cite it
using the metadata in [`CITATION.cff`](CITATION.cff).
