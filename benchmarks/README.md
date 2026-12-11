# Backend benchmarks

The recorded OpenMP and hybrid MPI/OpenMP trials use FFTW’s OpenMP library
(`fftw3_omp`). The serial CPU, single-threaded MPI rank, and CUDA trials retain their
original measurements. Each system JSON records the refresh separately.

The benchmark times complete ETD4-B timesteps on square grids. Each timestep evaluates the
cubic term four times, with four complex FFTs per evaluation on a 3/2-padded grid.

Construction, FFT planning, allocation, coefficient/state upload, and warm-up happen before the
timed interval. The timer includes synchronization at both boundaries. Diagnostics, file output,
and the final GPU download are excluded.

The checked-in sweep used a Release build on a Ryzen 9 9900X (12 physical cores, 24 logical CPUs)
and one GeForce RTX 5070. To reproduce it with Open MPI, FFTW, and CUDA installed, run from the
repository root. Set the CUDA architecture and worker counts to match the available hardware.

```bash
cmake -S . -B build/bench -DCMAKE_BUILD_TYPE=Release -DGP2D_CUDA_ARCHITECTURES=120
cmake --build build/bench --parallel --target gp2d_benchmark_cpu_serial gp2d_benchmark_cpu \
  gp2d_benchmark_mpi gp2d_benchmark_cuda gp2d_benchmark_cuda_mixed

python3 benchmarks/run_benchmarks.py --resolutions 64 128 256 512 1024 --trials 5 \
  --cpu-threads 1 2 4 6 8 12 24 --mpi-ranks 1 2 4 6 8 12 24 --hybrid 6x2 3x4 --overwrite

python3 benchmarks/run_benchmarks.py --resolutions 2048 --trials 5 \
  --minimum-timed-steps 1 --warmup-steps 1 \
  --cpu-threads 1 2 4 6 8 12 24 --mpi-ranks 1 2 4 6 8 12 24 --hybrid 6x2 3x4 \
  --output benchmarks/results_large.csv --metadata benchmarks/system_large.json --overwrite

python3 benchmarks/plot_benchmarks.py \
  --input benchmarks/results.csv benchmarks/results_large.csv
```

Configurations run one at a time in a seeded, shuffled order within each grid and trial. The
runner calibrates each configuration toward 0.75 seconds of timed work per trial. Grids up
through 1,024 use two warm-up steps and at least three timed steps. The 2,048 grid uses one
warm-up step and at least one timed step. A single slow timestep can exceed the target time.

To collect just the refreshed OpenMP and hybrid cases, add `--backends cpu mpi`
and pass `--mpi-ranks` without values alongside `--hybrid 6x2 3x4`.

CPU serial uses a build without OpenMP or threaded FFTW. On Linux the runner pins its serial and
OpenMP processes with `taskset` when available. Up to 12 workers use distinct physical cores.
At 24 workers, OpenMP uses both hardware threads per core, and Open MPI binds ranks to individual
hardware threads. The hybrid runs give each rank a disjoint group of cores. The process
CPU mask applies to both the solver’s OpenMP loops and the FFTs. The `cpu_threads` column records threads per rank for MPI and total threads
for OpenMP.
CUDA runs use one GPU. Mixed CUDA keeps spectral state, integration, coefficients, forcing, and
noise in FP64 while using FP32 for padded FFT fields and pointwise cubic products.

The backend plots show serial CPU, 12-thread OpenMP, 12 single-threaded MPI ranks, and both CUDA
precisions. The CPU worker plots show the complete sweep. Points are medians, and error bars span
the minimum and maximum of the five trial timings, or the corresponding speedups using the
serial median for that grid. The shaded region in the CPU plots marks counts above 12 physical
cores.

Raw trial data are in [results.csv](results.csv) and [results_large.csv](results_large.csv).
The matching [system.json](system.json) and [system_large.json](system_large.json) record the
build, hardware, and sampled background CPU and GPU activity. The runner uses the Python
standard library. Plot generation also requires Matplotlib.

The eight-thread configuration at 256 × 256 was recalibrated because its initial
timed intervals fell well below the target duration. The CSV contains the repeated
trials, and `calibration_repeats` in the OpenMP refresh metadata records both settings.
