#!/usr/bin/env python3
"""Run calibrated CPU, MPI, and CUDA 2D Gross--Pitaevskii benchmarks."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import platform
import random
import re
import shutil
import subprocess
import sys


BACKENDS = {
    "serial": ("CPU serial", "gp2d_benchmark_cpu_serial"),
    "cpu": ("CPU/OpenMP", "gp2d_benchmark_cpu"),
    "mpi": ("MPI", "gp2d_benchmark_mpi"),
    "cuda": ("CUDA FP64", "gp2d_benchmark_cuda"),
    "cuda_mixed": ("CUDA mixed", "gp2d_benchmark_cuda_mixed"),
}


def output(command):
    try:
        return subprocess.check_output(command, text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def cpu_topology():
    if not hasattr(os, "sched_getaffinity"):
        return []
    cores = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        topology = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        try:
            core = ((topology / "physical_package_id").read_text().strip(),
                    (topology / "core_id").read_text().strip())
        except OSError:
            return []
        cores.setdefault(core, []).append(cpu)
    return list(cores.values())


def parse_result(stdout):
    line = next((item for item in reversed(stdout.splitlines())
                 if item.startswith("BENCHMARK,")), "")
    fields = next(csv.reader([line]), [])
    if len(fields) != 7:
        raise RuntimeError(f"could not parse benchmark output:\n{stdout}")
    return dict(zip(("record", "reported_backend", "nx", "ny", "steps", "seconds",
                     "seconds_per_step"), fields))


def run_once(case, executable, resolution, steps, warmup, cores):
    backend, threads, ranks = case
    threads = max(threads, 1)
    command = [str(executable), str(resolution), str(steps), str(warmup), str(threads)]
    if backend == "mpi":
        if cores and ranks > len(cores):
            placement = ["--use-hwthread-cpus", "--bind-to", "hwthread", "--map-by", "hwthread"]
        else:
            mapping = f"slot:PE={threads}" if threads > 1 else "core"
            placement = ["--bind-to", "core", "--map-by", mapping]
        command = ["mpirun", *placement, "-n", str(ranks), *command]
    elif backend in ("cpu", "serial") and cores and shutil.which("taskset"):
        cpus = [core[0] for core in cores]
        if threads > len(cores):
            cpus.extend(cpu for core in cores for cpu in core[1:])
        command = ["taskset", "--cpu-list", ",".join(map(str, cpus[:threads])), *command]
    environment = os.environ.copy()
    # Keep the whole process/rank mask on the calling thread, so FFTW's
    # pthread workers inherit every assigned CPU instead of just one place.
    environment.update({"OMP_NUM_THREADS": str(threads), "OMP_PROC_BIND": "FALSE",
                        "OMP_DYNAMIC": "FALSE"})
    environment.pop("OMP_PLACES", None)
    environment.pop("GOMP_CPU_AFFINITY", None)
    completed = subprocess.run(command, text=True, capture_output=True, env=environment)
    if completed.returncode:
        raise RuntimeError(f"benchmark failed ({' '.join(command)}):\n"
                           f"{completed.stdout}{completed.stderr}")
    result = parse_result(completed.stdout)
    if backend == "cpu" and result["reported_backend"] != BACKENDS["cpu"][0]:
        raise RuntimeError(f"{executable} was built without OpenMP")
    return result


def calibrate(case, executable, resolution, warmup, cores,
              target_seconds, minimum_steps):
    steps = 1
    while True:
        result = run_once(case, executable, resolution, steps, warmup, cores)
        seconds = float(result["seconds"])
        if seconds >= .05 or steps >= 1_000_000:
            break
        steps = min(1_000_000, math.ceil(.1 * steps / seconds))
    return max(minimum_steps, min(1_000_000, math.ceil(target_seconds * steps / seconds)))


def system_metadata(repo, build, args, cores, cases):
    cpu_model = "unknown"
    try:
        match = re.search(r"^model name\s*:\s*(.+)$", Path("/proc/cpuinfo").read_text(),
                          re.MULTILINE)
        if match:
            cpu_model = match.group(1).strip()
    except OSError:
        pass
    cache = build / "CMakeCache.txt"
    build_options = {}
    if cache.is_file():
        build_options = dict(re.findall(
            r"^(CMAKE_BUILD_TYPE|CMAKE_CXX_FLAGS(?:_RELEASE)?|CMAKE_CUDA_FLAGS(?:_RELEASE)?|"
            r"GP2D_CUDA_ARCHITECTURES):[^=]+=(.*)$", cache.read_text(), re.MULTILINE))
    return {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "hostname": platform.node(), "platform": platform.platform(),
        "cpu_model": cpu_model, "logical_cpus": os.cpu_count(),
        "physical_cores_detected": len(cores) or None,
        "logical_cpu_ids_by_core": cores,
        "openmp_proc_bind": False,
        "configurations": [{"backend": BACKENDS[backend][0], "cpu_threads": threads,
                            "mpi_ranks": ranks} for backend, threads, ranks in cases],
        "gpu": output(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"]),
        "gpu_driver": output(["nvidia-smi", "--query-gpu=driver_version",
                              "--format=csv,noheader"]),
        "compiler": output(["c++", "--version"]).splitlines()[0],
        "mpi": output(["mpirun", "--version"]).splitlines()[0],
        "cuda_compiler": output(["nvcc", "--version"]).splitlines()[-1],
        "fftw": output(["pkg-config", "--modversion", "fftw3"]),
        "build_options": build_options,
        "git_commit": output(["git", "-C", str(repo), "rev-parse", "HEAD"]),
        "git_dirty": output(["git", "-C", str(repo), "status", "--porcelain"])
                     not in ("", "unknown"),
        "solver_source_status": output(["git", "-C", str(repo), "status", "--porcelain",
                                       "--", "CMakeLists.txt", "src"]),
        "resolutions": args.resolutions, "trials": args.trials,
        "target_timed_seconds_per_trial": args.target_seconds,
        "minimum_timed_steps": args.minimum_timed_steps,
        "warmup_steps": args.warmup_steps, "integrator": "ETD4-B",
        "trial_order_seed": args.seed,
        "dealiasing": "two-pass 3/2 padding",
        "mixed_precision": "FP64 state/integration; FP32 padded FFTs and cubic products",
        "timing_excludes": ["process and MPI startup", "CUDA context creation", "FFT planning",
                            "allocation", "coefficient construction and upload",
                            "state initialization and upload", "warm-up steps", "state download",
                            "diagnostics", "file output"],
    }


def main():
    cores = cpu_topology()
    physical = len(cores) or (os.cpu_count() or 1)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=Path, default=Path("build/bench"))
    parser.add_argument("--output", type=Path, default=Path("benchmarks/results.csv"))
    parser.add_argument("--metadata", type=Path, default=Path("benchmarks/system.json"))
    parser.add_argument("--backends", nargs="+", choices=BACKENDS, default=list(BACKENDS))
    parser.add_argument("--resolutions", nargs="+", type=int,
                        default=[64, 128, 256, 512, 1024])
    parser.add_argument("--trials", type=int, default=3)
    parser.add_argument("--target-seconds", type=float, default=.75)
    parser.add_argument("--warmup-steps", type=int, default=2)
    parser.add_argument("--minimum-timed-steps", type=int, default=3)
    parser.add_argument("--cpu-threads", nargs="+", type=int, default=[physical])
    parser.add_argument("--mpi-ranks", nargs="*", type=int, default=[physical],
                        help="single-threaded MPI rank counts; omit the values for a hybrid-only sweep")
    parser.add_argument("--hybrid", nargs="+", default=[], metavar="RANKSxTHREADS",
                        help="additional MPI configurations using multiple threads per rank")
    parser.add_argument("--seed", type=int, default=20261211)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    if (any(value <= 0 for value in [*args.resolutions, args.trials, args.warmup_steps,
                                     args.minimum_timed_steps, *args.cpu_threads, *args.mpi_ranks])
            or args.target_seconds <= 0):
        parser.error("resolutions, counts, and durations must be positive")
    hybrid = []
    for layout in args.hybrid:
        match = re.fullmatch(r"([1-9][0-9]*)x([1-9][0-9]*)", layout)
        if not match:
            parser.error("--hybrid expects RANKSxTHREADS, for example 3x4")
        ranks, threads = map(int, match.groups())
        if threads < 2 or ranks * threads > physical:
            parser.error("--hybrid requires multiple threads per rank and one core per worker")
        hybrid.append(("mpi", threads, ranks))
    if "mpi" in args.backends and not (args.mpi_ranks or hybrid):
        parser.error("MPI requires at least one rank count or hybrid configuration")
    if cores and max([*args.cpu_threads, *args.mpi_ranks]) > sum(map(len, cores)):
        parser.error("requested workers exceed available logical CPUs")

    configurations = {
        "serial": [("serial", 1, 0)],
        "cpu": [("cpu", threads, 0) for threads in args.cpu_threads],
        "mpi": [("mpi", 1, ranks) for ranks in args.mpi_ranks] + hybrid,
        "cuda": [("cuda", 0, 0)],
        "cuda_mixed": [("cuda_mixed", 0, 0)],
    }
    cases = list(dict.fromkeys(case for backend in args.backends
                               for case in configurations[backend]))

    repo = Path(__file__).resolve().parents[1]
    build = (repo / args.build_dir).resolve() if not args.build_dir.is_absolute() else args.build_dir
    executables = {}
    for backend in args.backends:
        executable = build / BACKENDS[backend][1]
        if not executable.is_file():
            parser.error(f"missing {executable}; build the benchmark targets first")
        if backend == "mpi" and not shutil.which("mpirun"):
            parser.error("mpirun is not available")
        executables[backend] = executable
    result_path = (repo / args.output).resolve() if not args.output.is_absolute() else args.output
    metadata_path = ((repo / args.metadata).resolve()
                     if not args.metadata.is_absolute() else args.metadata)
    if result_path.exists() and not args.overwrite:
        parser.error(f"{result_path} exists; pass --overwrite to replace it")
    result_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.write_text(json.dumps(system_metadata(repo, build, args, cores, cases),
                                        indent=2) + "\n")

    columns = ["backend", "resolution", "grid_points", "trial", "steps", "warmup_steps",
               "seconds", "seconds_per_step", "grid_points_per_second",
               "cpu_threads", "mpi_ranks"]
    randomizer = random.Random(args.seed)
    with result_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        for resolution in args.resolutions:
            print(f"Calibrating {resolution}x{resolution}", flush=True)
            steps_by_case = {
                case: calibrate(case, executables[case[0]], resolution, args.warmup_steps,
                                cores, args.target_seconds, args.minimum_timed_steps)
                for case in cases
            }
            order = cases.copy()
            for trial in range(1, args.trials + 1):
                randomizer.shuffle(order)
                for case in order:
                    backend, threads, ranks = case
                    steps = steps_by_case[case]
                    result = run_once(case, executables[backend], resolution, steps,
                                      args.warmup_steps, cores)
                    step_time = float(result["seconds_per_step"])
                    writer.writerow({"backend": BACKENDS[backend][0], "resolution": resolution,
                                     "grid_points": resolution * resolution, "trial": trial,
                                     "steps": result["steps"], "warmup_steps": args.warmup_steps,
                                     "seconds": result["seconds"], "seconds_per_step": step_time,
                                     "grid_points_per_second": resolution * resolution / step_time,
                                     "cpu_threads": threads, "mpi_ranks": ranks})
                    stream.flush()
                    print(f"{BACKENDS[backend][0]:>12} {resolution}x{resolution:<5} "
                          f"threads={threads} ranks={ranks} trial={trial} "
                          f"steps={steps}: {step_time:.6g} s/step", flush=True)
    print(f"wrote {result_path}\nwrote {metadata_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
