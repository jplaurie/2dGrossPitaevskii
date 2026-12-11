#!/usr/bin/env python3
"""Plot timestep timing, backend speedup, and CPU worker scaling."""

import argparse
import csv
import json
from pathlib import Path
from statistics import median

import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator


COLORS = {"CPU serial": "#577590", "CPU/OpenMP": "#277da1", "MPI": "#bd640d",
          "CUDA FP64": "#288367", "CUDA mixed": "#d1495b"}
MARKERS = {"CPU serial": "D", "CPU/OpenMP": "o", "MPI": "s",
           "CUDA FP64": "^", "CUDA mixed": "v"}


def read_samples(paths, legacy_mpi=False):
    samples = {}
    for path in paths:
        with path.open(newline="") as stream:
            for row in csv.DictReader(stream):
                backend = row["backend"]
                threads = int(row["cpu_threads"]) if backend == "CPU/OpenMP" else 0
                ranks = int(row["mpi_ranks"]) if backend == "MPI" else 0
                if backend == "MPI":
                    # Original single-layout files also put the OpenMP count in MPI rows.
                    threads = 1 if legacy_mpi else int(row["cpu_threads"])
                case = (backend, threads, ranks)
                samples.setdefault(case, {}).setdefault(int(row["resolution"]), []).append(
                    float(row["seconds_per_step"]))
    return samples


def estimate(trials):
    center = median(trials)
    return center, center - min(trials), max(trials) - center


def errorbars(axis, x, trials, scales=None, **style):
    centers, lower, upper = zip(*(estimate(values) for values in trials))
    if scales is not None:
        centers, lower, upper = zip(*(
            (baseline / center, baseline / center - baseline / (center + hi),
             baseline / (center - lo) - baseline / center)
            for center, lo, hi, baseline in zip(centers, lower, upper, scales)))
    return axis.errorbar(x, centers, yerr=[lower, upper], linewidth=1.6, capsize=2.5, **style)


def save(figure, prefix):
    prefix.parent.mkdir(parents=True, exist_ok=True)
    for extension in ("svg", "png"):
        path = prefix.with_suffix(f".{extension}")
        if extension == "svg":
            with plt.rc_context({"svg.hashsalt": "gp2d-benchmarks"}):
                figure.savefig(path, bbox_inches="tight", metadata={"Date": None})
            path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines()) + "\n")
        else:
            figure.savefig(path, dpi=180, bbox_inches="tight")
        print(f"wrote {path}")
    plt.close(figure)


def label(case):
    backend, threads, ranks = case
    if backend == "CPU serial":
        return "CPU serial (1 core)"
    if backend == "CPU/OpenMP":
        return f"CPU/OpenMP ({threads} threads)"
    if backend == "MPI":
        return f"MPI ({ranks} ranks, {threads} thread{'s' if threads != 1 else ''}/rank)"
    if backend == "CUDA mixed":
        return "CUDA mixed (FP64 state, FP32 FFTs)"
    return backend


def scaling_plot(samples, styles, title, prefix, *, thread_sweep=False):
    size = (10.8, 4.3) if thread_sweep else (11.4, 4.5)
    figure, (timing, speedup) = plt.subplots(1, 2, figsize=size)
    baseline = samples.get(("CPU serial", 0, 0), {})
    resolutions = sorted({n for grids in samples.values() for n in grids})
    for case, style in styles.items():
        grids = samples[case]
        x = sorted(grids)
        errorbars(timing, x, [grids[n] for n in x], **style)
        x = sorted(grids.keys() & baseline.keys())
        if not x:
            continue
        if thread_sweep:
            speedup.plot(x, [median(baseline[n]) / median(grids[n]) for n in x],
                         linewidth=2, **style)
        else:
            errorbars(speedup, x, [grids[n] for n in x], [median(baseline[n]) for n in x], **style)
    timing.set(ylabel="Time per ETD4-B step (s)", title="Complete timestep time")
    timing.legend(frameon=False, fontsize=8.5)
    speedup.set(ylabel="Speedup over serial CPU",
                title="Thread-count speedup" if thread_sweep else "Backend speedup")
    speedup.axhline(1, color=".45", linewidth=1, linestyle="--")
    for axis in (timing, speedup):
        axis.set(xlabel="Grid resolution, N (for N × N)", yscale="log")
        axis.set_xscale("log", base=2)
        axis.set_xticks(resolutions, labels=[f"{n:,}" for n in resolutions])
        axis.xaxis.set_minor_locator(NullLocator())
        axis.grid(True, which="both", alpha=.22)
    figure.suptitle(title, fontsize=11)
    figure.tight_layout()
    save(figure, prefix)


def backend_plot(samples, physical, title, prefix):
    styles = {}
    for backend in COLORS:
        cases = [case for case in samples if case[0] == backend]
        if not cases:
            continue
        preferred = {"CPU/OpenMP": (backend, physical, 0), "MPI": (backend, 1, physical)}
        case = preferred.get(backend)
        if case not in cases:
            case = max(cases, key=lambda item: (item[2], item[1]))
        styles[case] = {"label": label(case), "color": COLORS[backend], "marker": MARKERS[backend]}
    scaling_plot(samples, styles, title, prefix)


def worker_plot(samples, title, prefix):
    baseline = ("CPU serial", 0, 0)
    openmp_cases = sorted(case for case in samples if case[0] == "CPU/OpenMP")
    if baseline not in samples or not openmp_cases:
        return
    styles = {baseline: {"label": label(baseline), "color": COLORS["CPU serial"],
                         "marker": MARKERS["CPU serial"]}}
    palette = plt.get_cmap("viridis")
    for index, case in enumerate(openmp_cases, start=1):
        threads = case[1]
        suffix = "thread" if threads == 1 else "threads"
        styles[case] = {"label": f"OpenMP ({threads} {suffix})",
                        "color": palette(index / (len(openmp_cases) + 1)),
                        "marker": MARKERS["CPU/OpenMP"]}
    scaling_plot({case: samples[case] for case in styles}, styles, title, prefix, thread_sweep=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, nargs="+",
                        default=[Path("benchmarks/results.csv")])
    parser.add_argument("--metadata", type=Path, default=Path("benchmarks/system.json"))
    parser.add_argument("--output-prefix", type=Path, default=Path("benchmarks/backend_scaling"))
    parser.add_argument("--worker-output-prefix", type=Path,
                        default=Path("benchmarks/worker_scaling"))
    args = parser.parse_args()
    metadata = json.loads(args.metadata.read_text())
    samples = read_samples(args.input, legacy_mpi="configurations" not in metadata)
    physical = metadata.get("physical_cores_detected")
    cpu = metadata["cpu_model"]
    gpu = metadata["gpu"]
    host = cpu if gpu == "unknown" else f"{cpu} · {gpu}"
    backend_plot(samples, physical, f"2D Gross–Pitaevskii ETD4-B benchmark\n{host}",
                 args.output_prefix)
    worker_plot(samples, f"2D Gross–Pitaevskii CPU thread scaling\n{cpu}",
                args.worker_output_prefix)


if __name__ == "__main__":
    main()
