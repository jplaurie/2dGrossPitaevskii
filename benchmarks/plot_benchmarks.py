#!/usr/bin/env python3
"""Plot timestep timing, backend speedup, and CPU worker scaling."""

import argparse
import csv
import json
from pathlib import Path
from statistics import median

import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator, NullLocator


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


def backend_plot(samples, physical, title, prefix):
    figure, (timing, speedup) = plt.subplots(1, 2, figsize=(11.4, 4.5))
    baseline = samples.get(("CPU serial", 0, 0), {})
    resolutions = sorted({n for grids in samples.values() for n in grids})
    for backend in COLORS:
        cases = [case for case in samples if case[0] == backend]
        if not cases:
            continue
        preferred = {"CPU/OpenMP": (backend, physical, 0), "MPI": (backend, 1, physical)}
        case = preferred.get(backend)
        if case not in cases:
            case = max(cases, key=lambda item: (item[2], item[1]))
        grids = samples[case]
        x = sorted(grids)
        style = {"label": label(case), "color": COLORS[backend], "marker": MARKERS[backend]}
        errorbars(timing, x, [grids[n] for n in x], **style)
        x = sorted(grids.keys() & baseline.keys())
        if x:
            errorbars(speedup, x, [grids[n] for n in x], [median(baseline[n]) for n in x], **style)
    timing.set(ylabel="Time per ETD4-B step (s)", title="Complete timestep time")
    timing.legend(frameon=False, fontsize=8.5)
    speedup.set(ylabel="Speedup over serial CPU", title="Backend speedup")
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


def worker_plot(samples, physical, title, prefix):
    baseline = samples.get(("CPU serial", 0, 0), {})
    parallel = {case: grids for case, grids in samples.items()
                if case[0] in ("CPU/OpenMP", "MPI")}
    workers = sorted({threads * (ranks or 1) for _, threads, ranks in parallel})
    resolutions = sorted(set(baseline) & {n for grids in parallel.values() for n in grids})
    if len(workers) < 2 or not resolutions:
        return
    columns = min(3, len(resolutions))
    rows = (len(resolutions) + columns - 1) // columns
    figure, axes = plt.subplots(rows, columns, squeeze=False, sharey=True,
                                figsize=(3.8 * columns, 2.45 * rows + 1))
    layouts = sorted({(threads, ranks) for backend, threads, ranks in parallel
                      if backend == "MPI" and threads > 1})
    symbols = ["^", "P", "v", "X"]
    legend = {}
    for n, axis in zip(resolutions, axes.flat):
        reference = median(baseline[n])
        one_worker_type = [
            ("CPU/OpenMP", [(t, 0) for t in workers], "OpenMP threads"),
            ("MPI", [(1, r) for r in workers], "Single-threaded MPI ranks"),
        ]
        for backend, configurations, name in one_worker_type:
            points = [(threads * (ranks or 1), parallel[(backend, threads, ranks)][n])
                      for threads, ranks in configurations
                      if n in parallel.get((backend, threads, ranks), {})]
            if points:
                x, trials = zip(*points)
                legend[name] = errorbars(axis, x, trials, [reference] * len(x), label=name,
                                         marker=MARKERS[backend], color=COLORS[backend])
        for i, (threads, ranks) in enumerate(layouts):
            trials = parallel[("MPI", threads, ranks)].get(n)
            if trials:
                name = f"{ranks} MPI ranks × {threads} threads"
                legend[name] = errorbars(axis, [threads * ranks], [trials], [reference],
                                         label=name, linestyle="none", marker=symbols[i % len(symbols)],
                                         markerfacecolor="white", color=COLORS["MPI"], markersize=7)
        if physical and workers[-1] > physical:
            axis.axvspan(physical, workers[-1] * 1.07, color=".9", zorder=0)
        axis.axhline(1, color=".45", linewidth=1, linestyle="--")
        axis.set(title=f"{n:,} × {n:,}", yscale="log")
        axis.yaxis.set_major_locator(LogLocator(base=2, subs=(1,)))
        axis.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}×"))
        axis.yaxis.set_minor_locator(NullLocator())
        axis.set_xscale("log", base=2)
        axis.set_xticks(workers, labels=workers)
        axis.xaxis.set_minor_locator(NullLocator())
        axis.grid(True, which="both", alpha=.22)
    for axis in list(axes.flat)[len(resolutions):]:
        axis.set_visible(False)
    figure.suptitle(title, fontsize=11)
    figure.supxlabel("CPU workers (threads × ranks for MPI)", y=.11, fontsize=10)
    figure.supylabel("Speedup over serial CPU", fontsize=10)
    figure.legend(list(legend.values()), list(legend), loc="lower center",
                  frameon=False, fontsize=8.5, ncol=min(2 * columns, 4))
    figure.tight_layout(rect=(.02, .13, 1, .95))
    save(figure, prefix)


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
    worker_plot(samples, physical, f"CPU worker scaling · {cpu}", args.worker_output_prefix)


if __name__ == "__main__":
    main()
