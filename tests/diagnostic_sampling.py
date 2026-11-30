#!/usr/bin/env python3
"""Check independent sampling, restart statistics, tracks, and transactional recovery."""

import argparse
import csv
import math
import tempfile
from pathlib import Path

from regression import checkpoint, run, run_error, write_params


def rows(folder, name):
    with (folder / "output" / name).open() as stream:
        return list(csv.DictReader(stream))


def final_rows(folder, name):
    data = rows(folder, name)
    return [row for row in data if row["frame"] == data[-1]["frame"]]


def close(a, b):
    assert math.isclose(float(a), float(b), rel_tol=8e-11, abs_tol=2e-13), (a, b)


def check_sampling(root, command):
    reference, sparse, split = (root / name for name in ("reference", "sparse", "split"))
    run(command, write_params(reference, numberOfSteps=8, outputIntervalSteps=1))
    run(command, write_params(sparse, numberOfSteps=8, outputIntervalSteps=4,
                              diagnosticSampleIntervalSteps=3))
    run(command, write_params(split, numberOfSteps=3, outputIntervalSteps=4,
                              diagnosticSampleIntervalSteps=3))
    run(command, write_params(split, numberOfSteps=5, outputIntervalSteps=4,
                              diagnosticSampleIntervalSteps=3))
    assert len(list((sparse / "data").glob("wavefunction_*.dat"))) == 3
    assert checkpoint(reference, 8) == checkpoint(sparse, 2) == checkpoint(split, 3), (
        "sampling cadence changed the numerical trajectory")
    expected_frames = {3, 6}
    reference_spectra = rows(reference, "spectra.csv")
    reference_fluxes = rows(reference, "fluxes.csv")
    for actual in final_rows(sparse, "averages.csv"):
        assert actual["sample_count"] == "2"
        for source, column in ((reference_spectra, "wave_action_spectrum"),
                                (reference_spectra, "quadratic_energy_spectrum"),
                                (reference_fluxes, "wave_action_flux"),
                                (reference_fluxes, "full_energy_flux")):
            samples = [float(row[column]) for row in source
                       if int(row["frame"]) in expected_frames
                       and row["wavenumber"] == actual["wavenumber"]]
            assert len(samples) == 2
            close(actual["sample_mean_" + column], sum(samples) / len(samples))
    for a, b in zip(final_rows(sparse, "averages.csv"), final_rows(split, "averages.csv")):
        for key in a.keys() - {"time", "frame"}:
            close(a[key], b[key])

    # The default preserves frame sampling and invocation-local segment means.
    default_full, default_split = root / "default_full", root / "default_split"
    run(command, write_params(default_full))
    params = write_params(default_split, numberOfSteps=2)
    run(command, params)
    run(command, params)
    for a, b in zip(final_rows(default_full, "averages.csv"),
                    final_rows(default_split, "averages.csv")):
        assert a == b
    for row in final_rows(default_split, "spectra.csv"):
        assert row["segment_mean_wave_action_spectrum"] == row["wave_action_spectrum"]
    no_samples = root / "no_samples"
    run(command, write_params(no_samples, diagnosticSampleIntervalSteps=10))
    for row in rows(no_samples, "averages.csv"):
        assert row["sample_count"] == "0"
        assert all(value == "" for key, value in row.items() if key.startswith("sample_mean_"))

    # Old restart metadata remains readable, with an explicitly new averaging epoch.
    legacy = root / "legacy"
    params = write_params(legacy, numberOfSteps=2)
    run(command, params)
    metadata = legacy / "data/restart_state.txt"
    metadata.write_text(metadata.read_text().split("completedSteps ")[0]
                        .replace("gp2d_restart_v2", "gp2d_restart_v1"))
    result = run(command, params)
    assert "legacy restart" in result.stdout
    assert final_rows(legacy, "averages.csv")[0]["sample_count"] == "1"

    # Reject corrupt new metadata rather than silently resetting averages.
    valid_metadata = metadata.read_text()
    metadata.write_text(valid_metadata.replace("diagnosticSums 1 ", "diagnosticSums 99 "))
    run_error(command, params, "invalid restart diagnostic sample count")
    metadata.write_text(valid_metadata.replace("completedSteps 2", "completedSteps -1"))
    run_error(command, params, "malformed restart diagnostic metadata")
    metadata.write_text(valid_metadata.replace("vortexTracking 0 0 ", "vortexTracking 0 -1 "))
    run_error(command, params, "malformed restart vortex tracking metadata")


def check_tracking_and_recovery(root, command):
    # Exact linear evolution advects four zeros in +x. A Galilean carrier
    # exp(ix) gives speed 2; the first pair crosses the periodic boundary.
    field = root / "vortex_initial.dat"
    nx = ny = 64
    with field.open("w") as stream:
        for y in range(ny):
            for x in range(nx):
                ax, ay = 2 * math.pi * x / nx, 2 * math.pi * y / ny
                value = complex(math.cos(ax), math.sin(ax)) * complex(
                    math.sin(ax + 0.07), math.sin(ay - 0.31))
                stream.write(f"{value.real:.17g} {value.imag:.17g}\n")
    common = dict(nx=nx, ny=ny, aspectRatio=1, timeStep=.02, outputIntervalSteps=1,
                  diagnosticSampleIntervalSteps=2, initialConditionFile=field,
                  writeVortexDiagnostics="true", vortexTrackingMaxDisplacement=.3,
                  hyperviscosity=0, hypoviscosity=0, chemicalPotential=0,
                  nonlinearityCoefficient=0, forcingEnabled="false")
    full, split = root / "tracking_full", root / "tracking_split"
    run(command, write_params(full, numberOfSteps=4, **common))
    params = write_params(split, numberOfSteps=2, **common)
    run(command, params)

    # Simulate failure after partial CSV writes and snapshot creation, before
    # the atomic metadata commit. All new output streams must roll back too.
    names = ("diagnostics.csv", "spectra.csv", "fluxes.csv", "modes.csv",
             "vortices.csv", "vortex_positions.csv", "averages.csv",
             "vortex_tracks.csv", "vortex_events.csv")
    journal = ["gp2d_output_transaction_v4", f'"{(split / "output").resolve()}"', "3 1 2"]
    for name in names:
        path = split / "output" / name
        journal.append(f"{int(path.exists())} {path.stat().st_size if path.exists() else 0}")
        with path.open("a") as stream:
            stream.write("interrupted row\n")
    journal.extend(("0", "0", "0"))
    (split / "data/wavefunction_00000003.dat").write_text("partial\n")
    (split / "data/checkpoint_00000003.bin").write_bytes(b"partial")
    (split / "data/output_transaction.txt").write_text("\n".join(journal) + "\n")
    result = run(command, params)
    assert "recovered interrupted output frame 3" in result.stdout
    assert checkpoint(full, 4) == checkpoint(split, 4)
    for name in ("averages.csv", "vortex_tracks.csv", "vortex_events.csv"):
        assert rows(full, name) == rows(split, name), f"restart or recovery changed {name}"
    tracks = rows(full, "vortex_tracks.csv")
    assert len(tracks) == 16
    identities = {row["track_id"] for row in tracks if row["frame"] == "1"}
    assert len(identities) == 4
    assert all({row["track_id"] for row in tracks if row["frame"] == str(frame)} == identities
               for frame in range(1, 5))
    assert len(rows(full, "vortex_events.csv")) == 4  # Only initial new-track records.
    for row in tracks:
        if row["frame"] != "1":
            # Bilinear subcell interpolation introduces small position errors.
            assert abs(float(row["velocity_x"]) - 2) < .12
            assert abs(float(row["velocity_y"])) < .12
    assert any(float(row["unwrapped_x"]) > 2 * math.pi for row in tracks)

    # Disabling and re-enabling detection must not link identities across a gap.
    run(command, write_params(split, numberOfSteps=1,
                              **(common | {"writeVortexDiagnostics": "false"})))
    run(command, write_params(split, numberOfSteps=1, **common))
    assert min(int(row["track_id"]) for row in final_rows(split, "vortex_tracks.csv")) >= 4


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--solver", required=True)
    parser.add_argument("--mpiexec")
    parser.add_argument("--mpi-numproc-flag", default="-n")
    args = parser.parse_args()
    command = ([args.mpiexec, args.mpi_numproc_flag, "2"] if args.mpiexec else []) + [args.solver]
    with tempfile.TemporaryDirectory(prefix="gp2d_sampling_") as temporary:
        root = Path(temporary)
        check_sampling(root, command)
        check_tracking_and_recovery(root, command)
    print("independent sampling, persistent averages and vortex tracks, and recovery passed")


if __name__ == "__main__":
    main()
