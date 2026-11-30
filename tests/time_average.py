#!/usr/bin/env python3
"""Verify notebook averages across restarts, invalid input, and ASCII exports."""

import contextlib
import csv
import io
import json
import os
from pathlib import Path
import tempfile
import unittest

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/gp2d-time-average-matplotlib")

import numpy as np


NOTEBOOK = json.loads(
    (Path(__file__).resolve().parents[1] / "scripts/time_average.ipynb").read_text()
)
NAMESPACE = {}
for cell in NOTEBOOK["cells"]:
    if set(cell["metadata"].get("tags", [])) & {"imports", "averaging_helpers"}:
        exec("".join(cell["source"]), NAMESPACE)
average = NAMESPACE["average_spectra_and_fluxes"]


class TimeAverageTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)
        self.spectra = self.directory / "spectra.csv"
        self.fluxes = self.directory / "fluxes.csv"
        for path, columns, factors in (
            (self.spectra, ["wave_action_spectrum", "quadratic_energy_spectrum"], [1, 2]),
            (self.fluxes, ["wave_action_flux", "full_energy_flux"], [-1, 3]),
        ):
            header = ["time", "frame", "wavenumber", *columns,
                      *("segment_mean_" + name for name in columns)]
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(header)
                for frame, time in [(10, 0), (11, 1), (12, 4)]:
                    if frame == 11:
                        writer.writerow(header)  # Concatenated restart header.
                    for k in [2, 0, 1]:  # Input need not be sorted by k.
                        values = [factor * (time**2 + k) for factor in factors]
                        # Bogus segment means ensure that they cannot affect the result.
                        writer.writerow([time, frame, k, *values, -99999, 99999])

    def rows(self, path):
        with path.open(newline="") as stream:
            return list(csv.reader(stream))

    def rewrite(self, path, rows):
        with path.open("w", newline="") as stream:
            csv.writer(stream).writerows(rows)

    def test_unequal_intervals_and_reset_segment_means(self):
        result = average(self.spectra, self.fluxes, 10, 12)
        np.testing.assert_allclose(result["weights"], [0.125, 0.5, 0.375])
        expected = 6.5 + np.arange(3)
        np.testing.assert_allclose(result["spectra"], np.column_stack((expected, 2 * expected)))
        np.testing.assert_allclose(result["fluxes"], np.column_stack((-expected, 3 * expected)))

    def test_snapshot_mean_and_inclusive_bounds(self):
        result = average(self.spectra, self.fluxes, averaging="samples")
        np.testing.assert_allclose(result["spectra"][:, 0], 17 / 3 + np.arange(3))
        result = average(self.spectra, self.fluxes, 11, 12)
        np.testing.assert_array_equal(result["frames"], [11, 12])
        np.testing.assert_allclose(result["spectra"][:, 0], 8.5 + np.arange(3))
        result = average(self.spectra, self.fluxes, 11, 11)
        np.testing.assert_allclose(result["spectra"][:, 0], 1 + np.arange(3))
        np.testing.assert_allclose(result["weights"], [1])

    def test_invalid_selection(self):
        for start, end in [(12, 10), (-1, 12), (10.5, 12), (True, 12), (9, 12), (10, 13)]:
            with self.subTest(start=start, end=end), self.assertRaises(ValueError):
                average(self.spectra, self.fluxes, start, end)
        with self.assertRaisesRegex(ValueError, "AVERAGING"):
            average(self.spectra, self.fluxes, averaging="invalid")

    def test_missing_frame_and_partial_frame(self):
        original = self.rows(self.spectra)
        self.rewrite(self.spectra, [row for row in original if row[1] != "11"])
        with self.assertRaisesRegex(ValueError, "missing frames"):
            average(self.spectra, self.fluxes)
        self.rewrite(self.spectra, original[:-1])
        with self.assertRaisesRegex(ValueError, "incomplete frame"):
            average(self.spectra, self.fluxes)

    def test_overlapping_branches(self):
        rows = self.rows(self.spectra)
        self.rewrite(self.spectra, rows + [rows[-1]])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            average(self.spectra, self.fluxes)

    def test_time_reset_and_mismatched_times(self):
        original = self.rows(self.fluxes)
        for new_time, message in [(0, "increase"), (5, "different times")]:
            rows = [row.copy() for row in original]
            for row in rows:
                if row[1] == "12":
                    row[0] = str(new_time)
            self.rewrite(self.fluxes, rows)
            with self.assertRaisesRegex(ValueError, message):
                average(self.spectra, self.fluxes)

    def test_nonfinite_grid_and_missing_column(self):
        original = self.rows(self.spectra)
        rows = [row.copy() for row in original]
        rows[-1][3] = "nan"
        self.rewrite(self.spectra, rows)
        with self.assertRaisesRegex(ValueError, "non-finite"):
            average(self.spectra, self.fluxes)
        rows = [row.copy() for row in original]
        rows[-1][2] = "1.5"
        self.rewrite(self.spectra, rows)
        with self.assertRaisesRegex(ValueError, "different wavenumber"):
            average(self.spectra, self.fluxes)
        self.rewrite(self.spectra, [["time", "frame"], [0, 10]])
        with self.assertRaisesRegex(ValueError, "missing columns"):
            average(self.spectra, self.fluxes)

    def test_notebook_execution_and_ascii_roundtrip(self):
        namespace = {}
        with contextlib.redirect_stdout(io.StringIO()):
            for cell in NOTEBOOK["cells"]:
                if cell["cell_type"] != "code":
                    continue
                exec("".join(cell["source"]), namespace)
                if "configuration" in cell["metadata"].get("tags", []):
                    namespace.update(SPECTRA_FILE=self.spectra, FLUXES_FILE=self.fluxes,
                                     START_FILE=10, END_FILE=12,
                                     OUTPUT_DIRECTORY=self.directory / "averages")
        for name, key in [("spectra", "spectra"), ("fluxes", "fluxes")]:
            path = namespace[name + "_output"]
            table = np.loadtxt(path)
            np.testing.assert_array_equal(table[:, 0], namespace["result"]["k"])
            np.testing.assert_array_equal(table[:, 1:], namespace["result"][key])
            self.assertIn("averaging=trapezoid", path.read_text())
        weights = np.loadtxt(namespace["frames_output"])
        np.testing.assert_array_equal(weights[:, 0], [10, 11, 12])
        np.testing.assert_allclose(weights[:, 2].sum(), 1)
        self.assertGreater(namespace["figure_output"].stat().st_size, 0)
        namespace["plt"].close("all")


if __name__ == "__main__":
    unittest.main()
