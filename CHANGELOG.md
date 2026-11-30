# Changelog

## Unreleased

Changes prepared on 2026-11-30. The latest tagged release remains `v0.5.0`;
the release version and citation metadata are unchanged until a new release.

### Added

- `diagnosticSampleIntervalSteps` controls spectrum/flux sampling independently
  of snapshots. Zero retains sampling at output frames; positive intervals use
  a step counter saved across restarts.
- `averages.csv` records cumulative sample counts and spectrum/flux sample
  means. Existing invocation-local `segment_mean_*` columns remain available.
- Vortex diagnostics now write `vortex_tracks.csv` and `vortex_events.csv`,
  including persistent same-charge IDs, periodic unwrapped positions,
  finite-difference velocities, observed ages, and new/lost events.
- `vortexTrackingMaxDisplacement` limits admissible frame-to-frame matches.
- A self-contained `scripts/time_average.ipynb` computes sample or time-weighted
  averages from saved instantaneous spectra/fluxes across restarts and exports
  ASCII tables and a PDF preview.

### Changed

- Restart metadata version two stores diagnostic sums, counts, cumulative
  steps, and vortex tracks in the atomic metadata commit. Version-one restarts
  remain readable and start a new averaging/tracking epoch.
- Output transaction version four includes the new CSV streams; interrupted
  writes roll back together with snapshots and spectral checkpoints.
- Vortex matching uses the smaller detection set as assignment rows, reuses
  scratch buffers, and compares squared distances without square roots.
- GitHub Actions covers CPU-only and MPI builds, including two- and three-rank
  regressions. GPU tests remain available on machines with CUDA runtime access.
- `params.txt`, the quickstart parameters, and the README document the new
  settings, outputs, compatibility rules, and tracking limitations.

### Fixed

- Use Open MPI 5/PRRTE oversubscription in GitHub Actions, replacing the
  obsolete Open MPI 4 setting. The previous setting did not permit the
  three-rank regression to start on a two-slot runner. An explicit three-rank,
  two-slot launch check now verifies this before configuration and build.

### Validation

- Reject negative or malformed unsigned counters and IDs in restart statistics.
- Compare small vortex matchings with exhaustive minimum-cost maximum matching.
- Test periodic crossings, reordered detections, new/lost identities, charge
  and displacement restrictions, and ID overflow.
- Check independent sampling against saved per-step references, unchanged
  numerical trajectories, cumulative averages through restarts, legacy restart
  compatibility, and recovery of all new CSV streams after interrupted writes.
- Validate notebook selection, unequal output intervals, invalid inputs, and
  ASCII exports. Backend integration tests cover CPU, MPI, and both CUDA paths.

Local validation on 2026-11-30: the release build succeeded, and all 21 tests
passed with `ctest --test-dir build/release --output-on-failure -j 4`, including
two- and three-rank MPI regressions and FP64/mixed-precision CUDA checks.
GitHub Actions for `e3ed426` passed the CPU-only job and 16 of 17 tests in the
MPI job. The remaining test failed at MPI allocation, before starting the
solver. Locally, three ranks on two allocated slots reproduce that failure
with the old setting and launch successfully with the PRRTE setting above.
The complete three-rank regression also passes under that two-slot restriction.
The updated workflow still requires a push and a new GitHub Actions run.
