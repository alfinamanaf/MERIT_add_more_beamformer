# Changelog
Notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](http://semver.org/spec/v2.0.0.html).

## [1.1.1] - 2026-12-14

### Added

- `umbmid_stats.m`: paired significance tests of the UM-BMID results (exact
  McNemar test of hit rates, Wilcoxon signed-rank test of localisation
  errors, 95% Wilson confidence intervals), base MATLAB only, writing
  `results/umbmid_stats.csv`.

### Changed

- Article title updated in README, CHANGELOG and Zenodo metadata.

## [1.1.0] - 2026-12-14

Fork by M. A. Amanaf and N. A. Zen (Telkom University) accompanying the
article "Coherence-weighted and nonlinear beamformers for radar-based
microwave breast imaging: A review and benchmark on experimental phantom
data". See NOTICE for the relation to the original MERIT.

### Added

- Beamformers: `pDAS(p)` (p-th root DAS), `PCF_DAS(gamma)` (phasor
  coherence factor), `CF_DMAS` (DMAS weighted by a bounded coherence
  factor), `MV` (Capon / ESMV, experimental).
- `merit.beamformer.coherence_factor` helper.
- Test `+merit/+test/+from_list/+beamform/test_new_beamformers.m`.
- Script `compare_beamformers.m` (R2020b-compatible) writing to `results/`.
- `umbmid_evaluate.m`: `subtract_fib = true` evaluates tumour scans minus
  their fibroglandular reference (oracle upper bound), tag `_fib` (2026-12-06).
- `paper_figures.m`: English figures for the paper in `results/figures/`
  (geometry, BRIGID, UM-BMID raw/isolated, error box plots) and detection AUC
  (`results/umbmid_three_adi_auc.csv`) (2026-12-06).

### Fixed

- `SCR.m` and `SMR.m` called `merit.metrics.FWHM`; the namespace is
  `merit.metric`.

## [1.0.1] - 2024-08-20

### Added

- Added back expand2.m (needed to complete tests)

### Changed

- Cleaner getting_started.m
- Renamed "beamformers" to "beamformer"
- Moved imaging_domain from "+beamform" to "+process"
- Renamed imaging_domain.m to get_points.m
- Renamed get_delays.m to get_delay.m
- Moved "get_delay.m" from "+beamform" to one level above ("+merit")
- Moved "+windows" from "+beamform" to "+process"
- Moved all files from "+utility/" to "+process/"
- Updated TODO list
- Updated example code in README.md

### Removed

- Deleted "+beamform/"
- Deleted "+utilities/"

## [1.0.0] - 2024-08-15

### Added

- TODO list
- Example dataset from BRIGID (w/ example scripts to load and use).
- Ability to load and use Tyson Reimer's data from UM-BMID w/ example script.
- Functions to measure performance (w/ example script)
- Function to display the 3D scan

### Changed

- Renamed multiple functions and namespaces
- Moved some functions to different namespaces

### Removed

- Unused functions (expand2.m)

