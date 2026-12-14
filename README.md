# MERIT with coherence-weighted and nonlinear beamformers (fork)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25193787.svg)](https://doi.org/10.5281/zenodo.25193787)

This repository is a fork of [MERIT](https://github.com/EMFMed/MERIT)
(Apache License 2.0). It contains the code that accompanies the article

> M. A. Amanaf and N. A. Zen, "Clutter-limited tumour localisation in
> radar-based microwave breast imaging: a reproducible benchmark of
> coherence-weighted and nonlinear beamformers" (submitted).

## What this fork adds

| Addition | File(s) |
|---|---|
| p-th root delay-and-sum, `pDAS(p)` | `+merit/+beamformer/pDAS.m` |
| Phasor-coherence-factor DAS, `PCF_DAS(gamma)` | `+merit/+beamformer/PCF_DAS.m` |
| Coherence-factor-weighted DMAS, `CF_DMAS` | `+merit/+beamformer/CF_DMAS.m` |
| Minimum variance (Capon / ESMV), `MV` (experimental) | `+merit/+beamformer/MV.m` |
| Coherence factor helper | `+merit/+beamformer/coherence_factor.m` |
| Interface to the UM-BMID dataset (download, load, scan geometry) | `+umbmid/` |
| Unit test for the new beamformers | `+merit/+test/+from_list/+beamform/test_new_beamformers.m` |
| Fix: `SCR.m` and `SMR.m` called the wrong namespace (`merit.metrics`) | `+merit/+metric/` |

The new beamformers plug into `merit.beamform` exactly like the original
ones, e.g. `merit.beamform(signals, frequencies, points, delays, merit.beamformer.PCF_DAS(1))`.

## Reproducing the results of the article

Tested with MATLAB R2020b. `paper_figures.m` uses `boxplot` from the
Statistics and Machine Learning Toolbox; the other scripts need base MATLAB only.

1. **Multistatic phantom data (BRIGID example data shipped with MERIT).**
   Run `compare_beamformers.m`. It writes image slices and the SCR, SMR,
   FWHM and run-time table to `results/compare_B0_P3.*`.
2. **UM-BMID (200 monostatic scans with known tumour positions).**
   Run `umbmid.download('three')` once. It fetches the Gen-3 dataset from the
   public UM-BMID data folder (<https://github.com/UManitoba-BMS/UM-BMID>)
   into `../um_bmid/datasets`; the data are not redistributed here.
   Then run `umbmid_evaluate` twice: once as is (adipose-referenced) and once
   after setting `subtract_fib = true` in the workspace (tumour-isolated).
   Per-scan and summary CSV files are written to `results/`.
   Then run `umbmid_stats` for the paired significance tests (exact McNemar,
   Wilcoxon signed-rank, 95% Wilson intervals; base MATLAB only), which
   writes `results/umbmid_stats.csv`.
3. **Figures.** Run `paper_figures.m`; the figures are written to
   `results/figures/`. `umbmid_show_images.m` shows the reconstructed images
   of every beamformer.

The CSV files in `results/` are the exact numbers reported in the article.

## How to cite

Please cite the article above and the original MERIT paper (see below).
This code is archived on Zenodo. All versions (always resolves to the
latest): <https://doi.org/10.5281/zenodo.25193787>. Each release also has
its own version DOI, listed on that page.

---

# Microwave Radar-based Imaging Toolbox: Efficient Reconstruction Software

MERIT provides free software algorithms for Delay-and-Sum reconstruction of
microwave imaging signals in medical and industrial settings.
MERIT allows users to easily and configurably test different algorithms,
easily switching between time and frequency domain signal representations.
All inbuilt algorithms can be configured to run in parallel or on GPU without
changing the code.
Features include:
 - visualize signals: view and compare signals;
 - manage signals: reorder antenna numbering, exclude channels etc., limit to
    monostatic/bistatic signals etc.;
 - estimate propagation paths based on transmit and receive locations;
 - delay signals based on propagation paths through multiple media
    with dispersive dielectric properties;
 - image using a highly configurable and extensible set of beamforming
     algorithms such as delay-and-sum;
 - analyze resulting images using a variety of metrics such as
    signal-to-clutter and signal-to-mean ratios;
 - and visualize image results in two and three dimensions.

![example_3D_scan](/.showcase/example_3D_scan.png)

# Examples

MERIT is designed to make the imaging code short, clear and efficient. For
example, to create the 3D scan shown above:

```matlab
%% Load example data
frequencies = dlmread('example_data/frequencies.csv');
antenna_locations = dlmread('example_data/antenna_locations.csv');
channel_names = dlmread('example_data/channel_names.csv');

% Select the signal data from a range of different scans.
ph = "B0";
pl = 3;
[scan1, scan2] = load_example_scan(ph, pl);

% Perform rotation subtraction
signals = scan1-scan2;

%% Generate imaging domain
[points, axes_] = merit.domain.hemisphere(7e-2, resolution=2.5e-3);

%% Calculate delays
delays = merit.get_delay(channel_names, antenna_locations, ...
 relative_permittivity=8);

%% Perform imaging
img = abs(merit.beamform(signals, frequencies, points, delays, ...
        merit.beamformer.DAS));

%% Display 3D image
grid_ = merit.domain.img2grid(img, points, axes_{:});
merit.display.as_3D_scan(grid_);
```
In a few lines of code, radar-based images can be efficiently created.
MERIT allows the user to change the beamformer, imaging domain and other features easily and simply.
Functions are designed to accept options allowing the user to easily change the imaging procedure.

# Getting started

To try MERIT:

Follow the [Getting Started Guide](https://github.com/EMFMed/MERIT/wiki/Getting-Started) which shows, using a step-by-step guide, how to load, process, image and visualise microwave breast images. Bug reports, feature requests, or code or documentation contributions are welcome.

If you have found MERIT useful and publish your work, we would be grateful if you could cite us using:

D. O’Loughlin, M. A. Elahi, E. Porter, et al., "Open-source Software for Microwave Radar-based Image Reconstruction", Proceedings of the 12th European Conference on Antennas and Propagation (EuCAP), London, the UK, 9-13 April.

# Publications using MERIT

If you have used and cited MERIT, please consider adding your publication here (using the Github Issue Tracker: [how-to guide](https://help.github.com/articles/creating-an-issue/)).

Research publications which have used MERIT:

## Journal Publications

* [Sensitivity and Specificity Estimation Using Patient-Specific Microwave Imaging in Diverse Experimental Breast Phantoms](https://ieeexplore.ieee.org/abstract/document/8428660)

* [Microwave Breast Imaging: experimental tumour phantoms for the evaluation of new breast cancer diagnosis systems](http://iopscience.iop.org/article/10.1088/2057-1976/aaaaff/meta)

* [Parameter Search Algorithms for Microwave Radar-Based Breast Imaging: Focal Quality Metrics as Fitness Functions](http://www.mdpi.com/1424-8220/17/12/2823)

* [A 16‐modified antipodal Vivaldi antenna array for microwave‐based breast tumor imaging applications](https://onlinelibrary.wiley.com/doi/full/10.1002/mop.31873)

* [Low-Artifact Microwave Breast Imaging via Rapid Information Factor-Based Channel Pruning](https://ieeexplore.ieee.org/document/11616685)

## Conference Publications

* [Effects of Interpatient Variance on Microwave Breast Images: Experimental Evaluation](https://ieeexplore.ieee.org/abstract/document/8513673)

* [Evaluation of Experimental Microwave Radar-Based Images: Evaluation Criteria](https://ieeexplore.ieee.org/abstract/document/8608682)

# Changelog

The most recent version is 0.1.0.
Notable changes to MERIT are recorded in CHANGELOG.
The format is based on [Keep a Changelog](http://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](http://semver.org/spec/v2.0.0.html).

# License

MERIT is available under the [Apache 2.0 license](LICENSE.md) .
