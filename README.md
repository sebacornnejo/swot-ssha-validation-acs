# Analysis Code — *On the Accuracy of SWOT Sea Surface Height Over a Wide Macrotidal Shelf: A Case Study on the Argentine Continental Shelf*

**Authors:** Cornejo-Guzmán S.E., Saraceno M., Ruiz-Etcheverry L.A., Birol F., Lyard F.

**Journal:** *Earth and Space Science* (AGU), revised manuscript (R1).

---

## Overview

This repository contains the scripts used in the manuscript above to validate SWOT L3 sea surface height over the Argentine Continental Shelf against five in situ records located under pass 007 during the 1-day CalVal phase. The analysis covers:

- the assessment of five tide models (FES2022b, TPXO10-atlas-v2, EOT20, GOT5.5, and the regional MSAS) against in situ harmonic constituents;
- the intercomparison of inverse-barometer (IB) references built from different atmospheric pressure products;
- the cross-spectral assessment (coherence, phase lag, variance ratio) of five dynamic atmospheric correction (DAC) products against a common ERA5-MSLP IB reference, on both the SWOT and the in situ sides;
- the spatiotemporal characterization of coastal trapped waves (Hovmöller diagrams, Lomb-Scargle spectral analysis, phase velocities) in the 2–10-day band;
- the validation of SWOT-derived geostrophic velocities against a bottom-mounted Aquadopp current profiler.

The repository combines **MATLAB** scripts (validation statistics, cross-spectral analysis, Hovmöller/spectral analysis, figure generation) and **Python** scripts (tidal constituent extraction and prediction, and the SWOT–ADCP computation engine).

---

## Repository Contents

### `figures/` — manuscript figures

Each script saves its figure under the same name as the manuscript figure it produces (`Fig01.png` … `Fig08.png`, `FigS1.png` … `FigS3.png`; `Fig05.m` saves its three panels as `Fig05a/b/c`). Scripts named `FigS*_SI.m` generate the Supporting Information (SI) figures. File names follow the numbering of the originally submitted manuscript; see [Figure and table map (revised manuscript, R1)](#figure-and-table-map-revised-manuscript-r1) for the numbering of the revised manuscript.

| File | Description |
|---|---|
| `Fig01.m` | Study-area map: SWOT passes 007/022 swaths and conventional altimetry SLA over the Southwestern Atlantic, with the in situ stations and the 200-m isobath. |
| `Fig02.m` | Total Root Sum Square (RSS) misfit of the five tide models against in situ constituents (pyFES harmonic analysis), grouped bar chart per station plus summary table. |
| `Fig03.m` | Skill of the inverse-barometer series built from different pressure products (ERA5 MSLP, CFSv2, ECMWF IFS HRES, ERA5 sp) against the SWOT L2 IB reference: correlation, RMSE, centred RMSD, and variability ratio per station. |
| `Fig04.m` | Cross-spectral synthesis of SWOT vs in situ SSHA per correction: mean squared coherence (2–10 d), coherence-weighted phase lag, and variance ratio. |
| `Fig05.m` | R² bubble maps of SWOT vs in situ SSHA: (a) no correction, (b) tide + IB, (c) the five DAC products per station. |
| `Fig06.m` | Latitude–time Hovmöller of high-pass-filtered SSHA (IB-only) with coastal-trapped-wave phase-velocity estimates; manual axes/date-tick layout. |
| `Fig07.m` | Same pipeline as `Fig06.m` in a two-panel subplot layout, with extended per-latitude Lomb-Scargle diagnostics (peak-rank medians and spectral energy partition) printed to the console. |
| `Fig08.m` | SWOT-derived geostrophic velocities vs Aquadopp currents under the tide + IB correction: time series and spatial/temporal-filter sensitivity (plots the output of `compute_swot_adcp_inputs.py`). |
| `FigS1_SI.m` | Supporting Information Figure S1. Cross-spectral assessment of the five DACs against the ERA5-MSLP IB reference per station: coherence of the correction difference, weighted phase lag, and fractional variance reduction (in situ and SWOT sides). |
| `FigS2_SI.m` | Supporting Information Figure S2. Hovmöller diagrams of DAC-corrected SSHA (six panels: IB-only plus five DACs) showing the degradation of the coastal-trapped-wave signal. |
| `FigS3_SI.m` | Supporting Information Figure S3. Counterpart of `Fig08.m` under the tide + full DAC correction, same axes for direct contrast. |
| `compute_swot_insitu_stats.m` | SWOT vs in situ SSHA validation statistics: variance-based quality control, common-period centring, and per-DAC r / RMSE / R² (the R² values plotted in `Fig05.m`), plus per-station SSHA comparison time series and a statistics summary table. |
| `compute_swot_adcp_inputs.py` | Computation engine for `Fig08.m`/`FigS3_SI.m`: ADCP tide removal (pyFES), Ekman-depth estimate from ERA5 winds, barotropic reference velocity, and the spatial × temporal × barotropic-fraction sweep against SWOT geostrophic velocities. Exports a `.mat` file consumed by the MATLAB plotting scripts. |

### `tides/` — tidal constituent extraction and prediction

| File | Description |
|---|---|
| `extract_insitu_harmonics_pyfes.py` | Harmonic analysis of the in situ SSH time series using **pyFES** to extract tidal constituents at each station. |
| `tidesFES2022bconstituents.py` | Extracts tidal constituents (amplitude and phase) from the **FES2022b** global model at each station using **pyTMD**. |
| `tidesTPXO10v2constituents.py` | Extracts constituents from the **TPXO10-atlas-v2** model using **pyTMD**. |
| `tidesEOT20constituents.py` | Extracts constituents from the **EOT20** global ocean tide model using **pyTMD**. |
| `tidesGOT55constituents.py` | Extracts constituents from **GOT5.5**, combining ocean and load tides via complex addition. |
| `tidesfromFES2022b.py` | Generates high-resolution (1-minute) tidal elevation time series for each station over the SWOT CalVal period using **FES2022b** via **pyTMD**. |

### `revision_R1/` — scripts added for the revised manuscript (R1)

Scripts that produce the figures and tables added or changed during the revision. They keep the names used in the revision analyses; only their path lines were adapted (marked `[repo]`). Run them from the data root (the folder that holds the input files); outputs are written to `./output`, `./figures` and `./tables` under that folder. The element produced by each script is listed in the map below.

---

## Figure and table map (revised manuscript, R1)

| Revised element | Script(s) | Notes |
|---|---|---|
| Fig. 1 | `figures/Fig01.m` | Unchanged. |
| Fig. 2 | `figures/Fig02.m` | Standard RSS misfit, √(Σ_c RMS_c²). |
| Fig. 3 | `figures/Fig03.m` | Unchanged. |
| Fig. 4 | `figures/Fig04.m` | Unchanged. |
| Fig. 5 | `figures/Fig05.m`, `figures/compute_swot_insitu_stats.m` | Unchanged. |
| Fig. 6 (new) | `revision_R1/M2_FigA1_regenerate.m` | Dynamic component of the DAC (η_dyn): coherence and weighted lag in the 2–10 day band, and FVR, for the in situ and SWOT records. Formerly Fig. S1 (`figures/FigS1_SI.m`, kept as the script of the submitted figure); regenerated with the IB and DAC series paired by the nearest overpass within ±1 h. Saves `figures/FigDYN_dynamic_component.png/.pdf` and `output/FigA1_asymmetry_corrected_pairing.xlsx`. |
| Fig. 7 | `figures/Fig06.m` (submitted Fig. 6) | Hovmöller of SSHA, IB only. `figures/Fig07.m` is an alternative two-panel layout of the same analysis. |
| Fig. 8 | — | Aquadopp profiles (submitted Fig. 7). |
| Fig. 9 | `figures/Fig08.m` (submitted Fig. 8), `figures/compute_swot_adcp_inputs.py` | Geostrophic velocities vs Aquadopp, IB only. |
| Table A1 | `revision_R1/M2_FVR_reproduce.m` | FVR at San Matías: mode `tol_1h`, columns `FVR_pct` (full residual series) and `FVRband_2_10d_pct` (2–10 day band); mode `tol_noJun`, column `FVR_pct` (8–11 June 2023 excluded). Mode `v5_exact` reproduces the submitted values. Writes `output/M2_FVR_reproduce.xlsx/.txt`. |
| Fig. B1 | `figures/FigS2_SI.m` (submitted Fig. S2) | Hovmöller with IB only and the five DACs. |
| Fig. C1 (new) | — | Geostrophic velocities vs Aquadopp, DAC-Trad. |
| Fig. C2 | `figures/FigS3_SI.m` (submitted Fig. S3), `figures/compute_swot_adcp_inputs.py` | Same as Fig. 9 with DAC-SIROCCO. |
| Table S1 | — | Unchanged from the submitted SI. |
| Text S1, Figure S1, Table S2 | `revision_R1/R1_2_misfit_byConstituent.m` | Per-constituent RMS misfit of the five tide models at the five stations, and RSS of each constituent over the stations. Runs read-only copies of `evalTidesModes_<station>_05_07.m` (in the data root) and checks the result against Fig. 2. Saves `figures/FigS_RMSmisfit_byConstituent.pdf/.png` and `tables/R1_2_misfit_byConstituent.xlsx/.txt/.mat`. |
| Table S3 | `revision_R1/R17_coherence_CI.m` → `revision_R1/R17b_methods_comparison.m` → `revision_R1/R17d_TableS_coherence_CI.m` | Band-averaged (2–10 d) coherence of Fig. 4a with analytical 95% confidence intervals; asterisks from the paired Monte Carlo bootstrap of 30-day windows; chance level from random-phase surrogates. Run in this order (`R17b` reads `output/R17_results.mat`; `R17d` reads `output/R17b_results.mat`). Writes `tables/TableS_coherence_CI.xlsx/.md`. |
| Text S2, Figure S2 | `revision_R1/R22_FigS_insitu_alias.m`, `revision_R1/R22_verify_sampling_claims.py`, `revision_R1/R22_pass_timing.py` | Figure S2: spectra of the continuous in situ records and arrival lags of the 2–10 day signal (reads `output/Spectra_series_and_PSD.mat`, version `V1_TidesOnly`). Text S2: valid passes, revisit intervals, spectral window of the overpass times, phase advance and the 19 crest pairs behind the phase speed (`R22_verify_sampling_claims.py`, which reads the crest pairs from `figures/Fig06.m`), and the sweep time of one pass (`R22_pass_timing.py`). |

<!-- TODO(R1): Fig. 2 — add the final layout/labels script (Reviewer2/Minor/10_StandardFormulas/R1_labels/R_recompute_Fig2_RSS_labels.m) and point this row to it. -->
<!-- TODO(R1): Fig. 8 — no script for the Aquadopp profiles in the repository (also missing in the submitted version). -->
<!-- TODO(R1): Fig. B1 — re-exported with new labels (Minor/04a); update the row if the labels script replaces figures/FigS2_SI.m. -->
<!-- TODO(R1): Figs. C1/C2 — add the scripts from Reviewer2/Major/07_GeostrophicValidation_Optimization/R1_FigC1_C2/ and update both rows. -->
<!-- TODO(R1): Table S1 — confirm the generating script, if any. -->
<!-- TODO(R1): Figure S2 / Text S2 — output/Spectra_series_and_PSD.mat comes from Reviewer2/Major/05_Poli2025_Positioning/FrequencySpectra_InSitu_SWOT/Spectra_InSitu_SWOT_FES2022b_TidesOnly_vs_TidesIB.m (not added; author decision pending). -->
<!-- TODO(R1): Text S1/Figure S1/Table S2 — evalTidesModes_<station>_05_07.m are not in the repository (author decision pending). -->

---

## Dependencies

### Python
- [`pyFES`](https://github.com/CNES/aviso-fes) — harmonic analysis and tide removal
- [`pyTMD`](https://github.com/tsutterley/pyTMD) — tidal model extraction and prediction
- `numpy`, `pandas`, `scipy`, `xarray`
- `tqdm` (optional, progress bars)
- `h5py` (`revision_R1/` scripts that read MATLAB v7.3 files)

### MATLAB
- MATLAB R2021b or later (Signal Processing Toolbox for `filtfilt`, `butter`, `mscohere`, `cpsd`)
- [`m_map`](https://www.eoas.ubc.ca/~rich/map.html) mapping toolbox (map figures)
- Statistics and Machine Learning Toolbox (`corr`, `tinv`, `prctile`; `revision_R1/` scripts)
- `pdftoppm` (poppler) on the system path (`revision_R1/R1_2_misfit_byConstituent.m` rasterizes its PDF figure)

### Tidal model files (not included)
The following model directories must be provided locally:

| Model | Directory |
|---|---|
| FES2022b | `tide_models/fes2022b/` |
| TPXO10-atlas-v2 | `tide_models/` |
| EOT20 | `tide_models/` |
| GOT5.5 | `tide_models/GOT5.5/` |

Input data (SWOT L3 swaths, in situ series, ADCP, ERA5 fields) are not distributed with this repository; see the Open Research section of the manuscript for the data sources.

---

## Stations

All scripts operate on the five in situ stations used in the study:

| Station | Longitude | Latitude |
|---|---|---|
| Carina | 67.22° W | 52.76° S |
| Vega-Pleyade | 67.75° W | 53.30° S |
| Lander | 66.67° W | 52.14° S |
| Puerto Deseado | 65.92° W | 47.75° S |
| San Matías (SBE26) | 63.78° W | 41.18° S |

---

## License

Scripts are provided for reproducibility purposes. Please cite the associated manuscript if you use this code.
