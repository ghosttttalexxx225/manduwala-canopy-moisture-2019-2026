
# Manduwala Canopy Moisture Stress & Recovery (2019–2026)

Quantitative analysis of intra-annual canopy moisture stress and post-monsoon recovery dynamics in the peri-urban foothill forests of **Manduwala, western Dehradun, Uttarakhand (India)** using multi-year Sentinel-2 time series (2019–2026) and statistical mixed-effects modelling.

> **Status:** Manuscript in preparation. Full draft text is withheld pending journal submission; this repository provides the downstream analysis code, statistical summaries, and figures.

---

## Repository Contents

### Python Analysis Scripts
* `analysis.py` — Core exploratory and statistical pipeline.
* `interactions_and_plots.py` — Zone × year interaction models and visualisations.
* `run_refinements.py` — Model refinements and sensitivity checks.
* `test_autocorrelation.py` — Spatial (Moran's *I*) and temporal (lag-1) autocorrelation diagnostics.
* `make_manuscript_figures.py` — Generates publication-ready multi-panel figures.

### Data & Outputs
* `Manduwala_Forest_Moisture_2019_2026.csv` & `Manduwala_Forest_Moisture_Enriched_2019_2026 (1).csv` — Extracted time-series summary tables.
* `manduwala_results.txt` — High-level text summary of statistical outputs.
* `manduwala_outputs/`
  * `manduwala_gee_preprocessing.md` — Documentation of the Google Earth Engine (GEE) preprocessing workflow.
  * `mixedlm_coefficients.csv` & `mixedlm_full_report.txt` — Linear mixed-effects model (MixedLM) results.
  * `interaction_models_coefficients.csv` & `zone_year_interactions_fdr.csv` — Interaction effects with FDR correction.
  * `spatial_autocorrelation_morans_i.csv` & `temporal_autocorrelation_lag1.csv` — Autocorrelation test results.
  * `rainfall_crossed_random_effects.csv` & `sensitivity_tree_cover_286.csv` — Rainfall random-effects and tree-cover sensitivity outputs.
  * Figures: canopy trajectories, MixedLM forest plot, rainfall recovery delta, and pre/post-monsoon NDMI/NDVI boxplots.

---

## Methods Overview
1. **Remote Sensing Preprocessing (Google Earth Engine):** Sentinel-2 surface reflectance imagery clipped to the Manduwala forest boundary (2019–2026) to derive canopy moisture (NDMI) and greenness (NDVI) indices across seasons.
2. **Statistical Modelling (Python):** Linear mixed-effects models (`MixedLM`), zone-by-year interaction tests with false discovery rate (FDR) correction, and explicit checks for spatial and temporal autocorrelation to avoid misleading random-split inference.

---

## Author
**Aditya Sharma**  
B.Sc. Forestry (2024–2028), Dolphin (PG) Institute of Biomedical and Natural Sciences, Dehradun, India  
GitHub: [@ghosttttalexxx225](https://github.com/ghosttttalexxx225)
