# Master Research Compendium: Spatio-Temporal Dynamics of Canopy Moisture (NDMI) and Greenness (NDVI) in Manduwala Forest, Dehradun (2019–2026)

**Author:** Aditya Sharma  
**Study Location:** Manduwala, Western Dehradun Foothills, Uttarakhand, India (`~30.360°N, 77.930°E`, WGS84 / `EPSG:4326`)  
**Observation Period:** 2019–2026 (8 Annual Pre-Monsoon and Post-Monsoon Cycles)  
**Sample Structure:** 300 Permanent Sample Points (150 in Zone 1, 150 in Zone 2) = 2,400 Point-Year Observations  
**Document Purpose:** Complete, self-contained project record compiling all verified data, Google Earth Engine (GEE) preprocessing protocols, Python statistical diagnostics, quality-control audits, literature synthesis themes, methodological limitations, and the peer-review-ready manuscript text for NotebookLM integration and professor submission.

---

## 1. Executive Summary & Project Evolution

### 1.1 Research Motivation & Objective
Foothill forests in the western Himalaya (Doon Valley / Dehradun, Uttarakhand) sit at the intersection of seasonal monsoon hydro-climatic variability and peri-urban land-use pressure. This study investigates eight years (`2019–2026`) of pre-monsoon, post-monsoon, and net seasonal change ($\Delta = \text{post} - \text{pre}$) in canopy moisture (**Normalized Difference Moisture Index — NDMI**) and vegetation greenness (**Normalized Difference Vegetation Index — NDVI**) across two nested spatial zones in Manduwala, western Dehradun.

Rather than relying on unadjusted regression p-values or single-step exports, the workflow was systematically audited to test:
1. **Topographic confounding** (elevation, slope, northness, and eastness).
2. **Sub-zone land-cover purity** using $10\text{ m}$ European Space Agency (ESA) WorldCover (`lc_class` and distance to non-tree cover).
3. **Inter-annual seasonal timing consistency** across pre- and post-monsoon composite windows (`2019–2026`).
4. **Multiple-testing inflation** across $\text{Zone} \times \text{Year}$ interactions via Benjamini–Hochberg False Discovery Rate (`FDR`) correction.
5. **Annual rainfall pseudoreplication** across $N = 8$ years using crossed random intercepts (`point_id` and `year`).
6. **Residual spatial and temporal autocorrelation** via Global Moran's $I$ ($250\text{ m}$ inverse-distance weights) and within-point lag-1 autocorrelation ($\text{ACF}(1)$).
7. **Sensitivity to non-tree pixels** by re-estimating models on the $n = 286$ confirmed tree-cover points (`lc_class == 10`).

### 1.2 Chronological Development History
1. **Initial Spatial Delineation & Panel Construction:** Defined nested rectangular boundaries in WGS84 (`Zone 1` outer bounding box and `Zone 2` inner core box) around `30.360°N, 77.930°E`, sampling $300$ permanent points ($150$ per zone) across $2019$–$2026$ to form `Manduwala_Forest_Moisture_Enriched_2019_2026 (1).csv` ($2,400 \times 14$ table).
2. **Preliminary Mixed-Effects & Distributional Modelling:** Fitted `MixedLM` models with `point_id` random intercepts and topographic covariates, computed seasonal deltas ($\Delta\text{NDVI}$, $\Delta\text{NDMI}$), examined 10th-percentile (`P10`) lower-tail behavior, and generated initial trajectory, forest-plot, and rainfall-recovery figures.
3. **Quality-Control Audits (`MANDUWALA QC`):** Audited all $300$ coordinates against `ESA/WorldCover/v200` ($10\text{ m}$) to generate `Manduwala_Point_LandCover_QC.csv` and audited `COPERNICUS/S2_SR_HARMONIZED` pre- and post-monsoon scene counts and median acquisition dates across `2019–2026` (`Manduwala_Scene_Date_Audit_2019_2026.csv`).
4. **Statistical Refinement & Diagnostic Verification (`run_refinements.py`):** Executed lag-1 temporal residual autocorrelation, $250\text{ m}$ Global Moran's $I$ across all $48$ outcome-year cells (`spatial_autocorrelation_morans_i.csv`), Benjamini–Hochberg `FDR` on $\text{Zone} \times \text{Year}$ interactions (`zone_year_interactions_fdr.csv`), crossed random-effects (`point_id` + `year`) rainfall models (`rainfall_crossed_random_effects.csv`), and tree-cover-only ($n = 286$) sensitivity models (`sensitivity_tree_cover_286.csv`).
5. **Manuscript Assembly & Literature Synthesis:** Compiled verified tables, LaTeX/Word manuscript drafts, GEE preprocessing documentation, and literature synthesis themes for final NotebookLM cross-checking and submission to Prof. Bagchi.

---

## 2. Study Area & Sampling Geometry

### 2.1 Geographic Boundaries & Areas (WGS84 / `EPSG:4326`)
* **Study Centroid:** Manduwala, western Dehradun, Uttarakhand, India (`~30.360°N, 77.930°E`).
* **Zone 1 (Outer / Peri-Urban Frame):**
  * Latitude range: `30.352°N` to `30.368°N`
  * Longitude range: `77.915°E` to `77.945°E`
  * Polygon vertices (`[lon, lat]`): `[77.915, 30.352]`, `[77.945, 30.352]`, `[77.945, 30.368]`, `[77.915, 30.368]`
  * Spherical bounding area: `~5.1210 km²` (`~3.4140 km²` when expressed as a mutually exclusive outer ring subtracting Zone 2).
* **Zone 2 (Inner / Forest Core Frame):**
  * Latitude range: `30.356°N` to `30.364°N`
  * Longitude range: `77.920°E` to `77.940°E`
  * Polygon vertices (`[lon, lat]`): `[77.920, 30.356]`, `[77.940, 30.356]`, `[77.940, 30.364]`, `[77.920, 30.364]`
  * Spherical area: `~1.7070 km²`.

### 2.2 Spatial Point Distribution & Nearest-Neighbor Spacing
* **Total Sample Points:** $N = 300$ permanent locations ($150$ in Zone 1; $150$ in Zone 2), tracked annually across $8$ years (`2019–2026`) for $2,400$ total point-year records.
* **Nearest-Neighbor Distance Summary:**
  * Overall ($N = 300$): Mean = `72.66 m`, Median = `68.16 m`, Range = `8.62 m` to `227.64 m` (`290` point pairs separated by $\le 100\text{ m}$).
  * Within Zone 1 ($n = 150$): Mean = `89.19 m`.
  * Within Zone 2 ($n = 150$): Mean = `58.68 m`.

---

## 3. Satellite Datasets, Spectral Equations & Google Earth Engine Workflow

### 3.1 Verified Sensor & Auxiliary Dataset Specifications

| Component | Dataset / Product | GEE Collection ID | Spatial Resolution | Bands / Variables Used | Role in Study |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Optical Canopy Indices** | Copernicus Sentinel-2 Level-2A Surface Reflectance (Harmonized) | `COPERNICUS/S2_SR_HARMONIZED` | `10 m` (`B4`, `B8`), `20 m` (`B11`, `SCL`) | `B4` (Red, `665 nm`), `B8` (NIR, `842 nm`), `B11` (SWIR1, `1610 nm`), `SCL`, `QA60` | Pre-monsoon and post-monsoon median composites (`2019–2026`) for `NDVI` and `NDMI` |
| **Land-Cover Quality Control** | ESA WorldCover v200 (2021) | `ESA/WorldCover/v200` | `10 m` | `Map` (`lc_class`; Class `10` = Tree cover) | Land-cover purity screening (`286/300` tree-cover points) and distance to non-tree cover (`dist_non_tree_m`) |
| **Topographic Covariates** | NASA SRTM Digital Elevation Model (v3) | `USGS/SRTMGL1_003` | `30 m` (`1 arc-second`) | `elevation` (derived `slope_deg`, `northness`, `eastness`) | Terrain covariates standardized (`_z`) in mixed-effects models |
| **Monsoon Rainfall** | UCSB CHIRPS Daily Precipitation | `UCSB-CHG/CHIRPS/DAILY` | `0.05°` (`~5.5 km`) | `precipitation` (`mm/day`) | Cumulative June 1–September 30 monsoon rainfall (`monsoon_rain_mm`) |

### 3.2 Spectral Indices, Topographic Transforms & Seasonal Change Equations
1. **Spectral Indices:**
   $$\text{NDVI} = \frac{\text{B8} - \text{B4}}{\text{B8} + \text{B4}}, \qquad \text{NDMI} = \frac{\text{B8} - \text{B11}}{\text{B8} + \text{B11}}$$
   where surface reflectance bands are scaled by `0.0001`.
2. **Topographic Aspect Decomposition:**
   $$\text{northness} = \cos(\text{aspect}_{\text{rad}}), \qquad \text{eastness} = \sin(\text{aspect}_{\text{rad}})$$
3. **Net Seasonal Recovery / Change ($\Delta$):**
   $$\Delta\text{NDVI}_{i,t} = \text{post\_NDVI}_{i,t} - \text{pre\_NDVI}_{i,t}, \qquad \Delta\text{NDMI}_{i,t} = \text{post\_NDMI}_{i,t} - \text{pre\_NDMI}_{i,t}$$
4. **Standardization ($z$-scores):**
   For continuous predictors (`elevation`, `slope_deg`, `northness`, `eastness`, `monsoon_rain_mm`):
   $$z_x = \frac{x - \mu_x}{\sigma_x}$$

### 3.3 Cloud/Shadow Masking & GEE Extraction Logic
* **Scene Classification Layer (`SCL`) Filter:** Retained clear-sky surface classes—vegetation (`SCL = 4`), bare/not vegetated (`SCL = 5`), water (`SCL = 6`), and unclassified (`SCL = 7`)—while masking saturated/defective pixels (`1`), dark area pixels (`2`), cloud shadows (`3`), medium- and high-probability clouds (`8`, `9`), thin cirrus (`10`), and snow/ice (`11`).
* **Bitmask (`QA60`) & Scene-Level Filter:** Masked opaque clouds (`bit 10 == 0`) and cirrus (`bit 11 == 0`) in enriched extraction scripts, alongside `CLOUDY_PIXEL_PERCENTAGE < 20` in the `2019–2026` scene-date audit.
* **Primary Table Columns (`2,400` rows $\times$ `14` columns):** `point_id`, `zone`, `lat`, `lon`, `year`, `pre_NDMI`, `pre_NDVI`, `post_NDMI`, `post_NDVI`, `monsoon_rain_mm`, `elevation`, `slope_deg`, `northness`, `eastness`.

---

## 4. Complete Quality-Control Audits (`N = 300` Points, `2019–2026`)

### 4.1 ESA WorldCover (`10 m`) Land-Cover Purity Audit (`Manduwala_Point_LandCover_QC.csv`)
* **Overall Purity:** `286 / 300` points (`95.33%`) fall within ESA WorldCover tree cover (`lc_class = 10`); `14 / 300` points (`4.67%`) fall in non-tree classes.
* **Zone Breakdown:**
  * **Zone 1 ($n = 150$):** `138` tree cover (`92.00%`), `1` shrubland (`Class 20`, `0.67%`), `6` grassland (`Class 30`, `4.00%`), `4` cropland (`Class 40`, `2.67%`), `1` built-up (`Class 50`, `0.67%`). Tree-cover distance to non-tree pixel: mean = `621.97 m`, min = `10.00 m`, max = `1727.14 m`.
  * **Zone 2 ($n = 150$):** `148` tree cover (`98.67%`), `0` shrubland, `0` grassland, `0` cropland, `2` built-up (`Class 50`, `1.33%`). Tree-cover distance to non-tree pixel: mean = `911.00 m`, min = `72.11 m`, max = `1800.28 m`.

### 4.2 Seasonal Scene Count & Median Acquisition Date Audit (`Manduwala_Scene_Date_Audit_2019_2026.csv`)

| Year | Pre-Monsoon Scenes | Pre-Monsoon Median Date | Post-Monsoon Scenes | Post-Monsoon Median Date |
| :---: | :---: | :---: | :---: | :---: |
| **2019** | 18 | 2019-04-27 | 14 | 2019-10-27 |
| **2020** | 11 | 2020-05-04 | 22 | 2020-10-26 |
| **2021** | 17 | 2021-04-29 | 22 | 2021-10-31 |
| **2022** | 19 | 2022-04-24 | 19 | 2022-10-31 |
| **2023** | 11 | 2023-05-04 | 19 | 2023-10-31 |
| **2024** | 10 | 2024-05-15 | 23 | 2024-10-30 |
| **2025** | 23 | 2025-04-28 | 25 | 2025-11-06 |
| **2026** | 16 | 2026-05-04 | 23 | 2026-11-09 |

* **Key Audit Finding:** Pre-monsoon median dates stay consistently within late April to mid-May (`Apr 24`–`May 15`) with `10–23` scenes/year. Post-monsoon median dates stay within late October (`Oct 26`–`Oct 31`) during `2019–2024`, then shift roughly 1–2 weeks later into early November in `2025` (`Nov 6`) and `2026` (`Nov 9`).

---

## 5. Complete Statistical & Diagnostic Results (`run_refinements.py`)

### 5.1 Temporal Residual Autocorrelation (`ACF(1)`) & Point Random-Intercept Variance (`temporal_autocorrelation_lag1.csv`)

| Outcome | Point Random-Intercept Variance (`group_var`) | Lag-1 Residual Mean (`lag1_mean`) | Lag-1 Residual Median (`lag1_median`) |
| :--- | :---: | :---: | :---: |
| **`pre_NDVI`** | `0.010843` | `-0.232757` | `-0.284930` |
| **`post_NDVI`** | `0.009463` | `+0.078505` | `+0.081784` |
| **`pre_NDMI`** | `0.007200` | `-0.058652` | `-0.049211` |
| **`post_NDMI`** | `0.005875` | `+0.141327` | `+0.167280` |
| **`delta_NDVI`** | `0.001882` | `-0.163648` | `-0.202035` |
| **`delta_NDMI`** | `0.003261` | `-0.050048` | `-0.077859` |

### 5.2 Global Moran's $I$ Spatial Autocorrelation Within $250\text{ m}$ (`spatial_autocorrelation_morans_i.csv`)
Inverse Haversine distance weights within `250 m` (`0.25 km`) with `499` permutations across all `48` outcome-year combinations (`6 outcomes × 8 years`):

| Outcome | Min Moran's $I$ | Median Moran's $I$ | Mean Moran's $I$ | Max Moran's $I$ | Permutation $p$-value Range (`p_perm`) | Significant Cells ($p \le 0.05$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`pre_NDVI`** | `0.1725` (2023) | `0.2176` | `0.2305` | `0.3030` (2020) | `0.002` – `0.002` | `8 / 8` |
| **`post_NDVI`** | `0.0599` (2022) | `0.1782` | `0.1773` | `0.3480` (2026) | `0.002` – `0.028` | `8 / 8` |
| **`pre_NDMI`** | `0.1609` (2024) | `0.2721` | `0.2916` | `0.4066` (2019) | `0.002` – `0.002` | `8 / 8` |
| **`post_NDMI`** | `0.0903` (2024) | `0.2721` | `0.2836` | `0.4632` (2026) | `0.002` – `0.004` | `8 / 8` |
| **`delta_NDVI`** | `0.0603` (2019) | `0.2340` | `0.2344` | `0.3506` (2025) | `0.002` – `0.028` | `8 / 8` |
| **`delta_NDMI`** | `0.0963` (2024) | `0.2696` | `0.2501` | `0.3670` (2025) | `0.002` – `0.002` | `8 / 8` |

* **Key Spatial Finding:** Every single one of the `48/48` outcome-year cells exhibits statistically significant positive spatial autocorrelation (`Moran's I` ranging from `0.0599` to `0.4632`, all `p_perm <= 0.028`).

### 5.3 Benjamini–Hochberg FDR Multiple-Testing Results on $\text{Zone} \times \text{Year}$ Interactions (`zone_year_interactions_fdr.csv`)
Top 10 smallest raw $p$-values out of all `42` interaction terms (`6 outcomes × 7 non-reference years`):

| Outcome | Interaction Term | Coef ($\beta$) | 95% CI Lower | 95% CI Upper | Raw $p$ (`p_raw`) | BH-FDR $p$ (`p_fdr_bh`) | Survives FDR ($\alpha = 0.05$)? |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`pre_NDVI`** | `C(zone)[T.2]:C(year)[T.2024.0]` | `+0.018634` | `+0.007865` | `+0.029402` | `0.000695` | **`0.029199`** | **Yes** |
| **`delta_NDMI`** | `C(zone)[T.2]:C(year)[T.2026.0]` | `-0.018563` | `-0.031548` | `-0.005578` | `0.005079` | `0.106666` | No |
| **`pre_NDVI`** | `C(zone)[T.2]:C(year)[T.2025.0]` | `+0.014244` | `+0.003476` | `+0.025013` | `0.009527` | `0.133375` | No |
| **`post_NDVI`** | `C(zone)[T.2]:C(year)[T.2025.0]` | `+0.008959` | `+0.001431` | `+0.016487` | `0.019674` | `0.206580` | No |
| **`delta_NDVI`** | `C(zone)[T.2]:C(year)[T.2024.0]` | `-0.011917` | `-0.024345` | `+0.000510` | `0.060169` | `0.397305` | No |
| **`pre_NDMI`** | `C(zone)[T.2]:C(year)[T.2026.0]` | `+0.010089` | `-0.000666` | `+0.020845` | `0.065980` | `0.397305` | No |
| **`post_NDVI`** | `C(zone)[T.2]:C(year)[T.2022.0]` | `+0.007056` | `-0.000472` | `+0.014584` | `0.066218` | `0.397305` | No |
| **`post_NDVI`** | `C(zone)[T.2]:C(year)[T.2024.0]` | `+0.006716` | `-0.000812` | `+0.014244` | `0.080357` | `0.416692` | No |
| **`post_NDMI`** | `C(zone)[T.2]:C(year)[T.2026.0]` | `-0.008474` | `-0.018248` | `+0.001301` | `0.089291` | `0.416692` | No |
| **`pre_NDMI`** | `C(zone)[T.2]:C(year)[T.2025.0]` | `+0.008861` | `-0.001895` | `+0.019616` | `0.106372` | `0.446764` | No |

### 5.4 Crossed Random-Effects Rainfall Models (`point_id` + `year`, `rainfall_crossed_random_effects.csv`)
Fitted with `vc_formula={"point_id": "0 + C(point_id)", "year": "0 + C(year)" }` to eliminate annual rainfall pseudoreplication across $N = 2,400$ rows:

| Outcome | Term | Coef ($\beta$) | 95% CI Lower | 95% CI Upper | Crossed-RE $p$-value |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **`pre_NDVI`** | `C(zone)[T.2]` | `+0.018541` | `-0.005934` | `+0.043017` | `0.137611` |
| **`pre_NDVI`** | `rain_z` | `-0.017671` | `-0.043389` | `+0.008046` | `0.178062` |
| **`pre_NDVI`** | `C(zone)[T.2]:rain_z` | `+0.003619` | `+0.000908` | `+0.006330` | **`0.008894`** |
| **`post_NDVI`** | `C(zone)[T.2]` | `+0.010572` | `-0.012216` | `+0.033359` | `0.363192` |
| **`post_NDVI`** | `rain_z` | `-0.009153` | `-0.019452` | `+0.001146` | `0.081523` |
| **`post_NDVI`** | `C(zone)[T.2]:rain_z` | `+0.001732` | `-0.000159` | `+0.003623` | `0.072685` |
| **`pre_NDMI`** | `C(zone)[T.2]` | `+0.027441` | `+0.007430` | `+0.047452` | **`0.007195`** |
| **`pre_NDMI`** | `rain_z` | `-0.027353` | `-0.050106` | `-0.004599` | **`0.018468`** |
| **`pre_NDMI`** | `C(zone)[T.2]:rain_z` | `+0.002028` | `-0.000674` | `+0.004731` | `0.141213` |
| **`post_NDMI`** | `C(zone)[T.2]` | `+0.016901` | `-0.001176` | `+0.034977` | `0.066880` |
| **`post_NDMI`** | `rain_z` | `-0.022868` | `-0.040102` | `-0.005634` | **`0.009302`** |
| **`post_NDMI`** | `C(zone)[T.2]:rain_z` | `+0.000154` | `-0.002301` | `+0.002609` | `0.902308` |
| **`delta_NDVI`** | `C(zone)[T.2]` | `-0.007969` | `-0.018599` | `+0.002660` | `0.141705` |
| **`delta_NDVI`** | `rain_z` | `+0.008518` | `-0.022573` | `+0.039608` | `0.591286` |
| **`delta_NDVI`** | `C(zone)[T.2]:rain_z` | `-0.001887` | `-0.005010` | `+0.001236` | `0.236356` |
| **`delta_NDMI`** | `C(zone)[T.2]` | `-0.010540` | `-0.024294` | `+0.003214` | `0.133093` |
| **`delta_NDMI`** | `rain_z` | `+0.004484` | `-0.026670` | `+0.035639` | `0.777855` |
| **`delta_NDMI`** | `C(zone)[T.2]:rain_z` | `-0.001875` | `-0.005144` | `+0.001394` | `0.261010` |

### 5.5 Tree-Cover-Only Sensitivity Check (`lc_class == 10`, `n = 286` Points, `sensitivity_tree_cover_286.csv`)

| Outcome | Term | Coef (`n = 286` Tree Cover) | $p$-value (`n = 286`) | Interpretation |
| :--- | :--- | :---: | :---: | :--- |
| **`pre_NDVI`** | `C(zone)[T.2]` | `+0.017294` | `0.171493` | Non-significant zone difference |
| **`pre_NDVI`** | `elevation_z` | `+0.074694` | `7.17e-33` | Strong positive elevation effect |
| **`post_NDVI`** | `C(zone)[T.2]` | `+0.008355` | `0.477125` | Non-significant zone difference |
| **`post_NDVI`** | `elevation_z` | `+0.068585` | `3.90e-32` | Strong positive elevation effect |
| **`pre_NDMI`** | `C(zone)[T.2]` | `+0.026511` | **`0.010772`** | Significant higher interior `pre_NDMI` holds |
| **`pre_NDMI`** | `elevation_z` | `+0.049133` | `1.23e-21` | Strong positive elevation effect |
| **`post_NDMI`** | `C(zone)[T.2]` | `+0.016342` | `0.080620` | Marginally non-significant at $\alpha = 0.05$ |
| **`post_NDMI`** | `elevation_z` | `+0.055026` | `1.26e-32` | Strong positive elevation effect |
| **`delta_NDVI`** | `C(zone)[T.2]` | `-0.008939` | `0.112511` | Non-significant zone difference |
| **`delta_NDVI`** | `elevation_z` | `-0.006109` | `0.028306` | Slight negative elevation effect on $\Delta\text{NDVI}$ |
| **`delta_NDMI`** | `C(zone)[T.2]` | `-0.010169` | `0.162865` | Non-significant zone difference |
| **`delta_NDMI`** | `elevation_z` | `+0.005893` | `0.102026` | Non-significant elevation effect on $\Delta\text{NDMI}$ |

---

## 6. Literature Context & Methodological Anchor Themes

To situate this study accurately within Himalayan remote-sensing and ecological statistics literature (ensuring all external DOIs and page ranges are verified directly before final journal submission):
1. **Himalayan / Uttarakhand GEE Canopy & Moisture Monitoring:** Multi-year Sentinel-2 and Landsat studies in Uttarakhand and Indian dry/foothill forests demonstrate that short-wave infrared moisture indices (`NDMI`) detect dry-season canopy water stress earlier than `NDVI` alone, and highlight the necessity of harmonized surface reflectance (`COPERNICUS/S2_SR_HARMONIZED`) across multi-year panels.
2. **Edge–Interior Gradients & Doon Valley / Dehradun Terrain Context:** Pixel-level Sentinel-2 edge studies emphasize that coarse geometric boundaries approximate rather than directly measure physical distance to forest edges, while Dehradun / Doon Valley studies document strong elevational cooling/moisture buffering alongside peri-urban expansion.
3. **Statistical Rigor in Spatio-Temporal Remote Sensing:** Foundational ecological and statistical works—including Hurlbert (1984) on pseudoreplication, Laird & Ware (1982) and Bates et al. (2015) on linear mixed-effects models, Moran (1950) on spatial autocorrelation, Benjamini & Hochberg (1995) on False Discovery Rate (`FDR`) control, Wilks (2016) on field significance under spatial dependence, and Yue et al. (2002) on serial correlation—directly support our diagnostic framework.

---

## 7. Complete Inventory of Limitations & Uncertainties

1. **Nested Bounding-Box Zoning vs. True Edge Distance:** Zone 1 and Zone 2 are defined by WGS84 latitude/longitude rectangles rather than physical Euclidean distance buffers from mapped forest boundaries, and slight variations existed across iterative GEE script versions.
2. **Persistent Residual Spatial Autocorrelation:** Sample points average `72.66 m` apart (`58.68 m` in Zone 2), producing statistically significant positive Global Moran's $I$ ($0.0599$ to $0.4632$, $p_{\text{perm}} \le 0.028$) in all $48/48$ outcome-year cells; non-spatial `MixedLM` standard errors are therefore optimistic lower bounds.
3. **Sub-Zone Land-Cover Impurities (`14 / 300` Points):** Twelve Zone 1 points (`8.00%`) and two Zone 2 points (`1.33%`) fall in non-tree WorldCover classes, and some Zone 1 tree-cover points sit $10\text{ m}$ from non-tree pixels, which can influence lower-tail (`P10`) distributions even though mean fixed effects hold in the $n = 286$ tree-cover subset.
4. **Small Effective Sample Size for Monsoon Rainfall ($N = 8$ Years):** Even with `year` included as a crossed random effect (`0 + C(year)`), eight annual cycles (`2019–2026`) provide limited statistical power for climate-response attribution.
5. **Late-Autumn Median Date Shift (`2025–2026`):** Post-monsoon median composite dates shifted from October 26–31 (`2019–2024`) to November 6 (`2025`) and November 9 (`2026`), potentially overlapping early seasonal leaf senescence.
6. **Optimizer Boundary Warnings & Lag-1 Correlation:** Several `MixedLM` fits emitted parameter-boundary convergence warnings (`ConvergenceWarning: The MLE may be on the boundary of the parameter space`), and lag-1 temporal residual autocorrelation varied across outcomes (`-0.2328` to `+0.1413`).
7. **Optical Spectral Proxies Without Ground-Truth Validation:** `NDMI` and `NDVI` reflect surface canopy optical properties rather than direct leaf water potential, soil moisture, microclimate VPD, or field-verified anthropogenic disturbance.

---

## 8. Peer-Review-Ready Manuscript Structure & Core Text

### Title
**Spatio-Temporal Dynamics of Canopy Moisture (NDMI) and Greenness (NDVI) Across Nested Edge and Interior Zones in a Western Himalayan Foothill Forest, Dehradun (2019–2026)**

### Abstract
We evaluated eight-year (`2019–2026`) pre-monsoon, post-monsoon, and net seasonal change ($\Delta = \text{post} - \text{pre}$) patterns of canopy moisture (NDMI) and greenness (NDVI) across $N = 2{,}400$ point-year observations ($300$ permanent sample points; $150$ per zone) in Manduwala, western Dehradun, Uttarakhand, India (`30.360°N, 77.930°E`). Using Sentinel-2 Level-2A surface reflectance (`COPERNICUS/S2_SR_HARMONIZED`), SRTM topographic covariates (`USGS/SRTMGL1_003`), CHIRPS monsoon rainfall (`UCSB-CHG/CHIRPS/DAILY`), and $10\text{ m}$ ESA WorldCover (`ESA/WorldCover/v200`), we fitted linear mixed-effects models (`MixedLM`) alongside multiple-testing, spatial/temporal autocorrelation, and land-cover sensitivity checks. ESA WorldCover confirmed $286/300$ points ($95.33\%$) as tree cover ($92.00\%$ in Zone 1; $98.67\%$ in Zone 2), and seasonal median acquisition dates spanned April 24–May 15 (pre-monsoon) and October 26–November 9 (post-monsoon). In crossed random-effects rainfall models (`point_id` + `year`), the inner zone (Zone 2) maintained significantly higher pre-monsoon NDMI than the outer zone (Zone 1; $\beta = +0.027441$, $95\%$ CI $[0.007430, 0.047452]$, $p = 0.007195$), a finding preserved in the $n = 286$ tree-cover-only subset ($\beta = +0.026511$, $p = 0.010772$). Elevation positively influenced all four seasonal indices ($p < 10^{-20}$). After Benjamini–Hochberg False Discovery Rate (`FDR`) adjustment across $\text{Zone} \times \text{Year}$ interactions, only `pre_NDVI` in 2024 ($\beta = +0.018634$, $p_{\text{raw}} = 0.000695$, $p_{\text{FDR}} = 0.029199$) remained significant, and the $\text{Zone} \times \text{Rainfall}$ interaction for $\Delta\text{NDMI}$ was non-significant ($p = 0.261010$). Global Moran's $I$ within $250\text{ m}$ was positive across all $48/48$ outcome-year combinations ($I = 0.0599$–$0.4632$, $p_{\text{perm}} \le 0.028$), underscoring the importance of conservative statistical framing in multi-year local remote-sensing panels.

### Conclusion
Across $2{,}400$ point-year observations (`2019–2026`) in Manduwala, Dehradun, inner-zone forest stands exhibit higher pre-monsoon canopy moisture (`pre_NDMI`) than outer-zone stands after controlling for topography and land-cover purity, while elevation strongly structures both moisture and greenness indices. Simultaneously, Benjamini–Hochberg `FDR` correction, crossed random-effects rainfall modeling, and $250\text{ m}$ Moran's $I$ diagnostics demonstrate that apparent zone-by-year divergences and rainfall interactions must be interpreted cautiously. Pairing satellite time series with explicit spatial correlation modeling, verified external DOIs, and field-based microclimate and forest inventory measurements represents the clearest path forward.

---

## 9. NotebookLM Final Assembly Prompt

> Use this master compendium (`manduwala_master_research_compendium.md`) together with my uploaded CSVs, figures, and reference PDFs in this notebook to generate a clean, cohesive, peer-review-ready final manuscript draft for submission to my professor. Ensure every coordinate, sample count (`300` points, `2,400` point-years, `n = 286` tree-cover subset), GEE collection ID (`COPERNICUS/S2_SR_HARMONIZED`, `ESA/WorldCover/v200`, `USGS/SRTMGL1_003`, `UCSB-CHG/CHIRPS/DAILY`), statistical estimate, FDR-adjusted p-value, Moran's I range, and limitation matches the verified tables in this compendium exactly without inventing any external citations or DOIs.