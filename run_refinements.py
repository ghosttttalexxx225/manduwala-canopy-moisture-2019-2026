from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

base = Path(r"C:\Users\raval")
out_dir = base / "manduwala_outputs"
out_dir.mkdir(exist_ok=True)

df = pd.read_csv(base / "Manduwala_Forest_Moisture_Enriched_2019_2026 (1).csv")
print("Dataset shape:", df.shape)
print("Columns:", df.columns.tolist())

def zscore(s):
    s = pd.to_numeric(s, errors="coerce")
    sd = s.std(ddof=0)
    return (s - s.mean()) / (sd if sd and sd > 0 else 1.0)

# 1. Standardize terrain & rainfall columns flexibly
if "elevation_z" not in df.columns:
    for c in ["elevation", "elevation_m", "elev", "dem"]:
        if c in df.columns:
            df["elevation_z"] = zscore(df[c]); break

if "slope_deg_z" not in df.columns:
    for c in ["slope_deg", "slope", "slope_mean"]:
        if c in df.columns:
            df["slope_deg_z"] = zscore(df[c]); break

if "northness_z" not in df.columns:
    if "northness" in df.columns:
        df["northness_z"] = zscore(df["northness"])
    else:
        for ac in ["aspect_deg", "aspect", "aspect_mean"]:
            if ac in df.columns:
                rad = np.radians(pd.to_numeric(df[ac], errors="coerce"))
                df["northness_z"] = zscore(np.cos(rad))
                df["eastness_z"] = zscore(np.sin(rad))
                break

if "eastness_z" not in df.columns and "eastness" in df.columns:
    df["eastness_z"] = zscore(df["eastness"])

if "rain_z" not in df.columns:
    for rc in ["monsoon_rain_mm", "rain_mm", "rainfall_mm", "rainfall", "monsoon_rain"]:
        if rc in df.columns:
            df["rain_z"] = zscore(df[rc]); break

df["delta_NDVI"] = df["post_NDVI"] - df["pre_NDVI"]
df["delta_NDMI"] = df["post_NDMI"] - df["pre_NDMI"]

# 2. Link QC file (coordinates + ESA WorldCover lc_class) if present
qc_candidates = [base / "Manduwala_Point_LandCover_QC.csv", base / "Downloads" / "Manduwala_Point_LandCover_QC.csv"]
qc_path = next((p for p in qc_candidates if p.exists()), None)
if qc_path is not None and "lc_class" not in df.columns:
    qc = pd.read_csv(qc_path).sort_values(["zone", "system:index"]).reset_index(drop=True)
    pts = df[["point_id", "zone"]].drop_duplicates().sort_values(["zone", "point_id"]).reset_index(drop=True)
    if len(qc) == len(pts):
        pts["lat"] = qc["lat"].values
        pts["lon"] = qc["lon"].values
        pts["lc_class"] = qc["lc_class"].values
        df = df.merge(pts[["point_id", "lat", "lon", "lc_class"]], on="point_id", how="left")

covars = [c for c in ["elevation_z", "slope_deg_z", "northness_z", "eastness_z"] if c in df.columns]
covar_str = (" + " + " + ".join(covars)) if covars else ""
outcomes = ["pre_NDVI", "post_NDVI", "pre_NDMI", "post_NDMI", "delta_NDVI", "delta_NDMI"]

def haversine_km(lats, lons):
    R = 6371.0
    lat_r, lon_r = np.radians(lats)[:, None], np.radians(lons)[:, None]
    dlat, dlon = lat_r - lat_r.T, lon_r - lon_r.T
    a = np.sin(dlat / 2.0) ** 2 + np.cos(lat_r) * np.cos(lat_r.T) * np.sin(dlon / 2.0) ** 2
    return 2 * R * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))

def morans_i(values, W, n_perm=499, seed=42):
    x = np.asarray(values, dtype=float)
    z = x - np.mean(x)
    denom, s0 = np.sum(z ** 2), np.sum(W)
    if denom == 0 or s0 == 0:
        return np.nan, np.nan
    obs_i = (len(x) / s0) * (np.sum(W * np.outer(z, z)) / denom)
    rng = np.random.default_rng(seed)
    null_vals = np.array([(len(x) / s0) * (np.sum(W * np.outer(zp := rng.permutation(z), zp)) / denom) for _ in range(n_perm)])
    p_val = (np.sum(np.abs(null_vals) >= abs(obs_i)) + 1) / (n_perm + 1)
    return float(obs_i), float(p_val)

# 3. Spatial & Temporal Autocorrelation + Interaction FDR
temp_rows, spat_rows, inter_rows = [], [], []
for out in outcomes:
    mod = smf.mixedlm(f"{out} ~ C(zone) * C(year){covar_str}", df, groups=df["point_id"]).fit(reml=False)
    df["resid"] = mod.resid

    # Temporal lag-1
    df_s = df.sort_values(["point_id", "year"])
    lag1 = df_s.groupby("point_id")["resid"].apply(lambda s: s.autocorr(lag=1)).dropna()
    temp_rows.append({
        "outcome": out,
        "group_var": float(mod.cov_re.iloc[0, 0]),
        "lag1_mean": float(lag1.mean()),
        "lag1_median": float(lag1.median()),
    })

    # Collect C(zone)*C(year) interaction terms for Benjamini-Hochberg FDR
    ci = mod.conf_int()
    for term in mod.params.index:
        if "C(zone)" in term and "C(year)" in term:
            inter_rows.append({
                "outcome": out,
                "term": term,
                "coef": float(mod.params[term]),
                "ci_low": float(ci.loc[term, 0]),
                "ci_high": float(ci.loc[term, 1]),
                "p_raw": float(mod.pvalues[term]),
            })

    # Spatial Moran's I (within 250m)
    if {"lat", "lon"}.issubset(df.columns):
        for yr, g in df.groupby("year"):
            g = g.dropna(subset=["lat", "lon", "resid"])
            d_km = haversine_km(g["lat"].values, g["lon"].values)
            W = np.where((d_km > 0) & (d_km <= 0.25), 1.0 / d_km, 0.0)
            np.fill_diagonal(W, 0.0)
            mi, p_mi = morans_i(g["resid"].values, W)
            spat_rows.append({"outcome": out, "year": int(yr), "morans_I": mi, "p_perm": p_mi})

temp_df = pd.DataFrame(temp_rows)
temp_df.to_csv(out_dir / "temporal_autocorrelation_lag1.csv", index=False)
print("\n=== 1. TEMPORAL AUTOCORRELATION & GROUP VAR ===")
print(temp_df.to_string(index=False))

if spat_rows:
    spat_df = pd.DataFrame(spat_rows)
    spat_df.to_csv(out_dir / "spatial_autocorrelation_morans_i.csv", index=False)
    print("\n=== 2. SPATIAL MORAN'S I SUMMARY (250m) ===")
    print(spat_df.groupby("outcome")[["morans_I", "p_perm"]].agg(["min", "median", "max"]))

inter_df = pd.DataFrame(inter_rows)
inter_df["p_fdr_bh"] = multipletests(inter_df["p_raw"], method="fdr_bh")[1]
inter_df.to_csv(out_dir / "zone_year_interactions_fdr.csv", index=False)
print("\n=== 3. ZONE x YEAR INTERACTIONS (SMALLEST RAW P-VALUES + FDR) ===")
print(inter_df.sort_values("p_raw").head(10).to_string(index=False))

# 4. Rainfall model with crossed year random effect (fixing pseudoreplication)
if "rain_z" in df.columns:
    rain_rows = []
    df["all_group"] = 1
    for out in outcomes:
        m_rain = smf.mixedlm(
            f"{out} ~ C(zone) * rain_z{covar_str}",
            df,
            groups=df["all_group"],
            vc_formula={"point_id": "0 + C(point_id)", "year": "0 + C(year)"},
        ).fit(reml=False)
        ci_r = m_rain.conf_int()
        for term in ["C(zone)[T.2]", "rain_z", "C(zone)[T.2]:rain_z"]:
            if term in m_rain.params.index:
                rain_rows.append({
                    "outcome": out,
                    "term": term,
                    "coef": float(m_rain.params[term]),
                    "ci_low": float(ci_r.loc[term, 0]),
                    "ci_high": float(ci_r.loc[term, 1]),
                    "p_crossed_re": float(m_rain.pvalues[term]),
                })
    rain_df = pd.DataFrame(rain_rows)
    rain_df.to_csv(out_dir / "rainfall_crossed_random_effects.csv", index=False)
    print("\n=== 4. RAINFALL MODEL WITH YEAR RANDOM EFFECT (NO PSEUDOREPLICATION) ===")
    print(rain_df.to_string(index=False))

# 5. Tree-cover-only sensitivity check (lc_class == 10, n = 286)
if "lc_class" in df.columns:
    df_tree = df[df["lc_class"] == 10].copy()
    sens_rows = []
    for out in outcomes:
        m_t = smf.mixedlm(f"{out} ~ C(zone) + C(year){covar_str}", df_tree, groups=df_tree["point_id"]).fit(reml=False)
        for term in ["C(zone)[T.2]", "elevation_z", "C(year)[T.2024]", "C(year)[T.2025]", "C(year)[T.2026]"]:
            if term in m_t.params.index:
                sens_rows.append({
                    "outcome": out,
                    "term": term,
                    "coef_tree286": float(m_t.params[term]),
                    "p_tree286": float(m_t.pvalues[term]),
                })
    sens_df = pd.DataFrame(sens_rows)
    sens_df.to_csv(out_dir / "sensitivity_tree_cover_286.csv", index=False)
    print("\n=== 5. TREE-COVER ONLY SENSITIVITY (n = 286 POINTS) ===")
    print(sens_df.to_string(index=False))
