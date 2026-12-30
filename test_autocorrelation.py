from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

base = Path(r"C:\Users\raval")
df = pd.read_csv(base / "Manduwala_Forest_Moisture_Enriched_2019_2026 (1).csv")
print("Columns in CSV:", df.columns.tolist())

def zscore(s):
    s = pd.to_numeric(s, errors="coerce")
    sd = s.std(ddof=0)
    return (s - s.mean()) / (sd if sd and sd > 0 else 1.0)

# Match elevation column if not already elevation_z
if "elevation_z" not in df.columns:
    for c in ["elevation_z", "elev_z", "elevation", "elevation_m", "elev", "dem"]:
        if c in df.columns:
            df["elevation_z"] = zscore(df[c])
            break

# Match slope column if not already slope_deg_z
if "slope_deg_z" not in df.columns:
    for c in ["slope_deg_z", "slope_z", "slope_deg", "slope"]:
        if c in df.columns:
            df["slope_deg_z"] = zscore(df[c])
            break

# Match or compute northness_z & eastness_z
if "northness_z" not in df.columns:
    if "northness" in df.columns:
        df["northness_z"] = zscore(df["northness"])
    else:
        for ac in ["aspect_deg", "aspect", "aspect_mean"]:
            if ac in df.columns:
                df["northness_z"] = zscore(np.cos(np.radians(pd.to_numeric(df[ac], errors="coerce"))))
                break

if "eastness_z" not in df.columns:
    if "eastness" in df.columns:
        df["eastness_z"] = zscore(df["eastness"])
    else:
        for ac in ["aspect_deg", "aspect", "aspect_mean"]:
            if ac in df.columns:
                df["eastness_z"] = zscore(np.sin(np.radians(pd.to_numeric(df[ac], errors="coerce"))))
                break

# Check which terms actually exist in df
terms = ["C(zone) * C(year)"]
for tc in ["elevation_z", "slope_deg_z", "northness_z", "eastness_z"]:
    if tc in df.columns:
        terms.append(tc)
    else:
        print(f"Warning: {tc} could not be matched/computed; omitting from formula.")

df["delta_NDVI"] = df["post_NDVI"] - df["pre_NDVI"]
df["delta_NDMI"] = df["post_NDMI"] - df["pre_NDMI"]

qc_candidates = [
    base / "Manduwala_Point_LandCover_QC.csv",
    base / "Downloads" / "Manduwala_Point_LandCover_QC.csv",
]
qc_path = next((p for p in qc_candidates if p.exists()), None)

if qc_path is not None and "lat" not in df.columns:
    qc = pd.read_csv(qc_path).sort_values(["zone", "system:index"]).reset_index(drop=True)
    pts = df[["point_id", "zone"]].drop_duplicates().sort_values(["zone", "point_id"]).reset_index(drop=True)
    if len(qc) == len(pts):
        pts["lat"] = qc["lat"].values
        pts["lon"] = qc["lon"].values
        pts["lc_class"] = qc["lc_class"].values
        df = df.merge(pts[["point_id", "lat", "lon", "lc_class"]], on="point_id", how="left")

def haversine_km(lats, lons):
    R = 6371.0
    lat_r = np.radians(lats)[:, None]
    lon_r = np.radians(lons)[:, None]
    dlat = lat_r - lat_r.T
    dlon = lon_r - lon_r.T
    a = np.sin(dlat / 2.0) ** 2 + np.cos(lat_r) * np.cos(lat_r.T) * np.sin(dlon / 2.0) ** 2
    return 2 * R * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))

def morans_i(values, W, n_perm=499, seed=42):
    x = np.asarray(values, dtype=float)
    z = x - np.mean(x)
    denom = np.sum(z ** 2)
    s0 = np.sum(W)
    if denom == 0 or s0 == 0:
        return np.nan, np.nan
    num = np.sum(W * np.outer(z, z))
    obs_i = (len(x) / s0) * (num / denom)
    rng = np.random.default_rng(seed)
    null_vals = np.empty(n_perm)
    for p in range(n_perm):
        zp = rng.permutation(z)
        null_vals[p] = (len(x) / s0) * (np.sum(W * np.outer(zp, zp)) / denom)
    p_val = (np.sum(np.abs(null_vals) >= abs(obs_i)) + 1) / (n_perm + 1)
    return float(obs_i), float(p_val)

outcomes = ["pre_NDVI", "post_NDVI", "pre_NDMI", "post_NDMI", "delta_NDVI", "delta_NDMI"]
formula_rhs = " + ".join(terms)
print("Using RHS formula:", formula_rhs)

spatial_rows = []
temporal_rows = []

for out in outcomes:
    mod = smf.mixedlm(f"{out} ~ {formula_rhs}", df, groups=df["point_id"]).fit(reml=False)
    df["resid"] = mod.resid

    df_sorted = df.sort_values(["point_id", "year"])
    lag1 = df_sorted.groupby("point_id")["resid"].apply(lambda s: s.autocorr(lag=1)).dropna()
    temporal_rows.append({
        "outcome": out,
        "group_var": float(mod.cov_re.iloc[0, 0]),
        "lag1_mean": float(lag1.mean()),
        "lag1_median": float(lag1.median()),
        "lag1_iqr": float(lag1.quantile(0.75) - lag1.quantile(0.25)),
    })

    if {"lat", "lon"}.issubset(df.columns):
        for yr, g in df.groupby("year"):
            g = g.dropna(subset=["lat", "lon", "resid"])
            d_km = haversine_km(g["lat"].values, g["lon"].values)
            W = np.where((d_km > 0) & (d_km <= 0.25), 1.0 / d_km, 0.0)
            np.fill_diagonal(W, 0.0)
            mi, p_mi = morans_i(g["resid"].values, W)
            spatial_rows.append({
                "outcome": out,
                "year": int(yr),
                "morans_I": mi,
                "p_perm": p_mi,
            })

(base / "manduwala_outputs").mkdir(exist_ok=True)
temp_df = pd.DataFrame(temporal_rows)
print("\n=== TEMPORAL AUTOCORRELATION (LAG-1 RESIDUALS BY POINT_ID) ===")
print(temp_df.to_string(index=False))
temp_df.to_csv(base / "manduwala_outputs" / "temporal_autocorrelation_lag1.csv", index=False)

if spatial_rows:
    spat_df = pd.DataFrame(spatial_rows)
    print("\n=== SPATIAL AUTOCORRELATION SUMMARY (MORAN'S I WITHIN 250m BY OUTCOME) ===")
    print(spat_df.groupby("outcome")[["morans_I", "p_perm"]].agg(["min", "median", "max"]))
    spat_df.to_csv(base / "manduwala_outputs" / "spatial_autocorrelation_morans_i.csv", index=False)
