from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

base_dir = Path(r"C:\Users\raval")
data_path = base_dir / "Manduwala_Forest_Moisture_Enriched_2019_2026 (1).csv"
out_dir = base_dir / "manduwala_outputs"
out_dir.mkdir(exist_ok=True)

df = pd.read_csv(data_path)
df["point_id"] = df["point_id"].astype(str)
df["zone"] = df["zone"].astype(int)
df["year"] = df["year"].astype(int)
df["delta_NDVI"] = df["post_NDVI"] - df["pre_NDVI"]
df["delta_NDMI"] = df["post_NDMI"] - df["pre_NDMI"]

for col in ["elevation", "slope_deg", "northness", "eastness"]:
    s = df[col].std()
    df[f"{col}_z"] = (df[col] - df[col].mean()) / s if s > 0 else 0.0

df["year_c"] = df["year"] - df["year"].mean()
rain_std = df["monsoon_rain_mm"].std()
df["rain_z"] = (
    (df["monsoon_rain_mm"] - df["monsoon_rain_mm"].mean()) / rain_std
    if rain_std > 0 else 0.0
)

terrain = "elevation_z + slope_deg_z + northness_z + eastness_z"
int_rows = []
int_report = []

for outcome in ["post_NDMI", "post_NDVI", "pre_NDMI", "delta_NDMI"]:
    formula = f"{outcome} ~ C(zone) * C(year) + {terrain}"
    res = None
    for opt in ["lbfgs", "powell", "cg"]:
        m = smf.mixedlm(formula, data=df, groups=df["point_id"])
        r = m.fit(method=opt, reml=False, maxiter=600)
        if r.converged and not np.isnan(r.bse).any():
            res = r
            break
    if res is None:
        res = r

    header = f"\n=== {outcome} [C(zone)*C(year)] | converged={res.converged} ===\n"
    txt = res.summary().as_text()
    print(header + txt)
    int_report.append(header + txt)

    ci = res.conf_int()
    for term in res.fe_params.index:
        int_rows.append({
            "model": "zone_by_year",
            "outcome": outcome,
            "term": term,
            "coef": round(float(res.fe_params[term]), 5),
            "std_err": round(float(res.bse_fe[term]), 5),
            "z_value": round(float(res.tvalues[term]), 3),
            "p_value": round(float(res.pvalues[term]), 5),
            "ci_low": round(float(ci.loc[term, 0]), 5),
            "ci_high": round(float(ci.loc[term, 1]), 5),
            "converged": bool(res.converged),
        })

for outcome in ["post_NDMI", "post_NDVI", "delta_NDMI"]:
    formula = f"{outcome} ~ C(zone) * rain_z + year_c + {terrain}"
    m = smf.mixedlm(formula, data=df, groups=df["point_id"])
    res = m.fit(method="lbfgs", reml=False, maxiter=600)
    header = f"\n=== {outcome} [C(zone)*rain_z + year_c] | converged={res.converged} ===\n"
    txt = res.summary().as_text()
    print(header + txt)
    int_report.append(header + txt)

    ci = res.conf_int()
    for term in res.fe_params.index:
        int_rows.append({
            "model": "zone_by_rain",
            "outcome": outcome,
            "term": term,
            "coef": round(float(res.fe_params[term]), 5),
            "std_err": round(float(res.bse_fe[term]), 5),
            "z_value": round(float(res.tvalues[term]), 3),
            "p_value": round(float(res.pvalues[term]), 5),
            "ci_low": round(float(ci.loc[term, 0]), 5),
            "ci_high": round(float(ci.loc[term, 1]), 5),
            "converged": bool(res.converged),
        })

(out_dir / "interaction_models_report.txt").write_text("\n".join(int_report), encoding="utf-8")
pd.DataFrame(int_rows).to_csv(out_dir / "interaction_models_coefficients.csv", index=False)

fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
metrics = [
    ("pre_NDMI", "Pre-monsoon NDMI"),
    ("post_NDMI", "Post-monsoon NDMI"),
    ("pre_NDVI", "Pre-monsoon NDVI"),
    ("post_NDVI", "Post-monsoon NDVI"),
]

colors = {1: "#d95f02", 2: "#1b9e77"}
labels = {1: "Zone 1 (Edge)", 2: "Zone 2 (Interior)"}

for ax, (col, title) in zip(axes.flat, metrics):
    for z in [1, 2]:
        grp = df[df["zone"] == z].groupby("year")[col]
        mean_s = grp.mean()
        p10_s = grp.quantile(0.10)
        ax.plot(mean_s.index, mean_s.values, marker="o", linewidth=2, color=colors[z], label=f"{labels[z]} Mean")
        ax.plot(p10_s.index, p10_s.values, linestyle="--", linewidth=1.3, color=colors[z], alpha=0.75, label=f"{labels[z]} P10")
    ax.set_title(title)
    ax.set_ylabel(col)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(frameon=False, fontsize=8, ncol=2)

axes[1, 0].set_xlabel("Year")
axes[1, 1].set_xlabel("Year")
plt.tight_layout()
plt.savefig(out_dir / "zone_trajectories_2019_2026.png", dpi=300)
plt.close()

print(f"\nSaved interaction outputs and 300-dpi figure to: {out_dir}")
