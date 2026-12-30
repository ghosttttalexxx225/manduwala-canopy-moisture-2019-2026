from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# 1. Paths & publication styling
base_dir = Path(r"C:\Users\raval")
data_path = base_dir / "Manduwala_Forest_Moisture_Enriched_2019_2026 (1).csv"
out_dir = base_dir / "manduwala_outputs"
out_dir.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})

df = pd.read_csv(data_path)
df["delta_NDVI"] = df["post_NDVI"] - df["pre_NDVI"]
df["delta_NDMI"] = df["post_NDMI"] - df["pre_NDMI"]
coefs = pd.read_csv(out_dir / "mixedlm_coefficients.csv")

C_EDGE = "#d95f02"      # Zone 1 (Edge)
C_INT = "#1b9e77"       # Zone 2 (Interior)
ZONE_META = {1: ("Zone 1 (Edge)", C_EDGE), 2: ("Zone 2 (Interior)", C_INT)}

# ==============================================================================
# FIGURE 1: 2x2 Yearly Mean (±95% CI) & 10th-Percentile (P10) Trajectories
# ==============================================================================
fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.0), sharex=True)
panels = [
    ("pre_NDMI", "A. Pre-monsoon Canopy Moisture (pre_NDMI)"),
    ("post_NDMI", "B. Post-monsoon Canopy Moisture (post_NDMI)"),
    ("pre_NDVI", "C. Pre-monsoon Canopy Greenness (pre_NDVI)"),
    ("post_NDVI", "D. Post-monsoon Canopy Greenness (post_NDVI)"),
]

for ax, (col, title) in zip(axes.flat, panels):
    ax.axvspan(2023.5, 2026.3, color="#f0f0f0", zorder=0, label="2024–2026 Dip")
    for z, (label, color) in ZONE_META.items():
        grp = df[df["zone"] == z].groupby("year")[col]
        years = grp.mean().index.values
        means = grp.mean().values
        sems = grp.sem().values
        p10s = grp.quantile(0.10).values

        # Mean + 95% CI ribbon
        ax.plot(years, means, marker="o", markersize=5, linewidth=2.1, color=color, label=f"{label} Mean")
        ax.fill_between(years, means - 1.96 * sems, means + 1.96 * sems, color=color, alpha=0.16)
        # P10 dashed line
        ax.plot(years, p10s, marker="s", markersize=4, linestyle="--", linewidth=1.3, color=color, alpha=0.85, label=f"{label} P10")

    ax.axhline(0, color="#666666", linestyle=":", linewidth=0.9) if "NDMI" in col else None
    ax.set_title(title, loc="left")
    ax.set_ylabel(col)
    ax.set_xticks(range(2019, 2027))
    ax.grid(True, linestyle="--", alpha=0.3)

handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.99), ncol=5, frameon=False, fontsize=9)
axes[1, 0].set_xlabel("Year")
axes[1, 1].set_xlabel("Year")
plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig(out_dir / "fig1_trajectories_mean_p10.png", dpi=300)
plt.close()

# ==============================================================================
# FIGURE 2: MixedLM Fixed-Effect Forest Plot (Exact Coefs & 95% CIs)
# ==============================================================================
plot_outcomes = ["pre_NDMI", "post_NDMI", "post_NDVI", "delta_NDMI"]
term_map = [
    ("C(zone)[T.2]", "Zone 2 (Interior vs. Edge)"),
    ("elevation_z", "Elevation (std)"),
    ("slope_deg_z", "Slope (std)"),
    ("northness_z", "Northness (std)"),
    ("eastness_z", "Eastness (std)"),
    ("C(year)[T.2024]", "Year 2024 (vs. 2019)"),
    ("C(year)[T.2025]", "Year 2025 (vs. 2019)"),
    ("C(year)[T.2026]", "Year 2026 (vs. 2019)"),
]

fig, axes = plt.subplots(1, 4, figsize=(13.5, 5.2), sharey=True)
y_pos = np.arange(len(term_map))[::-1]

for ax, outcome in zip(axes, plot_outcomes):
    sub = coefs[coefs["outcome"] == outcome].set_index("term")
    ax.axvline(0, color="#333333", linestyle="--", linewidth=1.0, zorder=1)
    for idx, (raw_term, _) in enumerate(term_map):
        y = y_pos[idx]
        row = sub.loc[raw_term]
        sig = row["p_value"] < 0.05
        pt_color = "#1b9e77" if (sig and row["coef"] > 0) else ("#d95f02" if sig else "#7570b3")
        ax.errorbar(
            row["coef"], y,
            xerr=[[row["coef"] - row["ci_low"]], [row["ci_high"] - row["coef"]]],
            fmt="o", markersize=6 if sig else 4.5,
            color=pt_color, ecolor=pt_color, elinewidth=1.6, capsize=3, zorder=3
        )
    ax.set_title(outcome, loc="center")
    ax.set_xlabel("Fixed Effect (95% CI)")
    ax.grid(True, axis="x", linestyle="--", alpha=0.35)

axes[0].set_yticks(y_pos)
axes[0].set_yticklabels([label for _, label in term_map])
plt.suptitle("Mixed-Effects Model Fixed Effects Across Manduwala Canopy Metrics", fontweight="bold", y=1.02)
plt.tight_layout()
plt.savefig(out_dir / "fig2_mixedlm_forest_plot.png", dpi=300, bbox_inches="tight")
plt.close()

# ==============================================================================
# FIGURE 3: Monsoon Moisture Gain (delta_NDMI) vs. Rainfall & Year
# ==============================================================================
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))

# Panel A: Yearly delta_NDMI by zone + annual rainfall bars on twin axis
rain_yr = df.groupby("year")["monsoon_rain_mm"].mean()
ax1_rain = ax1.twinx()
ax1_rain.bar(rain_yr.index, rain_yr.values, color="#a6bddb", alpha=0.35, width=0.55, label="Monsoon Rain (mm)")
ax1_rain.set_ylabel("Monsoon Rainfall (mm)", color="#3690c0")
ax1_rain.tick_params(axis="y", colors="#3690c0")
ax1_rain.spines["top"].set_visible(False)

for z, (label, color) in ZONE_META.items():
    grp = df[df["zone"] == z].groupby("year")["delta_NDMI"]
    ax1.errorbar(
        grp.mean().index, grp.mean().values, yerr=1.96 * grp.sem().values,
        marker="o", linewidth=2, capsize=3, color=color, label=label, zorder=4
    )

ax1.axhline(0, color="#666666", linestyle=":", linewidth=0.9)
ax1.set_title("A. Net Monsoon Moisture Gain (ΔNDMI) & Rainfall", loc="left")
ax1.set_xlabel("Year")
ax1.set_ylabel("ΔNDMI (post − pre)")
ax1.set_xticks(range(2019, 2027))
ax1.grid(True, linestyle="--", alpha=0.3)
ax1.legend(loc="upper right", frameon=False, fontsize=9)

# Panel B: Zone-level annual mean delta_NDMI vs monsoon_rain_mm with OLS trend
yr_zone = df.groupby(["year", "zone"], as_index=False)[["monsoon_rain_mm", "delta_NDMI"]].mean()
for z, (label, color) in ZONE_META.items():
    sub = yr_zone[yr_zone["zone"] == z]
    ax2.scatter(sub["monsoon_rain_mm"], sub["delta_NDMI"], color=color, s=55, label=label, zorder=3)
    m_slope, b_int = np.polyfit(sub["monsoon_rain_mm"], sub["delta_NDMI"], 1)
    x_line = np.linspace(sub["monsoon_rain_mm"].min(), sub["monsoon_rain_mm"].max(), 50)
    ax2.plot(x_line, m_slope * x_line + b_int, color=color, linewidth=1.8, linestyle="--")
    for _, r in sub.iterrows():
        if int(r["year"]) in [2021, 2024, 2025, 2026]:
            ax2.annotate(str(int(r["year"])), (r["monsoon_rain_mm"], r["delta_NDMI"]),
                         textcoords="offset points", xytext=(5, 4), fontsize=8, color=color)

ax2.axhline(0, color="#666666", linestyle=":", linewidth=0.9)
ax2.set_title("B. Annual Zone ΔNDMI vs. Monsoon Rainfall", loc="left")
ax2.set_xlabel("Monsoon Rainfall (mm)")
ax2.set_ylabel("Mean ΔNDMI")
ax2.grid(True, linestyle="--", alpha=0.3)
ax2.legend(frameon=False, fontsize=9)

plt.tight_layout()
plt.savefig(out_dir / "fig3_rainfall_recovery_delta.png", dpi=300)
plt.close()

print("Generated 3 manuscript figures in:", out_dir)
