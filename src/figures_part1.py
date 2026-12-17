"""Part 1 - figures from results/part1_pore_metrics.csv."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

sys.path.insert(0, str(Path(__file__).parent))
from io_mhd import read_mhd

ROOT = Path(__file__).resolve().parents[1]
df = pd.read_csv(ROOT / "results/part1_pore_metrics.csv")
FIG = ROOT / "figures"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
BLUE, GREY = "#2a6f97", "#8a8a8a"

# --- Fig 1: pore network of the least and most porous samples (min-intensity projection)
lo, hi = df.loc[df["Ct.Po_%"].idxmin()], df.loc[df["Ct.Po_%"].idxmax()]
fig, axes = plt.subplots(1, 2, figsize=(8, 4.2))
for ax, row in zip(axes, (lo, hi)):
    vol, _ = read_mhd(ROOT / f"data/raw/grimal_cortical/3D_bone_microstructure/{row['sample']}.mhd")
    proj = (vol == 0).mean(axis=1)  # fraction of pore voxels along y: canals seen side-on
    ax.imshow(proj, cmap="magma", origin="lower", extent=[0, vol.shape[2] * .035, 0, vol.shape[0] * .035])
    ax.set_title(f"{row['sample']}  –  Ct.Po = {row['Ct.Po_%']:.1f} %")
    ax.set_xlabel("x (mm)"); ax.set_ylabel("z, bone long axis (mm)")
fig.suptitle("Intracortical pore network (projection of pore fraction)")
fig.tight_layout(); fig.savefig(FIG / "01_pore_network_projection.png", dpi=150)

# --- Fig 2: distributions + L vs M pairs + diameter vs porosity
fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
ax[0].hist(df["Ct.Po_%"], bins=15, color=BLUE, edgecolor="white")
ax[0].set_xlabel("Cortical porosity Ct.Po (%)"); ax[0].set_ylabel("Samples")
ax[0].set_title(f"n = {len(df)} samples, {df.donor.nunique()} donors")

piv = df.pivot_table(index="donor", columns="site", values="Ct.Po_%").dropna()
for _, r in piv.iterrows():
    ax[1].plot([0, 1], [r["L"], r["M"]], color=GREY, alpha=.6, marker="o", ms=3)
w = stats.wilcoxon(piv["L"], piv["M"])
rho_lm = stats.spearmanr(piv["L"], piv["M"])
ax[1].set_xticks([0, 1], ["L", "M"]); ax[1].set_ylabel("Ct.Po (%)")
ax[1].set_title(f"Paired sites, {len(piv)} donors\nWilcoxon p = {w.pvalue:.2f}, Spearman ρ = {rho_lm.statistic:.2f}")

rho = stats.spearmanr(df["Ct.Po_%"], df["Ca.Dm_mean_um"])
ax[2].scatter(df["Ct.Po_%"], df["Ca.Dm_mean_um"], color=BLUE, s=18)
ax[2].set_xlabel("Ct.Po (%)"); ax[2].set_ylabel("Mean canal diameter Ca.Dm (µm)")
ax[2].axhline(70, ls="--", color=GREY); ax[2].text(df["Ct.Po_%"].max(), 71, "≈ 2 voxels", ha="right", color=GREY)
ax[2].set_title(f"Porosity grows through larger canals\nSpearman ρ = {rho.statistic:.2f}, p = {rho.pvalue:.1e}")
fig.tight_layout(); fig.savefig(FIG / "02_porosity_summary.png", dpi=150)

# --- Console summary for the README
rho_n = stats.spearmanr(df["Ct.Po_%"], df["Ca.N_per_mm2"])
print(f"Ct.Po: {df['Ct.Po_%'].mean():.1f} ± {df['Ct.Po_%'].std():.1f} % (range {df['Ct.Po_%'].min():.1f}–{df['Ct.Po_%'].max():.1f})")
print(f"Ca.Dm: {df['Ca.Dm_mean_um'].mean():.0f} ± {df['Ca.Dm_mean_um'].std():.0f} µm ; Ca.N: {df['Ca.N_per_mm2'].mean():.1f} ± {df['Ca.N_per_mm2'].std():.1f} /mm²")
print(f"Conn.D: {df['Conn.D_per_mm3'].mean():.1f} ± {df['Conn.D_per_mm3'].std():.1f} /mm³ ; angle to axis: {df['Canal_angle_to_axis_deg'].mean():.0f} ± {df['Canal_angle_to_axis_deg'].std():.0f}°")
print(f"Ct.Po vs Ca.Dm rho={rho.statistic:.2f} p={rho.pvalue:.1e} | Ct.Po vs Ca.N rho={rho_n.statistic:.2f} p={rho_n.pvalue:.1e}")
print(f"L vs M: {len(piv)} pairs, Wilcoxon p={w.pvalue:.3f}, median diff M-L={np.median(piv['M']-piv['L']):.2f} pts, rho={rho_lm.statistic:.2f} p={rho_lm.pvalue:.1e}")
