"""Part 3 - Raman: osteonal (younger) vs interstitial (older) bone, re-analysed from raw spectra.
Data: Kochetkova et al. 2025, Zenodo 10.5281/zenodo.11422942 (CC BY 4.0)."""
import sys, warnings
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import statsmodels.formula.api as smf

sys.path.insert(0, str(Path(__file__).parent))
from raman import load_spots, spectrum_metrics, als_baseline

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/raman_qprs"
FIG = ROOT / "figures"
# Zone of each pillar, as stated in Kochetkova et al. 2025 (section 3.2)
PILLARS = {
    "SampleA_pillar1_red": "interstitial", "SampleA_pillar3_green": "interstitial",
    "SampleB_pillar1": "interstitial", "SampleB_pillar2_magenta": "interstitial",
    "SampleA_pillar2_indigo": "osteonal", "SampleA_pillar4_cyan": "osteonal",
    "SampleB_pillar3": "osteonal",
}
METRICS = {"mineral_matrix": "Mineral/matrix (ν₁PO₄ / amide I)",
           "crystallinity": "Crystallinity (1/FWHM ν₁, cm)",
           "amideI_1670_1640": "Amide I 1670/1640 (collagen disorder)"}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

# ---------- QC figure: the 19 polarised spectra of one spot, one hit by a cosmic ray
spots_qc = load_spots(RAW / "SampleA_pillar2_indigo")
def spike_score(stack):  # largest single-pixel excess over the per-pixel median
    return (stack - np.median(stack, axis=0)).max()
qp = max(spots_qc, key=lambda k: spike_score(spots_qc[k][1]))
x, stack, med = spots_qc[qp]
m = (x > 800) & (x < 1800)
base = als_baseline(med[m])
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
for yy in stack:
    ax[0].plot(x[m], yy[m], color="#c44", lw=.4, alpha=.5)
ax[0].plot([], [], color="#c44", label="19 polarised spectra")
ax[0].plot(x[m], med[m], color="k", lw=1, label="per-pixel median")
ax[0].plot(x[m], base, color="#2a6f97", ls="--", label="ALS baseline")
ax[0].legend(frameon=False); ax[0].set_xlabel("Raman shift (cm⁻¹)"); ax[0].set_ylabel("Counts")
ax[0].set_title(f"Spot {qp}, A2 Indigo: cosmic ray in one acquisition, removed by the median", fontsize=9)
ax[1].plot(x[m], med[m] - base, color="k", lw=.8)
for lo, hi, c, lab in [(920, 990, "#2a6f97", "ν₁PO₄"), (1570, 1740, "#e09f3e", "amide I")]:
    ax[1].axvspan(lo, hi, color=c, alpha=.2, label=lab)
ax[1].legend(frameon=False); ax[1].set_xlabel("Raman shift (cm⁻¹)"); ax[1].set_title("Baseline-corrected median spectrum")
fig.tight_layout(); fig.savefig(FIG / "05_raman_qc_pipeline.png", dpi=150); plt.close(fig)

# ---------- Process every spot (median of its 19 polarised spectra)
rows = []
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for pillar, zone in PILLARS.items():
        for point, (x, stack, med) in load_spots(RAW / pillar).items():
            rows.append({"pillar": pillar, "zone": zone, "point": point, "n_pol": len(stack),
                         **spectrum_metrics(x, med)})
spot = pd.DataFrame(rows).replace([np.inf, -np.inf], np.nan)
spot.to_csv(ROOT / "results/part3_raman_spots.csv", index=False)
print(f"{len(spot)} spots from {spot.n_pol.sum()} spectra; polarisations per spot: {sorted(spot.n_pol.unique())}")
print(spot.groupby(["zone", "pillar"])[list(METRICS)].median().round(3), "\n")


def pillar_permutation(df, col):
    """Exact permutation test on pillar medians (the experimental unit)."""
    med = df.groupby("pillar")[col].median()
    zone = df.groupby("pillar").zone.first()
    obs = med[zone == "interstitial"].mean() - med[zone == "osteonal"].mean()
    n_ost = (zone == "osteonal").sum()
    diffs = []
    for ost in combinations(med.index, n_ost):
        mask = med.index.isin(ost)
        diffs.append(med[~mask].mean() - med[mask].mean())
    return obs, np.mean(np.abs(diffs) >= abs(obs) - 1e-12)


res = []
for col, label in METRICS.items():
    d = spot.dropna(subset=[col])
    a, b = d[d.zone == "interstitial"][col], d[d.zone == "osteonal"][col]
    mw = stats.mannwhitneyu(a, b)
    mixed = smf.mixedlm(f"{col} ~ C(zone, Treatment('osteonal'))", d, groups=d["pillar"]).fit(reml=True)
    coef = mixed.params.iloc[1]; p_mixed = mixed.pvalues.iloc[1]
    diff, p_perm = pillar_permutation(d, col)
    res.append({"metric": col, "median_interstitial": a.median(), "median_osteonal": b.median(),
                "n_spots_int": len(a), "n_spots_ost": len(b),
                "p_spot_mannwhitney": mw.pvalue, "mixed_coef_int_minus_ost": coef, "p_mixed": p_mixed,
                "pillar_diff": diff, "p_pillar_permutation": p_perm})
res = pd.DataFrame(res)
res.to_csv(ROOT / "results/part3_raman_stats.csv", index=False)
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(res.round(4))

# ---------- Figure: spots coloured by pillar, pillar medians on top
fig, ax = plt.subplots(1, 3, figsize=(13, 4))
order = [p for p in PILLARS if PILLARS[p] == "osteonal"] + [p for p in PILLARS if PILLARS[p] == "interstitial"]
for a_, (col, label) in zip(ax, METRICS.items()):
    for i, p in enumerate(order):
        v = spot.loc[spot.pillar == p, col].dropna()
        xj = i + np.random.default_rng(0).uniform(-.18, .18, len(v))
        c = "#2a6f97" if PILLARS[p] == "osteonal" else "#e09f3e"
        a_.scatter(xj, v, s=6, color=c, alpha=.45)
        a_.plot([i - .3, i + .3], [v.median()] * 2, color="k", lw=2)
    r = res.set_index("metric").loc[col]
    a_.set_title(f"{label}\nspot MW p={r.p_spot_mannwhitney:.1e} | mixed p={r.p_mixed:.2f} | pillar perm p={r.p_pillar_permutation:.2f}", fontsize=8.5)
    a_.set_xticks(range(len(order)), [p.replace("Sample", "").replace("_pillar", "-P") for p in order], rotation=45, fontsize=7)
    a_.axvline(2.5, color="grey", lw=.6, ls=":")
for a_ in ax:
    a_.text(1, a_.get_ylim()[0], "osteonal\n(younger)", ha="center", va="bottom", color="#2a6f97", fontsize=8)
    a_.text(4.5, a_.get_ylim()[0], "interstitial\n(older)", ha="center", va="bottom", color="#e09f3e", fontsize=8)
fig.tight_layout(); fig.savefig(FIG / "06_raman_osteonal_vs_interstitial.png", dpi=150)
