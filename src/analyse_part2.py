"""Part 2 - analysis: mineralisation across the cement line (signed-distance profile + regression)."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf

sys.path.insert(0, str(Path(__file__).parent))
from mineralisation import open_volume, load_rr, SLAB

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
px = pd.read_csv(ROOT / "results/part2_pixels.csv.gz")
cl = pd.read_csv(ROOT / "results/part2_cementline.csv")
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
OLD_C, YOUNG_C = "#7a4f9a", "#e09f3e"
out = []

for sample, d in px.groupby("sample"):
    # Relative tissue age from grey value (darker = younger), as in Anuth et al. 2025
    med = d.groupby("region").gv.median().sort_values()
    young, old = med.index[0], med.index[-1]
    d = d[d.region.isin([young, old])].copy()
    d["age"] = np.where(d.region == young, "younger", "older")
    d["signed_d"] = np.where(d.age == "younger", d.d_cl_um, -d.d_cl_um)
    d["slice"] = d["z"]

    # Regression beyond the blur zone (> 2 µm), radial FOV position as covariate,
    # standard errors clustered by slice (pixels of one slice are not independent)
    fits = {}
    for age, g in d[d.d_cl_um.between(2, 20)].groupby("age"):
        g = g.assign(r=g.r_fov_um / 10, d10=g.d_cl_um / 10)
        f = smf.ols("gv ~ d10 + r + I(r**2)", g).fit(cov_type="cluster", cov_kwds={"groups": g["slice"]})
        fits[age] = f
        ci = f.conf_int().loc["d10"]
        out.append({"sample": sample, "tissue": age, "region_label": young if age == "younger" else old,
                    "median_gv": g.gv.median(), "slope_per_10um": f.params["d10"],
                    "ci_low": ci[0], "ci_high": ci[1], "p": f.pvalues["d10"],
                    "n_px": len(g), "n_slices": g["slice"].nunique()})
    cl_med = cl.loc[cl["sample"] == sample, "cl_gv_median"]

    # ---- Figure: signed-distance profile across the cement line
    bins = np.arange(-20, 20.5, 0.5)
    d["bin"] = pd.cut(d.signed_d, bins)
    prof = d.groupby(["bin", "slice"], observed=True).gv.median().groupby("bin", observed=True)
    centre = np.array([b.mid for b in prof.median().index])
    q50, q25, q75 = prof.median().values, prof.quantile(.25).values, prof.quantile(.75).values
    fig, ax = plt.subplots(figsize=(8, 4))
    for side, c in [(centre < 0, OLD_C), (centre > 0, YOUNG_C)]:
        ax.fill_between(centre[side], q25[side], q75[side], color=c, alpha=.25, lw=0)
        ax.plot(centre[side], q50[side], color=c, lw=2)
    ax.axvspan(-2, 2, color="grey", alpha=.12)
    ax.text(0, ax.get_ylim()[1], "blur zone\n(excluded from fits)", ha="center", va="top", fontsize=8, color="grey")
    ax.axvline(0, color="k", lw=1)
    ax.axhline(cl_med.median(), color="k", ls=":", lw=1)
    ax.text(19.5, cl_med.median(), "cement line (median)", ha="right", va="bottom", fontsize=8)
    ax.set_xlabel("Signed distance from cement line (µm)    ← older tissue | younger tissue →")
    ax.set_ylabel("Normalised grey value\n(0 = pores, 1 = slice median matrix)")
    fo, fy = fits["older"], fits["younger"]
    ax.set_title(f"Sample {sample} (pilot: {d['slice'].nunique()} slices)  –  older vs younger: "
                 f"Δ = {med[old] - med[young]:.3f}\nslope per 10 µm: older {fo.params['d10']:+.3f} (p={fo.pvalues['d10']:.2f}), "
                 f"younger {fy.params['d10']:+.3f} (p={fy.pvalues['d10']:.2f})", fontsize=9)
    fig.tight_layout(); fig.savefig(FIG / f"04_mineralisation_profile_{sample}.png", dpi=150); plt.close(fig)

    # ---- Figure: QC overlay of one slice with its region mask
    vol_path = next((ROOT / "data/raw/jaw_nanoct").glob(f"jaw_{sample}_*uint16*"))
    z = int(d["slice"].median()); k = z // SLAB + 1
    img = np.asarray(open_volume(vol_path)[z]).astype(float)
    rr = load_rr(ROOT / "data/raw/jaw_nanoct/masks", sample, k)
    lo, hi = np.percentile(img[img != np.median(img)], [1, 99.5])
    fig, ax = plt.subplots(1, 2, figsize=(11, 5.2))
    ax[0].imshow(img, cmap="gray", vmin=lo, vmax=hi)
    ax[0].set_title(f"{sample}, slice z={z} (100 nm voxels)")
    ax[1].imshow(img, cmap="gray", vmin=lo, vmax=hi)
    ax[1].contour(rr == old, levels=[.5], colors=[OLD_C], linewidths=1)
    ax[1].contour(rr == young, levels=[.5], colors=[YOUNG_C], linewidths=1)
    ax[1].contour(rr >= 5, levels=[.5], colors=["cyan"], linewidths=.6)
    ax[1].set_title("Regions: older (purple), younger (orange), cement line (cyan)")
    for a in ax:
        a.set_xticks([]); a.set_yticks([])
        a.plot([60, 160], [980, 980], color="w", lw=3); a.text(110, 965, "10 µm", color="w", ha="center")
    fig.tight_layout(); fig.savefig(FIG / f"03_nanoct_regions_{sample}.png", dpi=120); plt.close(fig)

res = pd.DataFrame(out)
res.to_csv(ROOT / "results/part2_stats.csv", index=False)
print(res.round(4).to_string(index=False))
print("\ncement line median gv per sample:\n", cl.groupby("sample").cl_gv_median.median().round(3))
