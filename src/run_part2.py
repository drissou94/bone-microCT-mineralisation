"""Part 2 - sample every volume available, then model grey value vs distance from the cement line."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from mineralisation import open_volume, load_rr, slab_geometry, sample_slice, SLAB

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/raw/jaw_nanoct"
STEP = 4  # analyse every 4th binned slice (0.4 µm apart)
rng = np.random.default_rng(42)

px_rows, cl_rows = [], []
for vol_path in sorted(DATA.glob("jaw_*_uint16_1024x1024x1024.*")):
    if vol_path.suffix not in (".raw", ".part"):
        continue
    sample = vol_path.name.split("_")[1]
    vol = open_volume(vol_path)
    n_slabs = min(15, vol.shape[0] // SLAB)
    print(f"{sample}: {vol.shape[0]} slices available -> {n_slabs} complete slabs"
          + (" (PARTIAL download)" if vol_path.suffix == ".part" else ""), flush=True)
    for k in range(1, n_slabs + 1):
        d_cl, rr = slab_geometry(load_rr(DATA / "masks", sample, k))
        if d_cl is None:
            continue
        for z in range((k - 1) * SLAB + 8, k * SLAB - 8, STEP):  # stay away from slab borders
            px, cl = sample_slice(np.asarray(vol[z]), rr, d_cl, rng)
            if px is not None:
                px_rows.append(pd.DataFrame(px, columns=["region", "d_cl_um", "r_fov_um", "gv"])
                               .assign(sample=sample, slab=k, z=z))
            if cl is not None and cl.size:
                cl_rows.append({"sample": sample, "slab": k, "z": z, "cl_gv_median": np.median(cl), "n": cl.size})

px = pd.concat(px_rows, ignore_index=True)
px["region"] = px.region.astype(int)
px.to_csv(ROOT / "results/part2_pixels.csv.gz", index=False)
pd.DataFrame(cl_rows).to_csv(ROOT / "results/part2_cementline.csv", index=False)
print(f"{len(px):,} matrix pixels sampled from {px.groupby(['sample', 'z']).ngroups} slices")
