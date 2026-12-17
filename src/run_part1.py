"""Part 1 - run cortical pore morphometry on every sample and save a table."""
import sys, time
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from io_mhd import read_mhd
from porosity import pore_metrics

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/raw/grimal_cortical/3D_bone_microstructure"
VOXEL_MM = 0.035  # 35 µm, as stated in the dataset description

rows = []
t0 = time.time()
for f in sorted(DATA.glob("*.mhd")):
    vol, _ = read_mhd(f)
    donor, year, site = f.stem.split("_")
    m = pore_metrics(vol, VOXEL_MM)
    rows.append({"sample": f.stem, "donor": f"{donor}_{year}", "site": site[-1], **m})
    print(f"{f.stem:16s} Ct.Po={m['Ct.Po_%']:5.1f}%  Ca.Dm={m['Ca.Dm_mean_um']:5.0f} µm")

df = pd.DataFrame(rows)
out = ROOT / "results/part1_pore_metrics.csv"
df.to_csv(out, index=False)
print(f"\n{len(df)} samples in {time.time() - t0:.0f} s -> {out}")
print(df.describe().T.round(2))
