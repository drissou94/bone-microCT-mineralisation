# Cortical bone micro-CT: pore network and mineralisation

A self-directed image-analysis project on open micro-CT data of human bone, built in Python.
It works across scales, from the intracortical pore network to tissue mineralisation:

| Part | Question | Data | Status |
|---|---|---|---|
| 1 | How is intracortical porosity organised, and how does it grow? | Human femoral cortical bone, SR-µCT, binarised, 35 µm voxels (Cai et al., 2019) | Done |
| 2 | Is recently formed tissue less mineralised than older tissue? | Human bone, synchrotron nano-CT grey values, with segmented remodelling regions (Zenodo 17909733) | Planned |
| 3 | Does Raman composition agree with imaging (osteonal vs interstitial)? | Raman spectra (Zenodo 11422942) | Optional |

## Part 1: intracortical pore network

**Data.** 55 binarised SR-µCT volumes (≈ 3 × 4 × 5 mm) from the femoral diaphysis, two sites (L, M) per donor.
Voxel size 35 µm. Source: Cai X. et al., *J. R. Soc. Interface* 16:20180911 (2019),
[figshare 10.6084/m9.figshare.7706864](https://doi.org/10.6084/m9.figshare.7706864), CC BY 4.0.

**Method** (`src/porosity.py`):

- **Ct.Po**: pore volume fraction.
- **Ca.Dm**: 2 × Euclidean distance to bone, sampled on the 3D skeleton of the pore space (local-thickness approximation).
- **Ca.N**: pore cross-sections per mm² in transverse slices, averaged along the bone axis.
- **Conn.D**: independent loops per mm³. It uses b1 = b0 + b2 − χ, because the network is fragmented and the usual 1 − χ is only valid for a single connected network. (An early version used 1 − χ and gave negative values, which is how this was caught.)
- **Orientation**: volume-weighted angle between each pore object's principal axis and the bone axis.

**Results** (n = 55 samples, 28 donor IDs):

| Metric | Mean ± SD |
|---|---|
| Ct.Po | 7.6 ± 3.8 % (range 2.2–21.2) |
| Ca.Dm | 81 ± 9 µm |
| Ca.N | 10.3 ± 1.7 /mm² |
| Conn.D | 2.6 ± 2.1 /mm³ |
| Canal angle to bone axis | 11 ± 7° |

- Porosity rises through **larger canals, not more canals**: Ct.Po vs Ca.Dm ρ = 0.94 (p < 10⁻²⁵), whereas Ct.Po vs Ca.N ρ = 0.14 (p = 0.30). This is consistent with enlarged, coalescing remodelling spaces rather than new canals.
- The L and M sites of a donor differ little on average (Wilcoxon p = 0.63, 27 pairs), but they are correlated (ρ = 0.60, p = 0.001). Porosity is mostly an individual trait.
- Canals are mostly aligned with the bone axis (≈ 11°), as expected for Haversian systems.

![pore network](figures/01_pore_network_projection.png)
![summary](figures/02_porosity_summary.png)

**Limitations, and what they mean for the numbers:**

- **Resolution.** At 35 µm, canals narrower than about 2 voxels (≈ 70 µm) are lost or merged. The mean Ca.Dm is therefore biased upwards and Ca.N downwards compared with higher-resolution literature values. The binarisation was done upstream and cannot be audited here.
- **Small fields of view.** Pores cut by the volume edges inflate b0 and bias Conn.D. No edge correction is applied.
- **Open question.** 28 donor IDs are found in the file names, whereas the paper reports 29 donors. To be checked against the full text.

## Reproduce

```bash
pip install numpy scipy scikit-image pandas matplotlib
# download and unzip the figshare archive into data/raw/grimal_cortical/
python src/run_part1.py      # -> results/part1_pore_metrics.csv
python src/figures_part1.py  # -> figures/
```

Runs in about 10 s on a laptop.
