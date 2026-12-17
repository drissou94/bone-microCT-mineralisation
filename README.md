# Bone mineralisation across scales: micro-CT, nano-CT and Raman

A self-directed analysis project on open data of human bone, written in Python.
It asks one question at three scales: **how do bone structure and mineral content relate to tissue age?**

| Part | Scale | Data (all CC BY 4.0) | Question | Status |
|---|---|---|---|---|
| 1 | Organ → canals (35 µm) | Human femoral cortex, SR-µCT, 55 samples | How does intracortical porosity grow? | Complete |
| 2 | Remodelling unit (100 nm) | Human alveolar bone, SR phase nano-CT | Does mineral content change with distance from the cement line? | Pilot (1 of 6 samples) |
| 3 | Composition (~1 µm spot) | Human femoral neck, polarised Raman, 7 micro-pillars | Do younger osteonal and older interstitial tissue differ? | Complete (re-analysis) |

Each part ends with its limitations. The corrections made along the way are listed because they changed the results.

---

## Part 1: intracortical pore network (SR-µCT)

**Data.** 55 binarised volumes (≈ 3 × 4 × 5 mm, 35 µm voxels) from the femoral diaphysis, two sites (L, M) per donor.
Source: Cai et al., *J. R. Soc. Interface* 16:20180911 (2019), [figshare 7706864](https://doi.org/10.6084/m9.figshare.7706864).

**Method** (`src/porosity.py`):

- **Ct.Po**: pore volume fraction.
- **Ca.Dm**: 2 × distance-to-bone sampled on the 3D pore skeleton.
- **Ca.N**: pore cross-sections per mm², averaged over transverse slices.
- **Conn.D**: b1 = b0 + b2 − χ (Betti numbers), per mm³.
- **Orientation**: volume-weighted principal-axis angle to the bone axis.

**Results** (55 samples, 28 donor IDs):

| Metric | Mean ± SD |
|---|---|
| Ct.Po | 7.6 ± 3.8 % (2.2–21.2) |
| Ca.Dm | 81 ± 9 µm |
| Ca.N | 10.3 ± 1.7 /mm² |
| Conn.D | 2.6 ± 2.1 /mm³ |
| Canal angle to bone axis | 11 ± 7° |

- Porosity grows through **larger canals, not more canals**: Ct.Po vs Ca.Dm ρ = 0.94 (p < 10⁻²⁵), vs Ca.N ρ = 0.14 (p = 0.30). This fits enlarging, coalescing remodelling spaces.
- The L and M sites differ little on average (Wilcoxon p = 0.63, 27 pairs) but are correlated (ρ = 0.60, p = 0.001). Porosity is largely an individual trait.

![](figures/01_pore_network_projection.png)
![](figures/02_porosity_summary.png)

**Corrections made.**

- The textbook Conn.D = 1 − χ gave negative values. It assumes one connected network, whereas these volumes contain about 700 separate pores. It was replaced by the Betti-number form.
- Donor IDs were first parsed from the number alone, which merged two donors (`138_2011`, `138_2015`).

**Limitations.**

- At 35 µm, canals narrower than about 70 µm are lost, so Ca.Dm is biased up and Ca.N down.
- Binarisation was done upstream and cannot be audited.
- No edge correction is applied to Conn.D.
- 28 donor IDs are found, against 29 reported in the paper (to be checked).

---

## Part 2: mineralisation vs distance from the cement line (SR phase nano-CT), pilot

**Rationale.** In propagation phase-contrast nano-CT, grey value is linearly related to mass density, and therefore to the degree of mineralisation. Bone is laid down from the cement line towards the formation front, so in the younger remodelling region tissue gets younger with distance from the line. If mineral content tracks tissue age, the younger region should show a gradient. This is a different prediction from simply ranking regions by grey value, which is circular when grey value is also used to define age.

**Data.** Anuth, Hesse & Cipitria (2025), ESRF ID16B, [Zenodo 17909733](https://doi.org/10.5281/zenodo.17909733): six 1024³ volumes (100 nm voxels), with manually segmented remodelling regions and cement lines (15 projections over 6.5 µm each).

**Method** (`src/mineralisation.py`, `src/analyse_part2.py`). For every 4th slice:

1. Remove the out-of-field fill value and a 2 µm edge.
2. Segment pores (lacunae, canaliculi) with Otsu and dilate them.
3. Normalise grey value per slice (0 = pore median, 1 = matrix median).
4. Compute the Euclidean distance of every matrix pixel to the cement line.
5. Rank regions by median grey value to set relative age (darker = younger).

The regression is `gv ~ distance + r_FOV + r_FOV²`, with standard errors clustered by slice. It is fitted from 2 to 20 µm, excluding the ±2 µm reconstruction-blur zone. The radial term controls for the low-frequency intensity trend of local tomography.

**Pilot results** (sample 1wk4, 26 slices, 156 000 matrix pixels):

- The older region is more mineralised than the younger one: Δ normalised grey value = 0.069 (≈ 7 %).
- **Younger tissue: grey value keeps decreasing away from the cement line**, by −0.008 per 10 µm (95 % CI −0.010 to −0.005, p < 0.001). The sign is stable across all 12 sensitivity variants (`results/part2_sensitivity.csv`: with or without FOV adjustment, fits from 2 or 4 µm, each slab separately; range −0.003 to −0.012). The most recently deposited tissue is the least mineralised, consistent with ongoing mineralisation.
- **Older tissue: no conclusion.** The raw profile rises towards the cement line (−0.039 per 10 µm), but after the FOV adjustment the slope changes sign between variants. The older region lies at the edge of the field of view, where local tomography is brighter. Distance and radial position are confounded there, and the apparent gradient is most likely an artefact.

![](figures/03_nanoct_regions_1wk4.png)
![](figures/04_mineralisation_profile_1wk4.png)

**Limitations.**

- One sample and 2 of 15 slabs: the Zenodo server returned HTTP 504 for the 8.5 GB archive after the first 324 MB. `src/fetch_part2.py` streams each volume out of the archive (Deflate64) and can be re-run.
- Region masks are 6.5 µm projections applied to every slice of their slab.
- Grey value is a relative, not a calibrated, density measure.

---

## Part 3: Raman composition, osteonal vs interstitial tissue (re-analysis from raw spectra)

**Data.** Kochetkova et al., *Acta Biomater.* 198:302–318 (2025), [Zenodo 11422942](https://doi.org/10.5281/zenodo.11422942). One donor, femoral neck, 7 micro-pillars:

- 3 osteonal (younger tissue): A2, A4, B3;
- 4 interstitial (older tissue): A1, A3, B1, B2.

There are 231 spots in total, each measured at 19 laser polarisations (4389 spectra).

**Method** (`src/raman.py`):

1. Take the per-pixel **median of the 19 polarised spectra** of each spot. Cosmic rays hit a single acquisition and are rejected; polarisation anisotropy is averaged out.
2. Correct the baseline with asymmetric least squares.
3. Compute the band metrics:
   - mineral/matrix = ν₁PO₄ (920–990) / amide I (1570–1740) areas;
   - crystallinity = 1/FWHM of ν₁PO₄ (Lorentzian fit);
   - collagen disorder = I1670/I1640.

**Statistics.** The pillar, not the spot, is the experimental unit. Three tests are reported:

- spot-level Mann-Whitney (ignores clustering);
- linear mixed model with pillar as a random effect;
- exact permutation test on pillar medians (35 permutations).

| Metric | Interstitial | Osteonal | Spot-level p | Mixed-model p | Pillar permutation p | Published finding |
|---|---|---|---|---|---|---|
| Crystallinity (FWHM ν₁, cm⁻¹) | 17.7 | 18.6 | < 10⁻²⁰ | **0.045** | **0.029** | Higher in interstitial: **replicated** |
| Mineral/matrix | 4.38 | 3.64 | < 10⁻¹¹ | 0.11 | 0.23 | Comparable: **replicated** |
| Amide I 1670/1640 | 1.42 | 1.23 | < 10⁻¹⁵ | 0.053 | 0.17 | Higher in interstitial: **same direction, not robust at pillar level** |

Spot-level tests make every difference look highly significant. That is pseudo-replication: 231 spots come from only 7 pillars of one donor, and one pillar (B2, 81 spots on a 1 µm grid) carries a third of the weight. Once the analysis is done at the right unit, only crystallinity remains: older interstitial mineral is more crystalline.

![](figures/05_raman_qc_pipeline.png)
![](figures/06_raman_osteonal_vs_interstitial.png)

**Corrections made.**

- Files named `PolIn` (not `polIn`) were first skipped, so 6 of 7 pillars were silently missing.
- A single-spectrum spike filter (Whitaker–Hayes, then median-filter residuals) flagged the sharp ν₁PO₄ apex in 98–100 % of spectra. It would have clipped the band being measured, so it was replaced by the polarisation-median approach.

**Limitations.**

- A single donor.
- Band limits and baseline parameters follow the paper but are not tuned per spot.
- The weak amide I band at 785 nm makes mineral/matrix the noisiest metric.

---

## Synthesis

Across the three scales, tissue age leaves a measurable signature:

- in **structure**: porosity grows through canal enlargement (Part 1);
- in **mineral density**: the youngest tissue of a remodelling unit is the least mineralised (Part 2, pilot);
- in **mineral quality**: older interstitial bone has more crystalline mineral (Part 3).

The recurring methodological issues were resolution limits, imaging artefacts confounded with position, and pseudo-replication. They are the same ones a multiscale, multimodal study of bone mineralisation has to control.

## Reproduce

```bash
pip install numpy scipy scikit-image pandas matplotlib statsmodels inflate64
# Part 1: unzip figshare 7706864 into data/raw/grimal_cortical/
python src/run_part1.py && python src/figures_part1.py
# Part 2: streams volumes from Zenodo (slow; resumable per file)
python src/fetch_part2.py && python src/run_part2.py && python src/analyse_part2.py
# Part 3: unzip "Raman Data.zip" (Zenodo 11422942) into data/raw/raman_qprs/
python src/run_part3.py
```
