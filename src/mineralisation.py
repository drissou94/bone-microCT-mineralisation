"""Part 2 - tissue mineralisation vs distance from the cement line in SR phase nano-CT.

In propagation phase-contrast nano-CT, reconstructed grey value is linearly related to mass
density, hence to the degree of mineralisation (Anuth et al. 2025). Bone is deposited from the
cement line towards the formation front, so within a forming remodelling unit tissue gets
younger with distance from the cement line.

Data (Zenodo 10.5281/zenodo.17909733, CC BY 4.0): six human alveolar-bone volumes, 1024^3 voxels
of 100 nm (50 nm binned x2), 16-bit; region masks given as 15 projections of 130 full-resolution
slices each (= 65 binned slices), at 2048^2.
"""
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu

VOX_UM = 0.1            # binned voxel size
N = 1024
SLAB = 65               # binned slices per mask projection
REGIONS = (1, 2, 3, 4)  # remodelling regions; labels >= 5 are interfaces (cement lines)


def open_volume(path, n_slices=None):
    path = Path(path)
    n = n_slices or path.stat().st_size // (N * N * 2)
    return np.memmap(path, np.uint16, "r", shape=(n, N, N))


def load_rr(mask_dir, sample, k):
    f = next(Path(mask_dir).glob(f"jaw_{sample}_15_rr_mip_masks/jaw_{sample}_{k}_rr_*.raw"))
    return np.fromfile(f, np.uint8).reshape(2048, 2048)[::2, ::2]  # to binned grid (nearest)


def fill_value(img):
    vals, counts = np.unique(img[::8, ::8], return_counts=True)
    return vals[counts.argmax()]  # constant value outside the reconstructed field of view


def slab_geometry(rr):
    """Distance (µm) of every pixel to the nearest interface pixel, and the region label map."""
    interface = rr >= 5
    if not interface.any():
        return None, rr
    d_cl = ndi.distance_transform_edt(~interface) * VOX_UM
    return d_cl, rr


def sample_slice(img, rr, d_cl, rng, n_px=6000, edge_um=2.0, max_d_um=30.0):
    """Return pixel samples [region, d_cl, r_fov, gv_norm] and cement-line gv for one slice."""
    img = img.astype(np.float32)
    valid = img != fill_value(img)
    valid = ndi.binary_erosion(valid, iterations=int(edge_um / VOX_UM))
    if valid.sum() < 1000:
        return None, None
    t = threshold_otsu(img[valid])
    pores = ndi.binary_dilation((img < t) & valid, iterations=5)  # lacunae, canaliculi, noise
    matrix = valid & ~pores
    pore_gv = np.median(img[valid & (img < t)])
    mat_gv = np.median(img[matrix])
    gv = (img - pore_gv) / (mat_gv - pore_gv)  # 0 = pore level, 1 = median matrix of the slice

    yy, xx = np.indices(img.shape)
    r_fov = np.hypot(yy - N / 2, xx - N / 2) * VOX_UM
    cl = matrix & (rr >= 5)
    cl_gv = gv[cl] if cl.any() else np.array([])

    sel = matrix & np.isin(rr, REGIONS) & (d_cl > 0.5) & (d_cl < max_d_um)
    idx = np.flatnonzero(sel.ravel())
    if idx.size == 0:
        return None, cl_gv
    idx = rng.choice(idx, size=min(n_px, idx.size), replace=False)
    out = np.column_stack([rr.ravel()[idx], d_cl.ravel()[idx], r_fov.ravel()[idx], gv.ravel()[idx]])
    return out, cl_gv
