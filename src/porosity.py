"""Cortical pore-network morphometry on binarised micro-CT volumes.

Conventions: volume is a (z, y, x) array, z = long axis of the bone,
bone = non-zero voxels, pores = zero voxels, isotropic voxel size in mm.
"""
import numpy as np
from scipy import ndimage as ndi
from skimage import measure, morphology


def pore_metrics(vol, voxel_mm, min_canal_voxels=27):
    pores = vol == 0
    tv_mm3 = pores.size * voxel_mm**3

    # 1. Cortical porosity (Ct.Po, %)
    ct_po = 100 * pores.mean()

    # 2. Canal diameter (Ca.Dm): 2 x distance-to-bone sampled on the pore skeleton
    #    (approximation of the maximal inscribed sphere / local thickness).
    dist = ndi.distance_transform_edt(pores, sampling=voxel_mm)
    skel = morphology.skeletonize(pores)
    diam_um = 2 * dist[skel] * 1000
    # Thin features are below the resolution limit: one voxel radius ~ 2 x 35 µm diameter
    ca_dm_mean, ca_dm_sd = diam_um.mean(), diam_um.std()

    # 3. Canal number density in transverse sections (Ca.N, /mm^2), averaged over slices
    area_mm2 = pores.shape[1] * pores.shape[2] * voxel_mm**2
    counts = [measure.label(s, connectivity=1).max() for s in pores]
    ca_n = np.mean(counts) / area_mm2

    # 4. Connectivity density of the pore network (Conn.D, /mm^3).
    #    Euler characteristic chi = b0 - b1 + b2 (Betti numbers):
    #    b0 = pore objects, b2 = bone islands enclosed in pores, b1 = independent loops.
    #    The textbook "1 - chi" assumes a single connected network (b0 = 1, b2 = 0);
    #    here pores are fragmented, so b1 = b0 + b2 - chi is used instead.
    chi = measure.euler_number(pores, connectivity=3)
    b0 = measure.label(pores, connectivity=3).max()
    b2 = max(measure.label(~pores, connectivity=1).max() - 1, 0)
    conn_d = (b0 + b2 - chi) / tv_mm3

    # 5. Canal orientation: angle between each pore object's main axis and z,
    #    volume-weighted mean (0 deg = aligned with the bone long axis)
    lab = measure.label(pores, connectivity=3)
    angles, weights = [], []
    for obj in measure.regionprops(lab):
        if obj.area < min_canal_voxels:
            continue
        coords = obj.coords - obj.coords.mean(axis=0)
        _, _, vt = np.linalg.svd(coords, full_matrices=False)
        main_axis = vt[0]  # (z, y, x) components
        angles.append(np.degrees(np.arccos(abs(main_axis[0]))))
        weights.append(obj.area)
    orient = np.average(angles, weights=weights) if angles else np.nan

    return {
        "Ct.Po_%": ct_po,
        "Ca.Dm_mean_um": ca_dm_mean,
        "Ca.Dm_sd_um": ca_dm_sd,
        "Ca.N_per_mm2": ca_n,
        "Conn.D_per_mm3": conn_d,
        "Canal_angle_to_axis_deg": orient,
        "n_pore_objects": int(lab.max()),
        "TV_mm3": tv_mm3,
    }
