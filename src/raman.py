"""Part 3 - Raman spectral processing for bone (785 nm excitation).

Per measurement spot: per-pixel median of the 19 polarised spectra (rejects cosmic rays, which hit
one acquisition only, and averages out polarisation anisotropy) -> crop -> asymmetric-least-squares
baseline -> band metrics.
Metrics follow Kochetkova et al., Acta Biomater. 198 (2025) 302-318:
  mineral/matrix = area(nu1 PO4, 920-990) / area(amide I, 1570-1740)
  crystallinity  = 1 / FWHM(nu1 PO4)
  amide I ratio  = I(1670) / I(1640)   (collagen disorder/order)
"""
import re
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.optimize import curve_fit
from scipy.sparse.linalg import spsolve
from scipy.signal import savgol_filter

NAME = re.compile(r"(?:Pillar|p)(\d+)_Point(\d+)_[Pp]ol[Ii]n_?(\d+)")


def als_baseline(y, lam=1e6, p=0.01, n_iter=10):
    """Asymmetric least squares baseline (Eilers & Boelens, 2005)."""
    n = len(y)
    D = sparse.diags([1.0, -2.0, 1.0], [0, -1, -2], shape=(n, n - 2))
    DDT = lam * D.dot(D.T)
    w = np.ones(n)
    for _ in range(n_iter):
        W = sparse.spdiags(w, 0, n, n)
        z = spsolve((W + DDT).tocsc(), w * y)
        w = p * (y > z) + (1 - p) * (y < z)
    return z


def _area(x, y, lo, hi):
    m = (x >= lo) & (x <= hi)
    return np.trapezoid(y[m], x[m])


def _lorentz(x, a, x0, g, c):
    return a * g**2 / ((x - x0) ** 2 + g**2) + c


def spectrum_metrics(x, y):
    m = (x > 800) & (x < 1800)
    x, y = x[m], y[m]
    y = y - als_baseline(y)
    nu1 = _area(x, y, 920, 990)
    amide1 = _area(x, y, 1570, 1740)
    # crystallinity: Lorentzian fit of nu1 PO4
    w = (x > 930) & (x < 990)
    try:
        p, _ = curve_fit(_lorentz, x[w], y[w], p0=[y[w].max(), 960, 8, 0], maxfev=5000)
        fwhm = 2 * abs(p[2])
    except RuntimeError:
        fwhm = np.nan
    ys = savgol_filter(y, 9, 2)
    i1670, i1640 = np.interp(1670, x, ys), np.interp(1640, x, ys)
    return {"mineral_matrix": nu1 / amide1, "fwhm_nu1": fwhm, "crystallinity": 1 / fwhm,
            "amideI_1670_1640": i1670 / i1640}


def load_pillar(folder):
    """Yield (point, polarisation_deg, x, y) for every grid spectrum in a pillar folder."""
    for f in sorted(Path(folder, "data").glob("*.txt")):
        m = NAME.search(f.name)
        if not m:  # calibration / test spectra (power, line scans) are skipped
            continue
        d = np.loadtxt(f)
        yield int(m.group(2)), int(m.group(3)), d[:, 0], d[:, 1]


def load_spots(folder):
    """Return {point: (x, stack of polarised spectra, median spectrum)} for a pillar."""
    by_point = {}
    for point, pol, x, y in load_pillar(folder):
        by_point.setdefault(point, (x, []))[1].append(y)
    return {p: (x, np.array(ys), np.median(ys, axis=0)) for p, (x, ys) in by_point.items()}
