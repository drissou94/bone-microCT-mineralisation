"""Minimal reader for MetaImage (.mhd/.raw) volumes."""
from pathlib import Path
import numpy as np

_DTYPES = {"MET_UCHAR": np.uint8, "MET_CHAR": np.int8, "MET_USHORT": np.uint16,
           "MET_SHORT": np.int16, "MET_FLOAT": np.float32}


def read_mhd(path):
    """Return (volume as a z, y, x array, header dict)."""
    path = Path(path)
    header = {}
    for line in path.read_text().splitlines():
        if "=" in line:
            key, value = (s.strip() for s in line.split("=", 1))
            header[key] = value
    nx, ny, nz = (int(v) for v in header["DimSize"].split())  # MetaImage order: x y z
    raw = path.with_name(header["ElementDataFile"])
    vol = np.fromfile(raw, dtype=_DTYPES[header["ElementType"]])
    assert vol.size == nx * ny * nz, f"{raw.name}: size mismatch"
    return vol.reshape(nz, ny, nx), header
