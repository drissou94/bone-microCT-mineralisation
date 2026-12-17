"""Part 2 - stream each nano-CT volume out of the 8.5 GB Zenodo archive, one member at a time,
decompressing on the fly (members use Deflate64, unsupported by Python's zipfile).
Resumes the HTTP stream after network errors. Skips files already present."""
import struct, sys, time, urllib.request
from pathlib import Path
import inflate64

sys.path.insert(0, str(Path(__file__).parent))
from remote_zip import open_remote_zip, HTTPRangeFile

URL = "https://zenodo.org/records/17909733/files/"
ZIP = URL + "raw_data_bin2_uint16.zip?download=1"
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/raw/jaw_nanoct"
SAMPLES = ["1wk4", "2wg1", "2wg4", "2wg5", "2mg4", "3wk1a"]
CHUNK = 8 << 20


def get(url, dest):
    for attempt in range(8):  # Zenodo returns transient 504s
        try:
            urllib.request.urlretrieve(url, dest); return
        except OSError as e:
            print("retry", dest.name, e, flush=True); time.sleep(15 * (attempt + 1))
    raise IOError(f"could not download {url}")


def stream_member(info, dest):
    hdr = HTTPRangeFile(ZIP)
    hdr.seek(info.header_offset)
    local = hdr.read(30)
    assert local[:4] == b"PK\x03\x04"
    n_name, n_extra = struct.unpack("<HH", local[26:30])
    start = info.header_offset + 30 + n_name + n_extra
    end = start + info.compress_size  # exclusive
    inf, pos, written, t0 = inflate64.Inflater(), start, 0, time.time()
    tmp = dest.with_suffix(".part")
    with open(tmp, "wb") as out:
        while pos < end:
            try:
                req = urllib.request.Request(ZIP, headers={"Range": f"bytes={pos}-{end - 1}"})
                with urllib.request.urlopen(req, timeout=120) as r:
                    while pos < end:
                        chunk = r.read(min(CHUNK, end - pos))
                        if not chunk:
                            break
                        pos += len(chunk)
                        data = inf.inflate(chunk)
                        out.write(data); written += len(data)
            except OSError as e:
                print(f"  network error at {pos - start:,} B, resuming: {e}", flush=True); time.sleep(10)
            print(f"  {dest.name}: {100 * (pos - start) / info.compress_size:5.1f} % "
                  f"({(pos - start) / 1e6 / (time.time() - t0):.1f} MB/s)", flush=True)
    assert written == info.file_size, f"{dest.name}: {written} != {info.file_size}"
    tmp.rename(dest)


(OUT / "masks").mkdir(parents=True, exist_ok=True)
for s in SAMPLES:
    for kind in ("rr", "lac_can"):
        f = OUT / "masks" / f"jaw_{s}_15_{kind}_mip_masks.zip"
        if not (f.exists() and f.stat().st_size > 10_000):
            get(f"{URL}{f.name}?download=1", f)

z = open_remote_zip(ZIP)
for info in z.infolist():
    dest = OUT / info.filename
    if dest.exists() and dest.stat().st_size == info.file_size:
        print("have", dest.name, flush=True); continue
    t0 = time.time()
    stream_member(info, dest)
    print(f"got {dest.name} in {(time.time() - t0) / 60:.1f} min", flush=True)
print("ALL DONE", flush=True)
