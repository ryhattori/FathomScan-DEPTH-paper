"""Stitched outputs compared: FathomScan's own vs Fiji's from the tools' tiles (385 nm).

    python stitched_examples.py

For FathomScan's benchmark scan (streamed, flat-field corrected) and for the
Fiji Grid/Collection mosaics of Micro-Manager's and Zaber Launcher's (no
autofocus) tiles of the same 114 fields: a 1/16 overview, and a
full-resolution crop around the corner shared by fields r05c02, r05c03,
r06c02 and r06c03, located in each mosaic from its own tile positions.
Writes figures/assets/stitched_examples.npz (+ .json).
"""
import glob
import json
import re
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
ASSETS = HERE.parent / "figures" / "assets"
BENCH = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30")
GUI = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30\fathomscan_runs")
TW, TH = 2048, 1500
HALF = 600                                   # crop half-size, px (~2 mm across)


def positions(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))
    return out


fs_dir = Path(glob.glob(str(GUI / "bench_default" / "scans" / "scan_*" / "area1"))[0])
runs = {
    "FathomScan": (fs_dir / "stitched_ch385.tif", positions(fs_dir / "TileConfiguration_ch385.txt")),
    "Micro-Manager + Fiji": (BENCH / "micromanager_offset" / "fiji" / "ch385" / "img_t1_z1_c1",
                             positions(BENCH / "micromanager_offset" / "tiles" / "TileConfiguration_385.registered.txt")),
    "Zaber Launcher + Fiji": (BENCH / "zaberlauncher_noaf" / "fiji" / "ch385" / "img_t1_z1_c1",
                              positions(BENCH / "zaberlauncher_noaf" / "tiles" / "TileConfiguration_385.registered.txt")),
    "Micro-Manager, laser off + Fiji": (
        BENCH / "micromanager_laseroff" / "fiji" / "ch385" / "img_t1_z1_c1",
        positions(BENCH / "micromanager_laseroff" / "tiles" / "TileConfiguration_385.registered.txt")),
}
# The Fiji mosaics are ~0.5 GB each and were removed once cut down (disk space,
# 2026-09-30); a run whose mosaic is gone keeps the crop and overview already saved.
out, meta = {}, {}
old = ASSETS / "stitched_examples.npz"
if old.exists():
    d = np.load(old)
    out = {k.replace("__", "|"): d[k] for k in d.files}
    meta = json.loads((ASSETS / "stitched_examples.json").read_text())
for name, (path, pos) in runs.items():
    if not Path(path).exists():
        print(f"{name}: mosaic gone - keeping the saved crop and overview" if f"{name}|crop" in out
              else f"{name}: no mosaic and nothing saved")
        continue
    img = tifffile.memmap(str(path)) if str(path).endswith(".tif") else tifffile.imread(str(path))
    minx = min(p[0] for p in pos.values())
    miny = min(p[1] for p in pos.values())
    # the corner shared by r05c02/r05c03/r06c02/r06c03: tile r05c03's origin side, in mosaic px
    a, b = pos[(5, 2)], pos[(5, 3)]
    cx = 0.5 * (a[0] + TW + b[0]) - minx
    cy = pos[(5, 2)][1] - miny + (TH if pos[(6, 2)][1] > pos[(5, 2)][1] else 0)
    cx, cy = int(round(cx)), int(round(cy))
    crop = np.asarray(img[max(cy - HALF, 0):cy + HALF, max(cx - HALF, 0):cx + HALF], np.float32)
    ov = np.asarray(img[::16, ::16], np.float32)
    for key, arr in (("crop", crop), ("overview", ov)):
        lo, hi = np.percentile(arr, 1.0), np.percentile(arr, 99.7)
        out[f"{name}|{key}"] = np.clip((arr - lo) / max(hi - lo, 1.0), 0, 1).astype(np.float32)
    meta[name] = {"file": str(path), "shape": list(img.shape), "corner_px": [cx, cy]}
    print(f"{name}: mosaic {img.shape}, crop centred at ({cx}, {cy})")
np.savez_compressed(ASSETS / "stitched_examples.npz", **{k.replace("|", "__"): v for k, v in out.items()})
(ASSETS / "stitched_examples.json").write_text(json.dumps(meta, indent=1))
