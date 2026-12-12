"""The same fields as each tool imaged them (385 nm), for Fig. 5d.

    python benchmark_examples.py

A 1.2 x 1.2 mm crop from the centre of each field, from FathomScan's
benchmark scan, Micro-Manager's and Zaber Launcher's (the laser referenced on
reflection A, lock + offset). Each crop is displayed from
its own 1st to 99.5th percentile: the out-of-focus crops are brighter (haze,
and the autofocus laser's spot), and a shared range would either saturate
them or flatten the in-focus ones. Writes
figures/assets/benchmark_examples.npz and a preview PNG.
"""
import glob
import json
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
ASSETS = HERE.parent / "figures" / "assets"
ASSETS.mkdir(parents=True, exist_ok=True)
BENCH = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30")
GUI = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30\fathomscan_runs")
FIELDS = [(1, 2), (2, 2), (1, 0)]           # fields where the two truth metrics agree
CROP = 710                                  # px, 1.2 mm at 1.69 um/px
truth = {(f["row"], f["col"]): f for f in
         json.loads((HERE.parent / "benchmark" / "truth_385.json").read_text())["fields"]}

fs_dir = Path(glob.glob(str(GUI / "bench_default" / "scans" / "scan_*" / "area1"))[0])
fs = {(r["row"], r["col"]): (fs_dir / r["file"], r["actual_z_um"])
      for r in json.loads((fs_dir / "acquisition.json").read_text())["records"] if r["channel"] == "385"}


def records(folder, zkey):
    d = json.loads((folder / "records.json").read_text())
    return {(r["row"], r["col"]): (folder / r["file"], (r.get(zkey) if r.get(zkey) is not None else r["z"]))
            for r in d["records"] if r["channel"] == "385"}


tools = {"FathomScan": fs,
         "Micro-Manager": records(BENCH / "micromanager_offset" / "tiles", "z"),
         "Micro-Manager (pm), laser off": records(BENCH / "micromanager_pair_off" / "tiles", "z"),
         "Zaber Launcher": records(BENCH / "zaberlauncher_surface" / "tiles", "z")}


def centre(a):
    h, w = a.shape
    y0, x0 = (h - CROP) // 2, (w - CROP) // 2
    return a[y0:y0 + CROP, x0:x0 + CROP].astype(np.float32)


out, meta = {}, []
for k, rc in enumerate(FIELDS):
    t = truth[rc]["best"]["brenner"]
    crops = {name: centre(tifffile.imread(str(recs[rc][0]))) for name, recs in tools.items()}
    for name, recs in tools.items():
        z = recs[rc][1]
        img = crops[name]
        lo, hi = np.percentile(img, 1.0), np.percentile(img, 99.5)
        out[f"f{k}_{name}"] = np.clip((img - lo) / max(hi - lo, 1.0), 0, 1).astype(np.float32)
        meta.append({"field": list(rc), "tool": name, "z_um": z, "err_um": z - t})
        print(f"r{rc[0]:02d}c{rc[1]:02d} {name:15s} z {z:9.1f}  error {z - t:+7.1f} um")
np.savez_compressed(ASSETS / "benchmark_examples.npz", **out)
(ASSETS / "benchmark_examples.json").write_text(json.dumps({"fields": FIELDS, "tools": list(tools),
                                                            "crop_px": CROP, "items": meta}, indent=1))
# preview
rows = []
for k in range(len(FIELDS)):
    rows.append(np.concatenate([out[f"f{k}_{n}"] for n in tools], axis=1))
prev = (np.concatenate(rows, axis=0)[::2, ::2] * 255).astype(np.uint8)
tifffile.imwrite(str(ASSETS / "benchmark_examples_preview.tif"), prev)
