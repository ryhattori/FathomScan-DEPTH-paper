"""Example crops for Fig. 6a: one window of tissue at four distances from focus, with the nuclei Cellpose
finds there (4 October 2026); Cellpose nuclei model at the tuned setting (diameter 12 upsampled px,
flow threshold 0.8) and the spot detector of cells_defocus.py (k = 4).

    <cp3-venv>/python cells_examples.py

The field of cells_defocus.json with the most nuclei in focus, its analysed window (256 x 256 pixels,
1.69 um per pixel), at the planes nearest 0, 10, 20 and 40 um above the in-focus plane (the median focus
errors of FathomScan, Launcher at one height and Micro-Manager lie near 2, 20 and 58 um). Each crop is
shown at one display range; the nuclei found are returned as centroids (native pixels). Writes
figures/assets/cells_examples.npz and .json.
"""
import json
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage
from cellpose import models

HERE = Path(__file__).resolve().parent
ST = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\stacks15")
stack = json.loads((ST / "stack15_385.json").read_text())
OFFS = np.arange(-stack["half"], stack["half"] + stack["step"] / 2, stack["step"])
cd = json.loads((HERE / "cells_defocus.json").read_text())
f = max(cd["fields"], key=lambda x: x["n_ref"])
rc = tuple(f["field"])
cy, cx = f["window"]
W = cd["params"]["window_px"]
sl = (slice(cy - W // 2, cy + W // 2), slice(cx - W // 2, cx + W // 2))
rel0 = f["planes"][0]["offset_um"] - (OFFS[0])            # consensus position relative to the stack offsets
rel = -rel0                                                # offset of the consensus in stack coordinates
model = models.CellposeModel(gpu=False, model_type="nuclei")
crops, meta = {}, {"field": list(rc), "targets_um": [0, 10, 20, 40], "planes": []}
for target in (0, 10, 20, 40):
    d = float(OFFS[np.argmin(np.abs(OFFS - (rel + target)))])
    img = tifffile.imread(str(ST / "stack15_385_run" / "frames" / f"r{rc[0]:02d}c{rc[1]:02d}_z{d:+05.1f}.tif")).astype(np.float32)
    win = img[sl]
    m = model.eval(ndimage.zoom(win, 3, order=1), diameter=12, channels=[0, 0], flow_threshold=0.8)[0]
    n = int(m.max())
    c = np.array(ndimage.center_of_mass(m > 0, m, range(1, n + 1))) / 3 if n else np.zeros((0, 2))
    crops[f"img|{target}"] = win
    crops[f"cent|{target}"] = c
    # the spot detector of cells_defocus.py (k = 4)
    sm = ndimage.gaussian_filter(win, 0.8)
    noise = 1.4826 * np.median(np.abs(win - ndimage.gaussian_filter(win, 0.7)))
    top = sm - ndimage.grey_opening(sm, size=(9, 9))
    crops[f"spot|{target}"] = np.argwhere((sm == ndimage.maximum_filter(sm, size=3)) & (top > 4.0 * noise)).astype(float)
    meta["planes"].append({"target_um": target, "offset_um": d - rel, "n": n, "n_spots": int(len(crops[f"spot|{target}"]))})
    print(target, round(d - rel, 1), n)
lo, hi = np.percentile(crops["img|0"], [1, 99.7])
meta["range"] = [float(lo), float(hi)]
np.savez_compressed(HERE.parent / "figures" / "assets" / "cells_examples.npz", **crops)
(HERE.parent / "figures" / "assets" / "cells_examples.json").write_text(json.dumps(meta, indent=1))
