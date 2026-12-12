"""Where Fig. 1e's square (section 8, hippocampus; stage 15900, 66500 um with the slide in slot 1) lies in the 20x
scan of 8 Oct 2026 (slide moved to slot 3): the 10x square found in the 20x mosaic by cross-correlation.

    python twentyx_same_place.py  -> twentyx_same_place.json (the 20x stage position of the square's centre)
"""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage
from scipy.signal import fftconvolve

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import figs_v6 as f6                                   # noqa: E402

SX, SY, SIDE = 15900.0, 66500.0, 300.0
SLOT3 = (63750.0, 250.0)                               # slot 3 = slot 1 + this (survey fit, +/- ~50 um)
TEN = next((f6.TENX / "fathomscan_runs" / "s8_rep1" / "scans").glob("scan_*/area1"))
TW = next(Path(r"E:\Ryoma\FathomScan-data\obj20x_campaign2\fathomscan_runs\s8_patch20x\scans").glob("scan_*/area1"))


def cut(area, x, y, side):
    inv, um = f6._stage_to_px(Path(area))
    m = tifffile.memmap(str(Path(area) / "stitched_ch385.tif"), mode="r")
    px, py, _ = inv @ np.array([x, y, 1.0])
    h = side / um / 2
    return np.asarray(m[int(py - h):int(py + h), int(px - h):int(px + h)], np.float32), um, (px, py), inv


ten, um10, _, _ = cut(TEN, SX, SY, SIDE)
big, um20, (cx, cy), inv20 = cut(TW, SX + SLOT3[0], SY + SLOT3[1], 900.0)
small = ndimage.zoom(big, um20 / um10, order=1)        # 20x mosaic at the 10x pixel size


def norm(a):
    a = ndimage.gaussian_filter(a, 1.0)
    return (a - a.mean()) / (a.std() + 1e-6)


t = norm(ten)
s = norm(small)
num = fftconvolve(s, t[::-1, ::-1], mode="valid") / t.size
ones = np.ones_like(t)
mu = fftconvolve(s, ones, mode="valid") / t.size
var = fftconvolve(s * s, ones, mode="valid") / t.size - mu ** 2
ncc = num / np.sqrt(np.maximum(var, 1e-9))
iy, ix = np.unravel_index(np.argmax(ncc), ncc.shape)
# centre of the matched square, in the 20x mosaic's pixels, then in stage um
my = (iy + t.shape[0] / 2) * um10 / um20 + (cy - big.shape[0] / 2)
mx = (ix + t.shape[1] / 2) * um10 / um20 + (cx - big.shape[1] / 2)
fwd = np.linalg.inv(inv20)
stage = fwd @ np.array([mx, my, 1.0])
res = {"stage_um_20x": [float(stage[0]), float(stage[1])], "ncc": float(ncc.max()),
       "offset_from_slot3_guess_um": [float(stage[0] - SX - SLOT3[0]), float(stage[1] - SY - SLOT3[1])],
       "side_um": SIDE, "scan": str(TW)}
print(json.dumps(res))
(HERE / "twentyx_same_place.json").write_text(json.dumps(res, indent=1))
