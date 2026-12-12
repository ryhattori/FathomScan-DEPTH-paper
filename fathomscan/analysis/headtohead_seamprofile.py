"""Brightness across the seams of each delivered whole-slide image (3 October 2026 head-to-head).

    python headtohead_seamprofile.py

An absolute flatness measure that needs no reference image: for every seam between two imaged
neighbours, the brightness profile across it (along X for column seams, along Y for row seams,
+/-1.2 mm, over the middle 60% of the shared edge), each profile divided by its own median; the
median over all seams with tissue. The specimen is laid out at random relative to the seams, so
it averages out and the profile shows what every seam carries: the fall-off a tool left in its
fields, which meets at the seams as a dip. Reported per tool and channel: the profile, and the
dip at the seam (mean of +/-25 px around it against the mean beyond +/-400 px). FathomScan:
its stitched files (fs_1); the others: Fiji's fused images. Writes analysis/headtohead_seamprofile.json.
"""
import glob
import json
import re
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
TH, TW = 1500, 2048
HALF = 700                     # px either side of the seam (~1.2 mm at 1.69 um/px)
CH = ("385", "473", "568")


def read_layout(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)(?:, [-\d.eE]+)?\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(4)), float(m.group(3)))
    return out


def sources():
    area = Path(glob.glob(str(H / "fathomscan_runs" / "fs_1" / "scans" / "scan_*" / "area1"))[0])
    yield "FathomScan", read_layout(area / "TileConfiguration_ch385.txt"), {c: area / f"stitched_ch{c}.tif" for c in CH}
    for tool, run, sub, lay in (("Micro-Manager + AF", "micromanager", "fiji", "TileConfiguration_385.registered.txt"),
                                ("Zaber Launcher + AF", "launcher_af", "fiji_stage", "TileConfiguration_385.txt"),
                                ("Zaber Launcher, no AF", "launcher_noaf", "fiji", "TileConfiguration_385.registered.txt")):
        L = read_layout(H / run / "tiles" / lay)
        my, mx = min(v[0] for v in L.values()), min(v[1] for v in L.values())
        yield tool, {k: (v[0] - my, v[1] - mx) for k, v in L.items()}, \
            {c: H / run / sub / f"ch{c}" / "img_t1_z1_c1" for c in CH}


def open_image(p):
    try:
        return tifffile.memmap(str(p))
    except Exception:  # noqa: BLE001
        return tifffile.imread(str(p))


def profiles(img, lay, glass):
    out = {"x": [], "y": []}
    for (r, c), (y0, x0) in lay.items():
        for kind, nb in (("x", (r, c + 1)), ("y", (r + 1, c))):
            if nb not in lay:
                continue
            y1, x1 = lay[nb]
            if kind == "x":                                    # neighbours side by side: profile along X
                xs = 0.5 * ((x0 + TW) + x1)                        # middle of their overlap
                ya, yb = max(y0, y1) + 0.2 * TH, min(y0, y1) + 0.8 * TH
                a, b = int(round(xs)) - HALF, int(round(xs)) + HALF
                if a < 0 or b > img.shape[1] or ya < 0 or yb > img.shape[0]:
                    continue
                blk = np.asarray(img[int(ya):int(yb):4, a:b], np.float32)
                prof = np.median(blk, axis=0)
            else:                                              # one above the other: profile along Y
                ys = 0.5 * ((y0 + TH) + y1)
                xa, xb = max(x0, x1) + 0.2 * TW, min(x0, x1) + 0.8 * TW
                a, b = int(round(ys)) - HALF, int(round(ys)) + HALF
                if a < 0 or b > img.shape[0] or xa < 0 or xb > img.shape[1]:
                    continue
                blk = np.asarray(img[a:b, int(xa):int(xb):4], np.float32)
                prof = np.median(blk, axis=1)
            if np.mean(blk > 2 * glass) < 0.6:                 # mostly glass: the seam shows nothing
                continue
            med = np.median(prof)
            if med > 0:
                out[kind].append(prof / med)
    return out


res = {}
for tool, lay, imgs in sources():
    res[tool] = {}
    for ch, p in imgs.items():
        if not Path(p).exists():
            continue
        img = open_image(p)
        sm = np.asarray(img[::16, ::16], np.float32)
        glass = float(np.percentile(sm[sm > 0], 20))
        pr = profiles(img, lay, glass)
        d = {}
        for kind, ps in pr.items():
            if not ps:
                continue
            m = np.median(np.array(ps), axis=0)
            mid = len(m) // 2
            at = float(np.mean(m[mid - 25:mid + 25]))
            far = float(np.mean(np.r_[m[:mid - 400], m[mid + 400:]]))
            d[kind] = {"n": len(ps), "profile": np.round(m[::5], 4).tolist(), "dip": at / far - 1.0}
        res[tool][ch] = d
        print(f"{tool:24s} {ch}: " + "; ".join(f"{k} seams n {v['n']:3d} dip {100 * v['dip']:+5.1f}%" for k, v in d.items()))
(HERE / "headtohead_seamprofile.json").write_text(json.dumps(res, indent=1))
