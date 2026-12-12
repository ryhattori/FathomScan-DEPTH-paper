"""Extended Data figures: stitched outputs compared, and seams at 5% vs 10% overlap.

Imported by make_figures.py. Reads figures/assets/stitched_examples.npz
(analysis/stitched_examples.py) and the 385-nm stitched images of the 5% and
10% scans (fathomscan_runs/ov5, bench_default).
"""
from __future__ import annotations

import glob
import re
from pathlib import Path

import numpy as np
import tifffile

from figlib import DARK

HERE = Path(__file__).resolve().parent
RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30\fathomscan_runs")


def _rgb(a):
    return (np.stack([a] * 3, -1) * 255).astype(np.uint8)


def fig_stitched(f):
    d = np.load(HERE / "figures" / "assets" / "stitched_examples.npz")
    names = [n for n in ("FathomScan", "Micro-Manager + Fiji", "Micro-Manager, laser off + Fiji",
                         "Zaber Launcher + Fiji") if f"{n}__overview" in d.files]
    notes = {"FathomScan": "streamed during the scan; flat-field corrected",
             "Micro-Manager + Fiji": "laser on; tiles stitched afterwards",
             "Micro-Manager, laser off + Fiji": "laser off for exposures; stitched afterwards",
             "Zaber Launcher + Fiji": "no autofocus; tiles stitched afterwards"}
    w = 56 if len(names) <= 3 else 42
    gap = 3 if len(names) <= 3 else 2.3
    shown = 110.0
    for j, name in enumerate(names):
        x = 3 + j * (w + gap)
        ov = d[f"{name}__overview"]
        h = w * ov.shape[0] / ov.shape[1]
        shown = min(shown, h)
        if j == 0:
            f.label(0, 0, "a")
        f.text(x + w / 2, 5.0, name, 5.4 if len(names) > 3 else 5.8, DARK, bold=True, align="center")
        f.text(x + w / 2, 5.8, notes[name], 5.0, "#555555", align="center")
        f.image(x, 8, w, min(h, 110), _rgb(ov[: int(ov.shape[0] * min(h, 110) / h)]))
    y = 8 + shown + 6
    f.label(0, y - 3, "b")
    for j, name in enumerate(names):
        x = 3 + j * (w + gap)
        cr = d[f"{name}__crop"]
        f.image(x, y, w, w * cr.shape[0] / cr.shape[1], _rgb(cr))


def _layout(folder):
    pos = {}
    for line in (folder / "TileConfiguration_ch385.txt").read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.]+), ([-\d.]+)\)", line.strip())
        if m:
            pos[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))
    return pos


def _tissue_seams(img, pos, tw, th, half, step=8):
    """Two X and two Y seams nearest the middle of the slide whose crop is tissue on both sides.

    Until 9 Oct 2026 the crops sat at fixed grid places (the middle rows, columns 1-3), and most of them fell on
    glass with dust. Tissue here: brighter than an Otsu threshold on the log of a 1/8-size copy of the image.
    """
    small = np.asarray(img[::step, ::step], np.float32)
    v = np.log1p(small[small > 0])
    hist, edges = np.histogram(v, 256)
    w0 = np.cumsum(hist); w1 = w0[-1] - w0
    m0 = np.cumsum(hist * edges[:-1]); m1 = m0[-1] - m0
    with np.errstate(divide="ignore", invalid="ignore"):
        between = w0 * w1 * (m0 / w0 - m1 / w1) ** 2
    thr = np.expm1(edges[int(np.nanargmax(between))])
    tissue = small > thr
    hs = half // step
    cy, cx = np.array(tissue.shape) / 2

    def both_sides(x, y, axis):
        X, Y = int(round(x / step)), int(round(y / step))
        win = tissue[max(Y - hs, 0):Y + hs, max(X - hs, 0):X + hs]
        if win.shape != (2 * hs, 2 * hs):
            return 0.0
        a, b = (win[:, :hs], win[:, hs:]) if axis == "X" else (win[:hs, :], win[hs:, :])
        return float(min(a.mean(), b.mean()))

    out = []
    for axis in ("X", "Y"):
        cand = []
        for (r, c), (x0, y0) in pos.items():
            if axis == "X" and (r, c + 1) in pos:
                xa, xb = x0, pos[(r, c + 1)][0]               # the overlap, along x, either way round
                band = (max(xa, xb), min(xa, xb) + tw)
                x, y = 0.5 * (band[0] + band[1]), y0 + th / 2
            elif axis == "Y" and (r + 1, c) in pos:
                ya, yb = y0, pos[(r + 1, c)][1]               # rows may run up the image
                band = (max(ya, yb), min(ya, yb) + th)
                x, y = x0 + tw / 2, 0.5 * (band[0] + band[1])
            else:
                continue
            if both_sides(x, y, axis) >= 0.9:
                cand.append((np.hypot(x / step - cx, y / step - cy), x, y, (r, c), band))
        cand.sort()
        used = set()
        for _d, x, y, rc, band in cand:
            if rc in used:
                continue
            out.append((axis, x, y, band))
            used.update({rc, (rc[0], rc[1] + 1), (rc[0] + 1, rc[1])})
            if sum(1 for q in out if q[0] == axis) == 2:
                break
    return out


def fig_seams(f):
    TW, TH, HALF = 2048, 1500, 240
    size = 40
    for i, (label, tag) in enumerate((("5% overlap (102 fields)", "ov5"), ("10% overlap (114 fields)", "bench_default"))):
        folder = Path(glob.glob(str(RUNS / tag / "scans" / "scan_*" / "area1"))[0])
        pos = _layout(folder)
        img = tifffile.memmap(str(folder / "stitched_ch385.tif"))
        seams = _tissue_seams(img, pos, TW, TH, HALF)
        y0 = 6 + i * (size + 14)
        f.label(0, y0 - 5.5, "ab"[i])
        f.text(6, y0 - 1.6, label, 5.6, DARK, bold=True)
        for j, (axis, x, y, band) in enumerate(seams):
            x, y = int(round(x)), int(round(y))
            cr = np.asarray(img[y - HALF:y + HALF, x - HALF:x + HALF], np.float32)
            lo, hi = np.percentile(cr, 1.0), np.percentile(cr, 99.7)
            a = np.clip((cr - lo) / max(hi - lo, 1.0), 0, 1)
            xx = 4.5 + j * (size + 3.5)
            f.image(xx, y0, size, size, _rgb(a))
            # where the two fields overlap (the seam band): a bar OUTSIDE the photo, under it for an X seam, to its
            # left for a Y seam (user, 9 Oct 2026: "outside the photos. Do not overlay on the photo")
            c0 = x if axis == "X" else y
            u0, u1 = (max(0.0, min(size, size * (e - (c0 - HALF)) / (2 * HALF))) for e in band)
            if axis == "X":
                f.rect(xx + u0, y0 + size + 0.6, u1 - u0, 1.1, fill="#e0a800")
            else:
                f.rect(xx - 1.7, y0 + u0, 1.1, u1 - u0, fill="#e0a800")
            f.text(xx + size / 2, y0 + size + 4.4, f"{axis} seam", 5.0, DARK, align="center")
