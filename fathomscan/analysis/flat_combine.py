"""The 4x lamp profile: the uniform slide's shape, the tissue's tilt.

    python flat_combine.py

A uniform slide that has its own gradient cannot fix a profile's linear tilt
(the lamp's tilt and the slide's gradient trade one for the other exactly), and
this slide varies +/-6% at the mm scale. Shifted views of the same tissue can:
they compare the profile at two places in the frame. So the profile is the
uniform slide's (analysis/uniform_flat.py) times a smooth correction, a cubic
in log over the frame, fitted to the ABBA half-frame shift pairs of
experiments/shift_pairs.py (8 fields x X and Y, all three channels): each 32-px
cell of tissue seen in both views gives  L = logR(q) - logR(q - s),  and the
cubic's differences are fitted to those by iteratively reweighted least
squares (Huber, 2%).

Out-of-sample checks on e3_B1 (1 October, not used in the fit): column seams
(serpentine, so bleaching cancels) and row seams, as the mean log ratio of the
two tiles' views of their shared tissue; and the row-seam brightness metric.
Writes flat_final_4x_ch*.npy (full resolution, mean 1) and flat_combine.json.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
ROOT = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\flat_2026-10-02")
SOLVED, PAIRS = ROOT / "solved", ROOT / "shift_pairs"
REFS = Path(r"C:\Users\USER\Documents\FathomScan")
RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
H, W = 1500, 2048
CELL = 32
DEG = 3


def basis(u, v):
    """Polynomial terms of degree 1..DEG in normalised frame coordinates (no constant)."""
    x, y = (np.asarray(u, float) - W / 2) / (W / 2), (np.asarray(v, float) - H / 2) / (H / 2)
    cols = [x ** i * y ** j for i in range(DEG + 1) for j in range(DEG + 1 - i) if i + j > 0]
    return np.stack(cols, -1)


def cells_from_pairs(F):
    """(q_y, q_x, s_y, s_x, L) for every tissue cell of every shift pair, profile F applied."""
    idx = json.loads((PAIRS / "index.json").read_text())
    dark = np.load(str(REFS / "dark_reference_bin2.npz"))["offset"].astype(np.float32)
    frames = {}
    for r in idx["frames"]:
        frames.setdefault((r["field"], r["axis"], r["channel"], r["side"]), []).append(
            tifffile.imread(str(PAIRS / "frames" / r["file"])).astype(np.float32) - dark)
    shifts = {"x": (-1, 1024), "y": (-750, -1)}          # measured by shift_pair_tilt.py, every field
    out = {}
    for ch in idx["exposure_us"]:
        rows = []
        for (f, axis, c, side) in sorted(frames):
            if c != ch or side != "A":
                continue
            A = np.mean(frames[(f, axis, ch, "A")], axis=0) / F[ch]
            B = np.mean(frames[(f, axis, ch, "B")], axis=0) / F[ch]
            sy, sx = shifts[axis]
            ya, yb = max(0, sy), min(H, H + sy)
            xa, xb = max(0, sx), min(W, W + sx)
            a = A[ya:yb, xa:xb][8:-8, 8:-8]
            b = B[ya - sy:yb - sy, xa - sx:xb - sx][8:-8, 8:-8]
            h, w = (a.shape[0] // CELL) * CELL, (a.shape[1] // CELL) * CELL
            ma = np.median(a[:h, :w].reshape(h // CELL, CELL, w // CELL, CELL), axis=(1, 3))
            mb = np.median(b[:h, :w].reshape(h // CELL, CELL, w // CELL, CELL), axis=(1, 3))
            ok = (ma > np.percentile(ma, 30)) & (mb > np.percentile(mb, 30)) & (ma > 0) & (mb > 0)
            iy, ix = np.nonzero(ok)
            qy = ya + 8 + (iy + 0.5) * CELL
            qx = xa + 8 + (ix + 0.5) * CELL
            L = np.log(ma[ok] / mb[ok])
            rows.append(np.stack([qy, qx, np.full_like(qy, sy), np.full_like(qx, sx), L], 1))
        out[ch] = np.concatenate(rows)
    return out


def fit(cells, delta=0.02, rounds=10):
    qy, qx, sy, sx, L = cells.T
    X = basis(qx, qy) - basis(qx - sx, qy - sy)
    wts = np.ones(len(L))
    for _ in range(rounds):
        sw = np.sqrt(wts)
        c, *_ = np.linalg.lstsq(X * sw[:, None], L * sw, rcond=None)
        r = L - X @ c
        wts = np.where(np.abs(r) <= delta, 1.0, delta / np.maximum(np.abs(r), 1e-12))
    return c, float(np.sqrt(np.mean((L - X @ c) ** 2))), float(np.sqrt(np.mean(L ** 2)))


def correction(c):
    v, u = np.mgrid[0:H, 0:W]
    return np.exp(basis(u + 0.5, v + 0.5) @ c).astype(np.float32)


def positions(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))
    return out


def scan_tests(tag, ch, P, dark):
    """Column- and row-seam mean log ratios (tile vs its right / upper neighbour), and the row-seam metric."""
    S = next((RUNS / tag / "scans").glob("scan_*/area1"))
    pos = positions(S / "TileConfiguration_ch385.txt")
    cache = {}

    def tile(k):
        if k not in cache:
            cache[k] = (tifffile.imread(str(S / f"r{k[0]:03d}_c{k[1]:03d}_ch{ch}.tif")).astype(np.float32) - dark) / P
        return cache[k]
    res = {"x": [], "y": [], "dim": []}
    for (r, c), (px, py) in sorted(pos.items()):
        for axis, nb in (("x", (r, c + 1)), ("y", (r + 1, c))):
            if nb not in pos:
                continue
            dx, dy = int(round(pos[nb][0] - px)), int(round(pos[nb][1] - py))
            ya, yb, xa, xb = max(0, dy), min(H, dy + H), max(0, dx), min(W, dx + W)
            a = ndimage.uniform_filter(tile((r, c))[ya:yb, xa:xb][8:-8, 8:-8], 9)
            b = ndimage.uniform_filter(tile(nb)[ya - dy:yb - dy, xa - dx:xb - dx][8:-8, 8:-8], 9)
            ok = (a > np.percentile(a, 40)) & (b > np.percentile(b, 40))
            if ok.sum() > 2000:
                res[axis].append(float(np.median(np.log(a[ok] / b[ok]))))
            if axis == "y" and r < 4 and c < 6:
                ov = yb - ya
                lo, up = tile((r, c)), tile(nb)
                xs = slice(300, W - 300)
                strip = 0.5 * (np.median(lo[3:ov - 3, xs], 0) + np.median(up[H - ov + 3:H - 3, xs], 0))
                above = np.median(up[H - 4 * ov:H - 2 * ov, xs], 0)
                below = np.median(lo[2 * ov:4 * ov, xs], 0)
                okk = (above > np.percentile(above, 40)) & (below > np.percentile(below, 40)) & (strip > 0)
                if okk.sum() > 100:
                    res["dim"].append(float(np.median(strip[okk] / (0.5 * (above[okk] + below[okk])))))
    return {"x_mean_pct": 100 * float(np.mean(res["x"])), "x_rms_pct": 100 * float(np.sqrt(np.mean(np.square(res["x"])))),
            "y_mean_pct": 100 * float(np.mean(res["y"])), "y_rms_pct": 100 * float(np.sqrt(np.mean(np.square(res["y"])))),
            "row_seam_brightness": float(np.median(res["dim"])), "n": [len(res["x"]), len(res["y"]), len(res["dim"])]}


def expand(ref):
    yi = np.clip((np.arange(H) * ref.shape[0]) // H, 0, ref.shape[0] - 1)
    xi = np.clip((np.arange(W) * ref.shape[1]) // W, 0, ref.shape[1] - 1)
    up = ndimage.uniform_filter(ref[np.ix_(yi, xi)].astype(np.float64), 3, mode="nearest")
    return (up / up.mean()).astype(np.float32)


CH = ("385", "473", "568")
F_u = {ch: np.load(str(SOLVED / f"flat_uniform_4x_ch{ch}.npy")).astype(np.float32) for ch in CH}
cells = cells_from_pairs(F_u)
report = {}
dark_ref = np.load(str(REFS / "dark_reference_bin2.npz"))
F_final = {}
for ch in CH:
    c, rms_after, rms_before = fit(cells[ch])
    corr = correction(c)
    Ff = F_u[ch] * corr
    Ff = (Ff / Ff.mean()).astype(np.float32)
    F_final[ch] = Ff
    np.save(str(ROOT / "solved" / f"flat_final_4x_ch{ch}.npy"), Ff)
    report[ch] = {"coef": c.tolist(), "pair_rms_before_pct": 100 * rms_before, "pair_rms_after_pct": 100 * rms_after,
                  "correction_range": [float(corr.min() / corr.mean()), float(corr.max() / corr.mean())],
                  "cells": int(len(cells[ch]))}
    print(f"{ch}: {len(cells[ch])} cells; shift-pair rms {100 * rms_before:.2f}% -> {100 * rms_after:.2f}% after the cubic; "
          f"correction spans {report[ch]['correction_range'][0]:.3f}-{report[ch]['correction_range'][1]:.3f}", flush=True)
# out of sample: two E3 scans the fit never saw
for tag in ("e3_B1", "e3_D3"):
    for ch in CH:
        dark = (dark_ref["offset"] + dark_ref["rate"] * {"385": 4e-3, "473": 10e-3, "568": 20e-3}[ch]).astype(np.float32)
        rows = {}
        for name, P in (("stored", expand(np.load(str(REFS / f"flat_reference_4x_ch{ch}.npy")))),
                        ("uniform", F_u[ch]), ("final", F_final[ch])):
            rows[name] = scan_tests(tag, ch, P, dark)
        report.setdefault("scans", {}).setdefault(tag, {})[ch] = rows
        print(f"{tag} {ch}: " + "  |  ".join(
            f"{n}: col {v['x_mean_pct']:+.1f}% (rms {v['x_rms_pct']:.1f}), row {v['y_mean_pct']:+.1f}% (rms {v['y_rms_pct']:.1f}), "
            f"row-seam {v['row_seam_brightness']:.3f}" for n, v in rows.items()), flush=True)
(ROOT / "solved" / "flat_combine.json").write_text(json.dumps(report, indent=1))
