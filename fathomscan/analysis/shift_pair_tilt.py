"""Left-right and top-bottom balance of a lamp profile, from ABBA half-frame shift pairs.

    python shift_pair_tilt.py <profile dir or 'stored'> [out.json]

experiments/shift_pairs.py frames (8 tissue fields, 2 October 2026): at each
field, two positions half a frame apart along X, visited A B B A, then along
Y. A = mean of the two A visits, B = mean of the two B visits, so bleaching
linear in exposure count cancels. Both are dark-subtracted (the stored
offset), divided by the profile under test, and registered (phase correlation
around the nominal half-frame shift). Over the shared half frame, on tissue
(both views above their 30th percentile, 32-px cells), the log ratio of the
two views of the same tissue is what the profile leaves uncorrected between
the two halves of the frame. Its mean over cells and fields, divided by the
shift, is the residual tilt per pixel; the rms after removing it is what is
left beyond a tilt. 'stored' tests Documents/FathomScan/flat_reference_4x_*
(expanded as fathomscan.mosaic does); a directory tests its
flat_uniform_4x_ch*.npy files.
"""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage

D = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\flat_2026-10-02\shift_pairs")
REFS = Path(r"C:\Users\USER\Documents\FathomScan")
H, W = 1500, 2048
CELL = 32


def expand(ref):
    yi = np.clip((np.arange(H) * ref.shape[0]) // H, 0, ref.shape[0] - 1)
    xi = np.clip((np.arange(W) * ref.shape[1]) // W, 0, ref.shape[1] - 1)
    up = ndimage.uniform_filter(ref[np.ix_(yi, xi)].astype(np.float64), 3, mode="nearest")
    return (up / up.mean()).astype(np.float32)


def profile(ch):
    src = sys.argv[1]
    if src == "stored":
        return expand(np.load(str(REFS / f"flat_reference_4x_ch{ch}.npy")))
    p = np.load(str(Path(src) / f"flat_uniform_4x_ch{ch}.npy")).astype(np.float32)
    return p if p.shape == (H, W) else expand(p)


def hp(a):
    v = np.log1p(np.maximum(a, 0))
    return v - ndimage.gaussian_filter(v, 6)


def shift_between(a, b, nominal):
    """(dy, dx) with b(r) ~ a(r + s): where a's content sits in b, searched near `nominal`."""
    k = 4
    A, B = hp(a[::k, ::k]), hp(b[::k, ::k])
    fa, fb = np.fft.fft2(A), np.fft.fft2(B)
    c = np.real(np.fft.ifft2(fa * np.conj(fb) / np.maximum(np.abs(fa * np.conj(fb)), 1e-9)))
    best, val = None, -np.inf
    ny, nx = nominal[0] // k, nominal[1] // k
    for dy in range(ny - 6, ny + 7):
        for dx in range(nx - 6, nx + 7):
            v = c[dy % c.shape[0], dx % c.shape[1]]
            if v > val:
                best, val = (dy * k, dx * k), v
    # refine at full resolution by brute force over +-6 px on a central window
    sy, sx = best
    bestf, valf = best, -np.inf
    for ddy in range(-6, 7, 1):
        for ddx in range(-6, 7, 1):
            yy, xx = sy + ddy, sx + ddx
            ya, yb = max(0, yy), min(H, H + yy)
            xa, xb = max(0, xx), min(W, W + xx)
            pa = hp(a[ya:yb, xa:xb][::2, ::2])
            pb = hp(b[ya - yy:yb - yy, xa - xx:xb - xx][::2, ::2])
            v = float(np.mean(pa * pb) / (pa.std() * pb.std() + 1e-9))
            if v > valf:
                bestf, valf = (yy, xx), v
    return bestf, valf


idx = json.loads((D / "index.json").read_text())
dark = np.load(str(REFS / "dark_reference_bin2.npz"))["offset"].astype(np.float32)
frames = {}
for r in idx["frames"]:
    frames.setdefault((r["field"], r["axis"], r["channel"], r["side"]), []).append(
        tifffile.imread(str(D / "frames" / r["file"])).astype(np.float32) - dark)
out = {}
shifts = {}
for ch in idx["exposure_us"]:
    P = profile(ch)
    res = {"x": [], "y": []}
    for (f, axis, c, side), _ in sorted(frames.items()):
        if c != ch or side != "A":
            continue
        A = np.mean(frames[(f, axis, ch, "A")], axis=0)
        B = np.mean(frames[(f, axis, ch, "B")], axis=0)
        key = (f, axis)
        if key not in shifts:          # register once per field and axis, on 385 (most texture)
            a385 = np.mean(frames[(f, axis, "385", "A")], axis=0)
            b385 = np.mean(frames[(f, axis, "385", "B")], axis=0)
            nominal = (0, 1024) if axis == "x" else (750, 0)
            s1, v1 = shift_between(a385, b385, nominal)
            s2, v2 = shift_between(a385, b385, (-nominal[0], -nominal[1]))
            shifts[key] = s1 if v1 >= v2 else s2
        yy, xx = shifts[key]
        ya, yb = max(0, yy), min(H, H + yy)
        xa, xb = max(0, xx), min(W, W + xx)
        a = A[ya:yb, xa:xb] / P[ya:yb, xa:xb]
        b = B[ya - yy:yb - yy, xa - xx:xb - xx] / P[ya - yy:yb - yy, xa - xx:xb - xx]
        a, b = a[8:-8, 8:-8], b[8:-8, 8:-8]
        h, w = (a.shape[0] // CELL) * CELL, (a.shape[1] // CELL) * CELL
        ca = a[:h, :w].reshape(h // CELL, CELL, w // CELL, CELL)
        cb = b[:h, :w].reshape(h // CELL, CELL, w // CELL, CELL)
        ma, mb = np.median(ca, axis=(1, 3)), np.median(cb, axis=(1, 3))
        ok = (ma > np.percentile(ma, 30)) & (mb > np.percentile(mb, 30)) & (ma > 0) & (mb > 0)
        L = np.log(ma[ok] / mb[ok])
        # a's pixel (u) and b's pixel (u - s) are the same tissue: L = logR(u) - logR(u - s)
        res[axis].append({"field": f, "shift": [yy, xx], "mean": float(L.mean()), "rms_after_mean": float(L.std()),
                          "cells": int(ok.sum())})
    tx = np.mean([r["mean"] / r["shift"][1] for r in res["x"]])
    ty = np.mean([r["mean"] / r["shift"][0] for r in res["y"]])
    sx = np.std([r["mean"] / r["shift"][1] for r in res["x"]]) / np.sqrt(len(res["x"]))
    sy = np.std([r["mean"] / r["shift"][0] for r in res["y"]]) / np.sqrt(len(res["y"]))
    out[ch] = {"tilt_per_px": [float(tx), float(ty)], "tilt_se": [float(sx), float(sy)],
               "tilt_over_frame_pct": [float(100 * tx * W), float(100 * ty * H)],
               "rms_beyond_tilt_pct": [float(100 * np.mean([r["rms_after_mean"] for r in res[a]])) for a in ("x", "y")],
               "pairs": res}
    print(f"{ch}: residual tilt across the frame X {100 * tx * W:+.2f}% (SE {100 * sx * W:.2f}), "
          f"Y {100 * ty * H:+.2f}% (SE {100 * sy * H:.2f}); left after the tilt, rms "
          f"{out[ch]['rms_beyond_tilt_pct'][0]:.2f}% (X pairs) / {out[ch]['rms_beyond_tilt_pct'][1]:.2f}% (Y pairs)", flush=True)
print("shifts:", {f"{k[0]}{k[1]}": v for k, v in shifts.items()})
if len(sys.argv) > 2:
    Path(sys.argv[2]).write_text(json.dumps(out, indent=1))
