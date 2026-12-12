"""Tile layout of a VS120 scan from its residual shading: fold the high-passed log-intensity profiles at the tile
period and find the step. Writes WORK/grid_<S>.json with the folded profiles, refined periods and phases, and per-band
phases (bands of 2000 px across the other axis) to see whether the grid is regular."""
import json
import sys

import numpy as np

sys.path.insert(0, r"C:\Users\gpurunner")
from vs120_common import WORK, load  # noqa: E402

S = sys.argv[1]
_, a = load(f"scan_{S}")
img = np.asarray(a[0, 0], np.float32)
L = np.log(np.maximum(img, 1))
p20 = np.percentile(img[::8, ::8], 20)
glass = img < 2.0 * p20  # background, where shading is plain


def prof(axis, sel=None):
    m = glass if sel is None else glass & sel
    w = m.sum(axis)
    v = (L * m).sum(axis) / np.maximum(w, 1)
    v[w < 50] = np.nan
    return v


def fold(v, P, nb=None):
    v = v.copy()
    good = ~np.isnan(v)
    hp = np.full_like(v, np.nan)
    k = 61
    vv = np.where(good, v, 0)
    ww = good.astype(float)
    sm = np.convolve(vv, np.ones(k), "same") / np.maximum(np.convolve(ww, np.ones(k), "same"), 1)
    hp[good] = v[good] - sm[good]
    n = int(round(P))
    ph = np.floor(np.arange(len(v)) % P).astype(int)
    f = np.bincount(ph[good], hp[good], minlength=n + 1)[:n] / np.maximum(np.bincount(ph[good], minlength=n + 1)[:n], 1)
    return f


def best_period(v, P0):
    best = None
    for P in np.arange(P0 - 3, P0 + 3, 0.05):
        f = fold(v, P)
        s = float(np.std(f))
        if best is None or s > best[1]:
            best = (P, s)
    return best[0]


out = {}
for name, axis, P0 in (("x", 0, 631.3), ("y", 1, 456.7)):
    v = prof(axis)
    P = best_period(v, P0)
    f = fold(v, P)
    step = np.roll(f, -1) - f  # largest |step| = seam (dark edge of one tile next to bright... )
    out[name] = {"period": float(P), "fold": f.tolist(), "phase_maxstep": int(np.argmax(np.abs(step)))}
    bands = []
    other = img.shape[1 - axis] if False else img.shape[axis]
    for b0 in range(0, img.shape[0] if name == "x" else img.shape[1], 2000):
        sel = np.zeros_like(glass)
        if name == "x":
            sel[b0:b0 + 2000, :] = True
        else:
            sel[:, b0:b0 + 2000] = True
        vb = prof(axis, sel)
        if np.sum(~np.isnan(vb)) < 0.3 * len(vb):
            continue
        fb = fold(vb, P)
        sb = np.roll(fb, -1) - fb
        bands.append([b0, int(np.argmax(np.abs(sb))), float(np.std(fb))])
    out[name]["bands"] = bands
    print(S, name, "period", round(P, 2), "phase", out[name]["phase_maxstep"], "bands", bands, flush=True)
(WORK / f"grid_{S}.json").write_text(json.dumps(out))
