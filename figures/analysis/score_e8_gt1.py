"""E8 helpers: the experts' and DEPTH's atlas points for a section image, tissue and ventricle masks, facing.

DEPTH's placement: the replay of the E8 brain's scan (REPLAY). Each section image's crop on its slide:
experiments/E8_gt1/crops.json. Used by e8_distances.py and fig_e8_benchmark_draft.py.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

HERE = Path(__file__).resolve().parent
E8 = HERE.parent / "experiments" / "E8_gt1"
GTX = Path(r"C:/Users/USER/Downloads/GT_gt1_export")
REPLAY = Path(r"C:/FathomScan-tmp/replay_gt1_5596722")   # 9 Dec 2026: DEPTH 5596722 (piece masks + lobe pivot)
sys.path.insert(0, r"C:/FathomScan-tmp/main-d7bbc3b")
sys.path.insert(0, str(GTX))
sys.path.insert(0, str(HERE))
from fathomscan import atlas as A  # noqa: E402
import gt_results_check as C  # noqa: E402
from gt_results_read import read  # noqa: E402

UM = C.UM_PER_PX
S_, U_ = A.QUICKNII_SHAPE, A.QUICKNII_UM


# --- atlas points and labels --------------------------------------------------------------------------------------
def q2asr(q):
    return U_ * np.stack([S_[1] - q[..., 1], S_[2] - q[..., 2], S_[0] - q[..., 0]], axis=-1)


def asr2q(p):
    return np.stack([S_[0] - p[..., 2] / U_, S_[1] - p[..., 0] / U_, S_[2] - p[..., 1] / U_], axis=-1)


def label_at(vol, p):
    """Atlas index (gt_tool's volume) at asr um points; 0 outside or NaN. Rounded as gt_results_check.cut."""
    out = np.zeros(p.shape[:-1], np.int64)
    ok = ~np.isnan(p[..., 0])
    q = asr2q(p[ok])
    ml, ap, dv = np.round(q[:, 0]).astype(int), np.round(527 - q[:, 1]).astype(int), np.round(319 - q[:, 2]).astype(int)
    inside = (ml >= 0) & (ml < C.NML) & (ap >= 0) & (ap < C.NAP) & (dv >= 0) & (dv < C.NDV)
    v = np.zeros(len(q), np.int64)
    v[inside] = vol[ap[inside], dv[inside], ml[inside]]
    out[ok] = v
    return out


def anchoring_points(a, W, H, xs, ys):
    a = np.asarray(a, float)
    q = a[:3] + np.outer((xs + 0.5) / W, a[3:6]) + np.outer((ys + 0.5) / H, a[6:9])
    return q2asr(q)


def maker_points(e, W, H, version, warp=True):
    """(H, W, 3) asr um of every pixel under a GT maker's placement (plane + piece move + split clip + warp), NaN where
    the maker's atlas is empty - the same steps as gt_results_check.labels."""
    pad = version >= 3
    PX, PY = (int(np.floor(W / 2 + 0.5)), int(np.floor(H / 2 + 0.5))) if pad else (0, 0)
    own = C.owner(e, W, H)
    tis = C.tissue(e, W, H) if version >= 2 else None
    keys = list(e["pieces"])
    own = np.where(np.isin(own, [int(k) for k in keys]), own, int(keys[0]))
    yy, xx = np.mgrid[0:H, 0:W] + 0.5
    out = np.full((H, W, 3), np.nan)
    sigma = e["reach_mm"] * 1000 / UM
    a = np.asarray(e["anchoring"], float)
    for k, p in e["pieces"].items():
        m = own == int(k)
        x, y = xx[m], yy[m]
        g = C.warp([q for q in e["markers"] if str(q["k"]) == k], W, H, sigma) if warp else None
        if g is not None:
            b = C.warp_at(g, x, y)
            x, y = x + b[:, 0], y + b[:, 1]
        th = np.deg2rad(p["rot"])
        M = np.array([[np.cos(th) / p["sx"], np.sin(th) / p["sx"]], [-np.sin(th) / p["sy"], np.cos(th) / p["sy"]]])
        qc = np.array([p["cx"] + p["tx"], p["cy"] + p["ty"]])
        mm = np.array([p["cx"], p["cy"]]) - M @ qc
        ax, ay = M[0, 0] * x + M[0, 1] * y + mm[0], M[1, 0] * x + M[1, 1] * y + mm[1]
        aj, ai = np.floor(ax).astype(int) + PX, np.floor(ay).astype(int) + PY
        bad = (aj < 0) | (ai < 0) | (aj >= W + 2 * PX) | (ai >= H + 2 * PY)
        cl = np.zeros(len(x), bool)
        for q in p.get("clip", []):
            if isinstance(q, dict):
                cl |= C.in_poly(C.cut_poly(q["poly"]), ax, ay) == q["inside"]
            else:
                nx, ny, cc = q
                cl |= nx * ax + ny * ay < cc
        if tis is not None:
            cl &= ~tis[m]
        bad |= cl
        # the cut samples the pixel centre the atlas position falls in: use that centre, as the labels do
        qv = a[:3] + np.outer((np.floor(ax) + 0.5) / W, a[3:6]) + np.outer((np.floor(ay) + 0.5) / H, a[6:9])
        pts = q2asr(qv)
        pts[bad] = np.nan
        out[m] = pts
    return out


# --- pixels scored ------------------------------------------------------------------------------------------------
def tissue_mask(f, W, H):
    return np.asarray(Image.open(GTX / "gt_tool" / "owner" / f.replace(".png", "_owner.png")))[..., 1] > 127


def ventricles(f, t):
    g = np.asarray(Image.open(GTX / "rgb" / f).convert("L")).astype(float)
    edge = np.r_[g[:6].ravel(), g[-6:].ravel(), g[:, :6].ravel(), g[:, -6:].ravel()]
    tis, gl = np.percentile(g[t], 50), np.percentile(edge, 50)
    dark = (g < gl + 0.25 * (tis - gl)) & ndi.binary_erosion(t, iterations=3)
    dark = ndi.binary_opening(dark, iterations=2)
    cl, n = ndi.label(dark)
    sz = ndi.sum(dark, cl, range(1, n + 1)) * (UM / 1000) ** 2
    return np.isin(cl, [i + 1 for i, s in enumerate(sz) if s > 0.005])


# --- facing ------------------------------------------------------------------------------------------------------
def facing(a):
    """+1 / -1: which way a placement's plane normal (u x v) points along AP."""
    a = np.asarray(a, float)
    return 1 if np.cross(a[3:6], a[6:9])[1] >= 0 else -1


def mirror(P):
    """Points mirrored about the atlas's midline (the 456-voxel volume is symmetric about voxel 227.5)."""
    q = asr2q(P)
    q[..., 0] = 455.0 - q[..., 0]
    return q2asr(q)


def fit_anchoring(P, M, W, H):
    """A QuickNII anchoring fitted to asr points over pixels M (for DEPTH's plane tilts)."""
    ys, xs = np.nonzero(M & ~np.isnan(P[..., 0]))
    q = asr2q(P[ys, xs])
    X = np.column_stack([np.ones(len(xs)), (xs + 0.5) / W, (ys + 0.5) / H])
    coef, *_ = np.linalg.lstsq(X, q, rcond=None)
    return list(coef[0]) + list(coef[1]) + list(coef[2])


# --- DEPTH's placement on a GT image's pixels ---------------------------------------------------------------------
def depth_points(regs, crop, W, H, warp):
    import e8_map
    slide, secs = regs[crop["slide"]]
    R0, C0, F = crop["origin_rc"][0], crop["origin_rc"][1], crop["step"]
    cr = (R0, C0, R0 + H * F, C0 + W * F)
    best, bo = None, 0
    for s in secs:
        if not s.enabled or s.placement is None:
            continue
        r0, c0, r1, c1 = A.real_section(s).box
        ov = max(0, min(r1, cr[2]) - max(r0, cr[0])) * max(0, min(c1, cr[3]) - max(c0, cr[1]))
        ov /= (r1 - r0) * (c1 - c0)
        if ov > bo:
            best, bo = s, ov
    ys, xs = np.mgrid[0:H, 0:W]
    rows, cols = R0 + (ys.ravel() + 0.5) * F, C0 + (xs.ravel() + 0.5) * F
    out = np.full((H * W, 3), np.nan)
    if best is None:
        return out.reshape(H, W, 3), None
    p, valid = e8_map.slide_atlas_points(slide, best, rows, cols, warp)
    out[valid] = p[valid]
    return out.reshape(H, W, 3), best.number
