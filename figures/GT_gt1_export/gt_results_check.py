"""Check a gt_tool.html results file: rebuild every section's atlas labels in Python from what was saved (QuickNII
anchoring, pieces' moves and clips, splits, warp points) and compare them with the labels the page saved.

    python gt_results_check.py ..\\gt_results_RH_gt1_pilot_start.json

The rebuild uses only the atlas volume, the owner maps (gt_tool\\) and the entry - not the page's own output - so
a match means the saved labels follow from the saved placement and can be regenerated (e.g. at another resolution).
"""

import gzip
import sys

import numpy as np
from PIL import Image

from gt_results_read import HERE, read

NAP, NDV, NML, GRID, UM_PER_PX = 528, 320, 456, 4, 10.14


def volume():
    b = gzip.decompress((HERE / "gt_tool" / "atlas_idx_u16.gz").read_bytes())
    return np.frombuffer(b, "<u2").reshape(NAP, NDV, NML)


def cut(vol, a, W, H, pad=False):
    """The plane on the image's grid; pad (version 3, 7 Dec 2026): also half the image's size beyond each border.
    Returns (cut, PX, PY): pixel (j, i) of the image is cut[i + PY, j + PX]."""
    PX, PY = (int(np.floor(W / 2 + 0.5)), int(np.floor(H / 2 + 0.5))) if pad else (0, 0)   # JS Math.round
    x = ((np.arange(-PX, W + PX) + 0.5) / W)[None, :]
    y = ((np.arange(-PY, H + PY) + 0.5) / H)[:, None]
    px, py, pz = (a[i] + x * a[3 + i] + y * a[6 + i] for i in range(3))
    ml, ap, dv = np.round(px).astype(int), np.round(527 - py).astype(int), np.round(319 - pz).astype(int)
    ok = (ml >= 0) & (ml < NML) & (ap >= 0) & (ap < NAP) & (dv >= 0) & (dv < NDV)
    out = np.zeros(ok.shape, np.uint16)
    out[ok] = vol[ap[ok], dv[ok], ml[ok]]
    return out, PX, PY


def cut_poly(pts):
    """gt_tool.html cutPoly: a cut through several points run on straight past its ends, closed round its negative side."""
    E, F = 1e6, 1e7
    a, b, c, d = pts[0], pts[1], pts[-2], pts[-1]
    u0 = np.hypot(b[0] - a[0], b[1] - a[1]) or 1
    u1 = np.hypot(d[0] - c[0], d[1] - c[1]) or 1
    s = [a[0] - E * (b[0] - a[0]) / u0, a[1] - E * (b[1] - a[1]) / u0]
    e = [d[0] + E * (d[0] - c[0]) / u1, d[1] + E * (d[1] - c[1]) / u1]
    L = np.hypot(e[0] - s[0], e[1] - s[1]) or 1
    m = [(e[1] - s[1]) / L, -(e[0] - s[0]) / L]
    return [s, *[list(q) for q in pts], e, [e[0] + F * m[0], e[1] + F * m[1]], [s[0] + F * m[0], s[1] + F * m[1]]]


def in_poly(Pl, x, y):
    """gt_tool.html inPoly (even-odd), vectorised with the same arithmetic."""
    r = np.zeros(np.shape(x), bool)
    j = len(Pl) - 1
    for i in range(len(Pl)):
        xi, yi, xj, yj = Pl[i][0], Pl[i][1], Pl[j][0], Pl[j][1]
        if yi != yj:
            r ^= ((yi > y) != (yj > y)) & (x < (xj - xi) * (y - yi) / (yj - yi) + xi)
        j = i
    return r


def owner(e, W, H):
    f = HERE / "gt_tool" / "owner" / e["file"].replace(".png", "_owner.png")
    own = np.asarray(Image.open(f)).astype(np.int64) if f.exists() else np.ones((H, W), np.int64)
    if own.ndim == 3:                                     # since 4 Dec 2026: red = owner, green = tissue
        own = own[..., 0]
    own = own.copy()
    if own.shape != (H, W):
        own = np.ones((H, W), np.int64)
    yy, xx = np.mgrid[0:H, 0:W] + 0.5
    for s in e.get("splits", []):
        if len(s.get("pts") or []) > 2:                   # a cut through several points (version 3)
            own[(own == s["k"]) & in_poly(cut_poly(s["pts"]), xx, yy)] = s["nk"]
            continue
        nx, ny = -(s["y2"] - s["y1"]), s["x2"] - s["x1"]
        own[(own == s["k"]) & (nx * (xx - s["x1"]) + ny * (yy - s["y1"]) < 0)] = s["nk"]
    return own


def warp(mk, W, H, sigma):
    """sigma: the section's reach in px; a point with its own reach "r" (mm, version 3, 7 Dec 2026) uses that."""
    if not mk:
        return None
    d = np.array([[m["dx"], m["dy"]] for m in mk])
    r = np.array([[m["sx"] - m["dx"], m["sy"] - m["dy"]] for m in mk])
    sg = np.array([m["r"] * 1000 / UM_PER_PX if m.get("r") is not None else sigma for m in mk])
    K = np.exp(-((d[:, None] - d[None]) ** 2).sum(-1) / (2 * sg[None, :] * sg[None, :])) + 1e-6 * np.eye(len(mk))
    w = np.linalg.solve(K, r)
    gw, gh = -(-W // GRID) + 1, -(-H // GRID) + 1
    gy, gx = np.mgrid[0:gh, 0:gw] * GRID
    e = np.exp(-((gx[..., None] - d[:, 0]) ** 2 + (gy[..., None] - d[:, 1]) ** 2) / (2 * sg * sg))
    return (e @ w).astype(np.float32)                     # (gh, gw, 2), as the page's Float32 grid


def warp_at(g, x, y):
    gh, gw = g.shape[:2]
    fx = np.clip(x / GRID, 0, gw - 1.0001)
    fy = np.clip(y / GRID, 0, gh - 1.0001)
    ix, iy = np.floor(fx).astype(int), np.floor(fy).astype(int)
    tx, ty = (fx - ix)[..., None], (fy - iy)[..., None]
    g = g.astype(np.float64)
    return ((g[iy, ix] * (1 - tx) + g[iy, ix + 1] * tx) * (1 - ty)
            + (g[iy + 1, ix] * (1 - tx) + g[iy + 1, ix + 1] * tx) * ty)


def tissue(e, W, H):
    """The owner map's green channel (gt_tool_prepare.py, 4 Dec 2026), or None."""
    f = HERE / "gt_tool" / "owner" / e["file"].replace(".png", "_owner.png")
    a = np.asarray(Image.open(f)) if f.exists() else None
    return a[..., 1] > 127 if a is not None and a.ndim == 3 and a.shape[:2] == (H, W) else None


def labels(vol, e, W, H, no_cut_on_tissue=False, pad=False):
    """no_cut_on_tissue: results saved by gt_tool.html version >= 2 (4 Dec 2026) - a split's cut never empties tissue.
    pad: version >= 3 (7 Dec 2026) - the plane is cut beyond the image's borders too."""
    c, PX, PY = cut(vol, e["anchoring"], W, H, pad)
    own = owner(e, W, H)
    tis = tissue(e, W, H) if no_cut_on_tissue else None
    keys = list(e["pieces"])
    own = np.where(np.isin(own, [int(k) for k in keys]), own, int(keys[0]))
    yy, xx = np.mgrid[0:H, 0:W] + 0.5
    out = np.zeros((H, W), np.uint16)
    sigma = e["reach_mm"] * 1000 / UM_PER_PX
    for k, p in e["pieces"].items():
        m = own == int(k)
        x, y = xx[m], yy[m]
        g = warp([q for q in e["markers"] if str(q["k"]) == k], W, H, sigma)
        if g is not None:
            b = warp_at(g, x, y)
            x, y = x + b[:, 0], y + b[:, 1]
        th = np.deg2rad(p["rot"])
        M = np.array([[np.cos(th) / p["sx"], np.sin(th) / p["sx"]], [-np.sin(th) / p["sy"], np.cos(th) / p["sy"]]])
        q = np.array([p["cx"] + p["tx"], p["cy"] + p["ty"]])
        mm = np.array([p["cx"], p["cy"]]) - M @ q
        ax, ay = M[0, 0] * x + M[0, 1] * y + mm[0], M[1, 0] * x + M[1, 1] * y + mm[1]
        aj, ai = np.floor(ax).astype(int) + PX, np.floor(ay).astype(int) + PY
        bad = (aj < 0) | (ai < 0) | (aj >= c.shape[1]) | (ai >= c.shape[0])
        cl = np.zeros(len(x), bool)
        for q in p.get("clip", []):
            if isinstance(q, dict):                       # a cut through several points: {poly, inside}
                cl |= in_poly(cut_poly(q["poly"]), ax, ay) == q["inside"]
            else:
                nx, ny, cc = q
                cl |= nx * ax + ny * ay < cc
        if tis is not None:
            cl &= ~tis[m]
        bad |= cl
        v = np.zeros(len(x), np.uint16)
        v[~bad] = c[ai[~bad], aj[~bad]]
        out[m] = v
    return out


def main():
    res, secs = read(sys.argv[1])
    import json
    onto = json.loads((HERE / "gt_tool" / "ontology.json").read_text(encoding="utf-8"))
    ids = np.array([o["id"] for o in onto], np.int64)
    vol = volume()
    for f, (e, lab) in secs.items():
        if lab is None:
            print(f"  {f}: no labels saved")
            continue
        H, W = lab.shape
        mine = ids[labels(vol, e, W, H, res.get("version", 1) >= 2, res.get("version", 1) >= 3)]
        diff = mine != lab
        print(f"  {f}: {W}x{H}, {int((lab > 0).sum())} px in the brain, {int(diff.sum())} px differ "
              f"({100 * diff.mean():.4f} %), {len(np.unique(lab)) - 1} structures")


if __name__ == "__main__":
    main()
