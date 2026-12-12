"""Draft 12 (4 Dec 2026), new Figs. 1a and 4d: sections of the 25 Nov brain as they lie (v12_export_nov25.py), each drawn
twice with the atlas over it: the single plane DeepSlice gives the image (DeepSlice 1.2.8, mouse, ensemble, angles
shared across the series, even spacing: series.json) and DEPTH's placement of each piece on its own (DEPTH as shipped,
series rules, its own outline fit; FathomScan's bent outline fit NOT applied = "DEPTH alone"). Both drawn with the
same atlas (FathomScan's kim_ccfbulb_mouse_25um) and the same code. Sections chosen by CHOICE_RULES.md (fixed before
any fit was seen).
    python v12_render_concept.py <folder with img/, series.json, depth_out.pkl> <out folder> n [n ...]"""
import json
import pickle
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage

sys.path.insert(0, "C:/Users/USER/FathomScan")
from fathomscan import atlas as A  # noqa: E402

D, OUT = Path(sys.argv[1]), Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)
NS = [int(a) for a in sys.argv[3:]]
UPX = 10.135412436724424
atlas = A.Atlas.load("kim_ccfbulb_mouse_25um")
ds = {s["filename"]: s for s in json.load(open(D / "series.json"))["slices"]}
dp = {s["filename"]: s for s in pickle.load(open(D / "depth_out.pkl", "rb"))["slices"]}
VERM, BLUE, GREY = np.array((213, 94, 0)), np.array((0, 114, 178)), np.array((150, 150, 150))


def labels_of(anch, W, H, jw, jh):
    """Atlas label of every pixel of a W x H image under a QuickNII anchoring given for a jw x jh image."""
    pl = A.placement_from_quicknii(anch, jw, jh, UPX * W / jw)
    xs = (np.arange(W) + 0.5) * UPX - W * UPX / 2
    ys = (np.arange(H) + 0.5) * UPX - H * UPX / 2
    lab, _h = A.plane_labels(pl, atlas, xs, ys, (W * UPX / 2, H * UPX / 2))
    return lab


def grey(g):
    lo, hi = np.percentile(g, [1, 99.7])
    v = np.clip((g - lo) / max(hi - lo, 1e-6), 0, 1)
    x = (255 * (1 - 0.85 * v)).astype(np.uint8)
    return np.stack([x, x, x], -1)


def draw(rgb, lab, col, domain=None):
    out = rgb.copy()
    if domain is None:
        domain = np.ones(lab.shape, bool)
    b = A.boundaries(lab) & (lab > 0) & domain
    out[b] = (0.5 * out[b] + 0.5 * GREY).astype(np.uint8)
    e = ndimage.binary_dilation(A.boundaries((lab > 0).astype(np.int32)), iterations=1) & domain
    out[e] = col
    return out


def tissue(g):
    """Tissue in the image alone: smoothed, above 0.6 of Otsu's threshold, islands of 0.3 mm2 or more, holes filled."""
    from skimage.filters import threshold_otsu
    x = ndimage.gaussian_filter(g, 2)
    m = ndimage.binary_opening(x > 0.6 * threshold_otsu(x), iterations=2)
    lab, k = ndimage.label(m)
    keep = np.isin(lab, [i + 1 for i, a in enumerate(ndimage.sum(m, lab, range(1, k + 1))) if a * UPX ** 2 >= 0.3e6])
    return ndimage.binary_fill_holes(keep)


def piece_map(s, W, H):
    """DEPTH's piece of every image pixel (its canvas cells through the debug matrix), -1 off any piece; tissue near
    a piece but outside its cells joins the nearest piece."""
    M = np.asarray(s["_debug"]["M"], float)
    cells = np.asarray(s["_debug"]["piece_cells"])
    yy, xx = np.mgrid[0:H, 0:W]
    cx = M[0, 0] * (xx + 0.5) + M[0, 1] * (yy + 0.5) + M[0, 2]
    cy = M[1, 0] * (xx + 0.5) + M[1, 1] * (yy + 0.5) + M[1, 2]
    n = cells.shape[0]
    ci, cj = np.floor(cy / (512 / n)).astype(int), np.floor(cx / (512 / n)).astype(int)
    ok = (ci >= 0) & (ci < n) & (cj >= 0) & (cj < n)
    pm = np.full((H, W), -1, int)
    pm[ok] = cells[ci[ok], cj[ok]]
    idx = ndimage.distance_transform_edt(pm < 0, return_distances=False, return_indices=True)
    near = pm[idx[0], idx[1]]
    dist = ndimage.distance_transform_edt(pm < 0) * UPX
    return np.where(dist < 600, near, -1)


info = {}
for n in NS:
    f = f"nov25_s{n:03d}.png"
    g = np.asarray(Image.open(D / "img" / f), np.float32)
    H, W = g.shape
    base = grey(g)
    d = ds[f]
    lab_ds = labels_of(d["anchoring"], W, H, d["width"], d["height"])
    Image.fromarray(draw(base, lab_ds, VERM)).save(OUT / f"s{n:03d}_deepslice.png")
    s = dp[f]
    pm = piece_map(s, W, H)
    tis = tissue(g)
    near = ndimage.distance_transform_edt(~tis) * UPX < 250
    pieces = s.get("pieces") or [{"anchoring": s["anchoring"]}]
    img = base.copy()
    for k, p in enumerate(pieces):
        lab = labels_of(p["anchoring"], W, H, s["width"], s["height"])
        img = draw(img, lab, BLUE, domain=((pm == k) if len(pieces) > 1 else True) & near)
    Image.fromarray(img).save(OUT / f"s{n:03d}_depth.png")
    Image.fromarray(base).save(OUT / f"s{n:03d}_image.png")
    info[n] = {"ap_mm_depth_series": s["plane"]["ap_c"] / 1000.0, "pieces_depth": len(pieces), "size_px": [W, H],
               "unsure": s.get("unsure"), "series_outlier": s.get("series_outlier"),
               "pieces_unsure": [bool(p.get("unsure")) for p in pieces]}
    print(n, info[n], flush=True)
json.dump(info, open(OUT / "info.json", "w"), indent=1)
