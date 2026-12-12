"""Stitching accuracy against seam-straddling reference frames - the z-matched version for objectives whose
depth of field is shallower than the focus differences between neighbouring fields (10x, 2026-10-06).

Same method and output as seam_truth.py, but every seam has two more frames at the SAME stage position
(seamref10x.py zpair=1): one at field A's imaged height (_za) and one at field B's (_zb). Each side of
the seam is registered from the frame taken at its own field's height, so the frame and the tile show the
same optical section. Valid only if a focus move does not move the image sideways: the control frames
(tile centres, taken 3 um below and above) measure that directly and it is reported.

Original description follows.

Stitching accuracy against seam-straddling reference frames.

    python seam_truth.py <seam_reference dir> [fiji=<registered TileConfiguration>] [scan=<area dir>] [out=<name>]

The reference frames (experiments/seam_reference.py) are single exposures
centred on each seam of a FathomScan scan. For a seam between tiles A and B:

  truth      register the part of the frame that lies in A against raw tile A
             (offset oA) and the part in B against raw tile B (oB): tile B's
             origin sits at oA - oB in A's pixels. One exposure, so this does
             not depend on the stage, the overlap, or any stitcher.
  FathomScan register the frame's two sides, each clear of every overlap zone,
             against the delivered mosaic (stitched_ch385.tif): if the mosaic
             placed B correctly relative to A both sides land at the same
             offset, and the difference is the seam's placement error as
             delivered. The frame is first rotated as the renderer rotates
             tiles; the sense of that rotation is taken from the control
             frames (at tile centres, where the true difference is zero).
  stage      the nominal placement (TileConfiguration: stage positions at the
             calibrated scale) minus the truth.
  Fiji       Grid/Collection's registered positions minus the truth.

Offsets: phase correlation (integer), refined by a quadratic fit to normalised
cross-correlation (sub-pixel), on high-passed images. A side with too little
texture (NCC below MIN_NCC) is not scored. Writes <dir>/seam_truth.json.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage as ndi

REF = Path(sys.argv[1]).resolve()
OPTS = dict(a.split("=", 1) for a in sys.argv[2:])
MIN_NCC = 0.5
EDGE = 40        # px kept clear of a frame's edge, so the search can move
PAD = 30         # px kept clear of an overlap zone when reading the mosaic
# fused=<tif> fused_layout=<registered TileConfiguration>: instead score another
# stitcher's fused image (no rotation, tiles at the layout's positions) with the
# same mosaic-side method - a check of the method, since that stitcher's error
# is also known directly from its layout.
FUSED = OPTS.get("fused")
# out=<file name>: where to write (default seam_truth.json, or seam_truth_fused.json with fused=)
OUTNAME = OPTS.get("out") or "seam_truth_zpair.json"

index = json.loads((REF / "index.json").read_text())
# scan=<area folder>: score another scan of the same grid against these frames (the truth is
# re-registered against THAT scan's raw tiles, so its own stage placement is what is judged)
SCAN = Path(OPTS.get("scan") or index["scan"])
with tifffile.TiffFile(str(SCAN / "stitched_ch385.tif")) as _t:
    meta = json.loads(_t.pages[0].description)["fathomscan"]
UPP = meta["um_per_px"]
X0, Y0, X1, Y1 = meta["stage_rect_um"]
ROT = 0.0 if FUSED else meta["rotation_deg"]
M = tifffile.imread(FUSED) if FUSED else tifffile.memmap(str(SCAN / "stitched_ch385.tif"))


def read_layout(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)\)", line.strip())
        if m:                                         # stored as (row, col) = (y, x)
            out[(int(m.group(1)), int(m.group(2)))] = np.array([float(m.group(4)), float(m.group(3))])
    return out


nominal = read_layout(SCAN / "TileConfiguration_ch385.txt")
fiji = read_layout(OPTS["fiji"]) if "fiji" in OPTS else {}
if FUSED:
    fused_layout = read_layout(OPTS["fused_layout"])
    fused_min = np.min(np.array(list(fused_layout.values())), axis=0)   # the fused image's origin
frames = index["frames"]
FH, FW = tifffile.imread(str(REF / "frames" / frames[0]["file"])).shape
TSZ = np.array([FH, FW], float)
STEP_X = abs((nominal[(0, 1)] - nominal[(0, 0)])[1])
STEP_Y = abs((nominal[(1, 0)] - nominal[(0, 0)])[0])
OV = np.array([FH - STEP_Y, FW - STEP_X])             # overlap widths, px (y, x)


# lp=<px>: also blur this much before matching (band-pass). At 10x the 385-nm tiles are dim enough that
# pixel noise dominates a high-passed frame, and the stitched mosaic's resampling has smoothed its noise.
LP = float(OPTS.get("lp", 0))


def hp(a):
    a = a.astype(np.float32)
    a = (ndi.gaussian_filter(a, LP) if LP > 0 else a) - ndi.gaussian_filter(a, 25)
    return a / (a.std() + 1e-6)


_tiles = {}


def tile(rc):
    if rc not in _tiles:
        _tiles[rc] = hp(tifffile.imread(str(SCAN / f"r{rc[0]:03d}_c{rc[1]:03d}_ch385.tif")))
    return _tiles[rc]


def ncc(a, b):
    a = a - a.mean()
    b = b - b.mean()
    return float((a * b).sum() / (np.sqrt((a * a).sum() * (b * b).sum()) + 1e-12))


def shift(a, b):
    """d (dy, dx) with a[p] ~ b[p + d] for same-shape arrays, and the NCC there."""
    win = np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1])).astype(np.float32)
    A, B = np.fft.fft2(a * win), np.fft.fft2(b * win)
    R = B * np.conj(A)
    r = np.fft.ifft2(R / (np.abs(R) + 1e-9)).real
    i = np.array(np.unravel_index(np.argmax(r), r.shape))
    d0 = np.where(i > np.array(r.shape) // 2, i - np.array(r.shape), i)
    h, w = a.shape
    pad = 3 + int(np.abs(d0).max())
    vals, pts = [], []
    for dy in range(-2, 3):                            # NCC on a 5x5 neighbourhood
        for dx in range(-2, 3):
            sy, sx = d0[0] + dy, d0[1] + dx
            ay0, ay1 = max(0, -sy) + pad, min(h, h - sy) - pad
            ax0, ax1 = max(0, -sx) + pad, min(w, w - sx) - pad
            if ay1 - ay0 < 50 or ax1 - ax0 < 50:
                return None, 0.0
            vals.append(ncc(a[ay0:ay1, ax0:ax1], b[ay0 + sy:ay1 + sy, ax0 + sx:ax1 + sx]))
            pts.append((dy, dx))
    P = np.array(pts, float)
    X = np.c_[np.ones(len(P)), P[:, 0], P[:, 1], P[:, 0] ** 2, P[:, 1] ** 2, P[:, 0] * P[:, 1]]
    c = np.linalg.lstsq(X, np.array(vals), rcond=None)[0]
    H = np.array([[2 * c[3], c[5]], [c[5], 2 * c[4]]])
    try:
        sub = -np.linalg.solve(H, c[1:3])
    except np.linalg.LinAlgError:
        sub = np.zeros(2)
    if np.abs(sub).max() > 1.5:                        # not a peak: keep the integer answer
        sub = np.zeros(2)
    return d0 + sub, float(max(vals))


def offset(patch, target, guess):
    """o with patch[p] ~ target[p + o], searched around a guess."""
    g = np.round(guess).astype(int)
    h, w = patch.shape
    if g[0] < 0 or g[1] < 0 or g[0] + h > target.shape[0] or g[1] + w > target.shape[1]:
        return None, 0.0
    d, q = shift(patch, np.asarray(target[g[0]:g[0] + h, g[1]:g[1] + w], np.float32))
    return (None, q) if d is None else (g + d, q)


# self-test of the conventions: an exact shift, then a sub-pixel one
_img = ndi.gaussian_filter(np.random.default_rng(0).normal(size=(600, 700)).astype(np.float32), 2)
_pa = _img[100:400, 150:450]
_o, _ = offset(_pa, _img, np.array([97.0, 154.0]))
assert _o is not None and np.allclose(_o, [100, 150], atol=0.05), f"offset self-test: {_o}"
_o, _ = offset(_pa, ndi.shift(_img, (0.3, -0.6), order=3), np.array([100.0, 150.0]))
assert np.allclose(_o, [100.3, 149.4], atol=0.08), f"sub-pixel self-test: {_o}"


def rotmap(deg):
    """Matrix taking a raw (dy, dx) vector to where ndi.rotate(., deg) moves it."""
    if deg == 0:
        return np.eye(2)
    img = np.zeros((401, 401), np.float32)
    img[200, 300] = 1.0                                # 100 px right of the centre
    cy, cx = ndi.center_of_mass(ndi.rotate(img, 50 * deg, reshape=False, order=1))
    a = np.arctan2(cy - 200, cx - 200) / 50            # exaggerated 50x to measure, then scaled back
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, s], [-s, c]])                 # (0, 1) -> (s, c); (1, 0) -> (c, -s)


def sides(fr):
    """The frame's two parts clear of every overlap zone: [(rows, cols), ...],
    the first on the low-index side along the seam axis."""
    clear_y = slice(int(OV[0] + PAD), int(FH - OV[0] - PAD))
    clear_x = slice(int(OV[1] + PAD), int(FW - OV[1] - PAD))
    if fr["kind"] == "centre":                         # two thirds of one tile
        return [(clear_y, slice(int(OV[1] + PAD), FW // 3)),
                (clear_y, slice(2 * FW // 3, int(FW - OV[1] - PAD)))]
    if fr["kind"] == "x":
        return [(clear_y, slice(EDGE, int((FW - OV[1]) / 2 - PAD))),
                (clear_y, slice(int((FW + OV[1]) / 2 + PAD), FW - EDGE))]
    return [(slice(EDGE, int((FH - OV[0]) / 2 - PAD)), clear_x),
            (slice(int((FH + OV[0]) / 2 + PAD), FH - EDGE), clear_x)]


def mosaic_sides(R, fr, sense):
    """Frame-origin offsets of the frame's two sides against the mosaic; each side read from the frame
    at its own field's height (R = {"a": .., "b": ..}; for a control, a = 3 um below, b = above)."""
    if FUSED and (tuple(fr["a"]) not in fused_layout
                  or (fr["b"] is not None and tuple(fr["b"]) not in fused_layout)):
        return [(None, 0.0), (None, 0.0)]              # that stitcher never had one of the tiles
    rot = {k: hp(ndi.rotate(v, sense * ROT, reshape=False, order=1) if sense else v) for k, v in R.items()}
    if fr["b"] is None:
        order = ("a", "b")
    else:
        ax = 1 if fr["kind"] == "x" else 0
        order = ("b", "a") if (nominal[tuple(fr["b"])] - nominal[tuple(fr["a"])])[ax] < 0 else ("a", "b")
    if FUSED:                                          # between the two tiles as that stitcher placed them
        a = fused_layout[tuple(fr["a"])]
        g = (a if fr["b"] is None else (a + fused_layout[tuple(fr["b"])]) / 2) - fused_min
    else:
        g = np.array([(Y1 - fr["y_actual"]) / UPP, (fr["x_actual"] - X0) / UPP]) - TSZ / 2
    out = []
    for sl, which in zip(sides(fr), order):
        Rr = rot[which]
        st = np.array([sl[0].start, sl[1].start])
        o, q = offset(Rr[sl], M, g + st)
        out.append((None if o is None else o - st, q))
    return out


def truth_offset(R, fr):
    """True origin of B in A's raw pixels, from the frame's parts inside A and B - each part from the
    frame taken at that field's own height. R: {"a": frame at za, "b": frame at zb}."""
    a, b = tuple(fr["a"]), tuple(fr["b"])
    step = nominal[b] - nominal[a]
    res = []
    for rc, e, side in ((a, step / 2, "a"), (b, -step / 2, "b")):   # frame origin sits at e in tile rc
        Rh = hp(R[side])
        y0, y1 = int(max(0, -e[0]) + EDGE), int(min(FH, FH - e[0]) - EDGE)
        x0, x1 = int(max(0, -e[1]) + EDGE), int(min(FW, FW - e[1]) - EDGE)
        o, q = offset(Rh[y0:y1, x0:x1], tile(rc), e + np.array([y0, x0]))
        res.append((None if o is None else o - np.array([y0, x0]), q))
    (oa, qa), (ob, qb) = res
    return (None, min(qa, qb)) if oa is None or ob is None else (oa - ob, min(qa, qb))


def load(fr):
    return {k: tifffile.imread(str(REF / "frames" / fr["file_z" + k])).astype(np.float32) for k in ("a", "b")}


def focus_wobble(fr):
    """How far the image moved sideways between the control's two heights (6 um apart), px."""
    R = load(fr)
    d, q = shift(hp(R["a"])[EDGE:-EDGE, EDGE:-EDGE], hp(R["b"])[EDGE:-EDGE, EDGE:-EDGE])
    return (None, q) if d is None else (float(np.hypot(*d)), q)


controls = [f for f in frames if f["kind"] == "centre"]
wob = [focus_wobble(f) for f in controls]
print("focus wobble: image shift between frames 6 um apart in focus, px:",
      [f"{w:.2f} (q {q:.2f})" if w is not None else "-" for w, q in wob])
seams = [f for f in frames if f["kind"] != "centre"]
sense_test = {}
for sense in ((0,) if FUSED else (0, 1, -1)):          # a fused image from elsewhere is unrotated
    e = []
    for fr in controls:
        (o1, q1), (o2, q2) = mosaic_sides(load(fr), fr, sense)
        if o1 is not None and o2 is not None and min(q1, q2) >= MIN_NCC:
            e.append(float(np.hypot(*(o2 - o1))))
    sense_test[sense] = (float(np.median(e)) if e else float("inf"), len(e))
SENSE = min(sense_test, key=lambda s: sense_test[s][0])
print("controls: median |difference| between the sides against the mosaic, px:",
      {s: f"{v[0]:.3f} (n {v[1]})" for s, v in sense_test.items()}, "-> rotation sense", SENSE)
RM = rotmap(SENSE * ROT)

rows = []
for fr in seams:
    R = load(fr)
    T, qt = (None, 0.0) if FUSED else truth_offset(R, fr)   # the truth is already in seam_truth.json
    (m1, q1), (m2, q2) = mosaic_sides(R, fr, SENSE)
    a, b = tuple(fr["a"]), tuple(fr["b"])
    step = nominal[b] - nominal[a]
    row = {"kind": fr["kind"], "a": fr["a"], "b": fr["b"], "q_truth": qt, "q_mosaic": min(q1, q2)}
    if T is not None and qt >= MIN_NCC:
        row["truth_px"] = T.tolist()
        row["stage_err_um"] = ((step - RM @ T) * UPP).tolist()
        if a in fiji and b in fiji:
            row["fiji_err_um"] = (((fiji[b] - fiji[a]) - T) * UPP).tolist()
    if m1 is not None and m2 is not None and min(q1, q2) >= MIN_NCC:
        ax = 1 if fr["kind"] == "x" else 0
        # mB - mA = (placed B - placed A) - true offset; B is on the low-index
        # side of the frame when the nominal step to it is negative
        row["fathomscan_err_um"] = (((m1 - m2) if step[ax] < 0 else (m2 - m1)) * UPP).tolist()
    rows.append(row)

summary = {}
for key in ("fathomscan_err_um", "stage_err_um", "fiji_err_um"):
    for sel in (None, "x", "y"):
        v = np.sort([np.hypot(*r[key]) for r in rows if key in r and sel in (None, r["kind"])])
        if not len(v):
            continue
        s = {"n": int(len(v)), "median_um": float(np.median(v)),
             "p90_um": float(v[int(.9 * (len(v) - 1))]), "max_um": float(v[-1])}
        summary[key + ("" if sel is None else "_" + sel)] = s
        print(f"{key:18s} {sel or 'all':3s} n {s['n']:3d}  median {s['median_um']:6.2f} um  "
              f"p90 {s['p90_um']:6.2f}  max {s['max_um']:6.2f}")
ctrl = []
for fr in controls:
    (o1, q1), (o2, q2) = mosaic_sides(load(fr), fr, SENSE)
    if o1 is not None and o2 is not None:
        ctrl.append({"a": fr["a"], "diff_um": ((o2 - o1) * UPP).tolist(), "q": min(q1, q2)})
print("controls (true difference 0), um:", [f"{np.hypot(*c['diff_um']):.2f} (q {c['q']:.2f})" for c in ctrl])
print(f"scored: truth {sum('truth_px' in r for r in rows)}/{len(rows)} seams, "
      f"mosaic {sum('fathomscan_err_um' in r for r in rows)}/{len(rows)}")
if FUSED and (REF / "seam_truth.json").exists():
    # the check: the mosaic-side reading of this fused image against the same
    # stitcher's error taken straight from its layout (seam_truth.json)
    known = {(tuple(r["a"]), tuple(r["b"])): r for r in json.loads((REF / "seam_truth.json").read_text())["seams"]}
    diff = [np.hypot(*(np.array(r["fathomscan_err_um"]) - np.array(known[(tuple(r["a"]), tuple(r["b"]))]["fiji_err_um"])))
            for r in rows if "fathomscan_err_um" in r
            and "fiji_err_um" in known.get((tuple(r["a"]), tuple(r["b"])), {})]
    if diff:
        print(f"method check on {Path(FUSED).name}: |mosaic-side reading - layout-based error| "
              f"median {np.median(diff):.2f} um, p90 {np.sort(diff)[int(.9 * (len(diff) - 1))]:.2f} um (n {len(diff)})")
(REF / OUTNAME).write_text(json.dumps(
    {"scan": str(SCAN), "um_per_px": UPP, "rotation_deg": ROT, "rotation_sense": SENSE,
     "sense_test": {str(k): v for k, v in sense_test.items()}, "overlap_px": OV.tolist(),
     "controls": ctrl, "summary": summary, "seams": rows,
     "focus_wobble_px": [w for w, _q in wob]}, indent=1))
