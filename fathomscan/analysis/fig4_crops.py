"""Example crops for Fig. 4: one seam as each method places it, and one field junction under each
illumination correction (4 October 2026).

    <fsbench-venv>/python fig4_crops.py

Seam (Fig. 4h). The whole-slide scan of Fig. 4d (reg_1), 385 nm. The seam is the one most typical of every
method at once: among well-textured seams (q_truth >= 0.8) placed by all, both fields at least half tissue and the overlap itself at least half tissue, the one minimizing the sum over
methods of |log(error / median error)|. (The most textured seam, the first rule tried, was atypical:
FathomScan 1.54 um there against its median of 0.21.) For each method, field j is placed relative to field i at the method's own offset
for that seam: Fiji, BigStitcher, ASHLAR and MIST from their registered layouts (raw frame); the stored
calibration, the recalibrated lattice and FathomScan's online placement as the true offset (from the
seam-straddling frame) plus the method's own error at this seam (seam_truth.json, seam_placed_reg_1.json);
and the truth itself. Both fields are dark-subtracted and divided by FathomScan's 385-nm profile; in
the overlap, their views are
normalized to the same mean and shown as a magenta/green overlay (white where they agree) upsampled 8x
(cubic), in a 32 x 32-pixel window on the sharpest small structure in the overlap (strongest response to a
Laplacian of Gaussian, s.d. 1.5 px), where sub-pixel misplacement shows as colour fringes. The objective's
nominal scale is included for reference.

Junction (Fig. 4i). Scan e3_B1 (held out from every illumination reference), 568 nm, the 2 x 2 fields
around the junction with the most tissue; fields at their stage-lattice positions, each pixel taken from
the field whose centre is nearest (hard seams, no blending, so that a brightness step shows), dark
subtracted and divided by each profile: none, the specimen profile (2 Oct), BaSiC (fitted on this scan's
own 108 tiles, defaults), the uniform-slide profile (2 Oct) and FathomScan's current references. All
versions share one display range (the current version's 1st-99.5th percentile).
Profiles (Fig. 4h, as drawn now): at the typical seam and at a tail seam (the largest median error of the
four offline stitchers among the same candidates), each method's two fields sampled along a 16-um line
through the sharpest structure of the overlap, oriented along the offline tools' median error at that seam;
with each method's frequency of errors above half a pixel and one pixel over all 285 seams.
Writes figures/assets/fig4_crops.npz, fig4_crops.json and fig4_profiles.json.
"""
import json
import re
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage

HERE = Path(__file__).resolve().parent
ASSETS = HERE.parent / "figures" / "assets"
H2H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
A = next((H2H / "fathomscan_runs" / "reg_1" / "scans").glob("scan_*/area1"))
T = json.loads((H2H / "seam_ref_reg_1" / "seam_truth.json").read_text())
UPP = T["um_per_px"]
H, W = 1500, 2048


def read_layout(path, order="yx"):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)(?:, [-\d.eE]+)?\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = np.array([float(m.group(4)), float(m.group(3))])
    return out


def read_mist(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.search(r"file: r(\d+)_c(\d+)_ch\d+\.tif;.*position: \(([-\d.eE]+), ([-\d.eE]+)\)", line)
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = np.array([float(m.group(4)), float(m.group(3))])
    return out


layouts = {"Fiji": read_layout(A / "TileConfiguration_385.registered.txt"),
           "BigStitcher": read_layout(A / "TileConfiguration_bigstitcher.txt"),
           "ASHLAR": {tuple(int(q) for q in k.split(",")): np.array(v) for k, v in
                      json.loads((A / "ashlar_positions.json").read_text())["positions_yx_px"].items()},
           "MIST": read_mist(next(A.glob("mist/*global-positions-0.txt")))}
placed = {(tuple(r["a"]), tuple(r["b"])): r for r in json.loads((HERE / "seam_placed_reg_1.json").read_text())["seams"]}
stored = {(tuple(r["a"]), tuple(r["b"])): r for r in []}

# the seam most TYPICAL of every method: among well-textured seams (q_truth >= 0.8) that every method placed,
# the one minimizing sum over methods of |log(error / that method's median error)|
lat = read_layout(A / "TileConfiguration_ch385.txt")
s_cal, r_cal = 0.9793700937053026, 0.9997892694355531
sm, rm = 0.9797725602867254, 0.9996788169287775


def method_offsets(seam):
    a, b = tuple(seam["a"]), tuple(seam["b"])
    t = np.array(seam["truth_px"])
    off = {"truth": t, "recalibrated lattice": t + np.array(seam["stage_err_um"]) / UPP,
           "FathomScan, online": t + np.array(placed[(a, b)]["placed_err_um"]) / UPP}
    step = lat[b] - lat[a]
    step_stored = np.array([step[0] * (s_cal * r_cal) / (sm * rm), step[1] * s_cal / sm])
    off["stored calibration"] = off["recalibrated lattice"] + (step_stored - step)
    step_nominal = np.array([step[0] * (s_cal * r_cal), step[1] * s_cal])
    off["nominal scale"] = off["recalibrated lattice"] + (step_nominal - step)
    for name, L in layouts.items():
        off[name] = L[b] - L[a]
    return off


def overlap_tissue(seam_):
    """Fraction of the seam's overlap strip (in field i, 385 nm) brighter than twice the glass level."""
    a_ = tuple(seam_["a"])
    fa_ = tifffile.imread(str(A / f"r{a_[0]:03d}_c{a_[1]:03d}_ch385.tif")).astype(np.float32)
    dy_, dx_ = seam_["truth_px"]
    y0_, y1_ = int(max(0, np.ceil(dy_))), int(min(H, H + np.floor(dy_)))
    x0_, x1_ = int(max(0, np.ceil(dx_))), int(min(W, W + np.floor(dx_)))
    strip = ndimage.uniform_filter(fa_, 15)[y0_:y1_, x0_:x1_]
    glass = np.percentile(ndimage.uniform_filter(fa_, 15), 2)
    return float(np.mean(strip > 2 * glass))


TISSUE = {tuple(int(q) for q in k.split(",")): v
          for k, v in json.loads((H2H / "field_tissue_fraction.json").read_text()).items()}
cands = []
for s_ in T["seams"]:
    if "truth_px" not in s_ or s_["q_truth"] < 0.8:
        continue
    # both fields mostly tissue: a seam on glass shows dust, not tissue (the first tail seam, r19c2-r19c3 at
    # the slide's edge, was a speck of dust on glass)
    if min(TISSUE.get(tuple(s_["a"]), 0.0), TISSUE.get(tuple(s_["b"]), 0.0)) < 0.5:
        continue
    a, b = tuple(s_["a"]), tuple(s_["b"])
    if all(a in L and b in L for L in layouts.values()) and (a, b) in placed:
        if overlap_tissue(s_) < 0.5:
            continue
        off = method_offsets(s_)
        t = off["truth"]
        cands.append((s_, {k: float(np.hypot(*((v - t) * UPP))) for k, v in off.items()
                           if k not in ("truth", "nominal scale")}))
med = {k: float(np.median([c[1][k] for c in cands])) for k in cands[0][1]}
score = [sum(abs(np.log(max(e[k], 0.05) / max(med[k], 0.05))) for k in med) for _, e in cands]
seam, _e = cands[int(np.argmin(score))]
q = seam["q_truth"]
a, b = tuple(seam["a"]), tuple(seam["b"])
offsets = method_offsets(seam)
t = offsets["truth"]
err_um = {k: float(np.hypot(*((v - t) * UPP))) for k, v in offsets.items()}
print(f"{len(cands)} candidate seams; medians over them:", {k: round(v, 2) for k, v in med.items()})
print(f"seam r{a[0]}c{a[1]}-r{b[0]}c{b[1]} ({seam['kind']}), q {q:.2f}:",
      ", ".join(f"{k} {e:.2f} um" for k, e in err_um.items()))

# both fields dark-subtracted and divided by FathomScan's current 385-nm profile first, so that colour in the
# overlay comes from placement and not from the illuminator's fall-off across the overlap
_R = Path(r"C:\Users\USER\Documents\FathomScan")
_d = np.load(str(_R / "dark_reference_bin2.npz"))
_dark = (_d["offset"] + _d["rate"] * 4e-3).astype(np.float32)
_ref = np.load(str(_R / "flat_reference_4x_ch385.npy")).astype(np.float64)
_yi = np.clip((np.arange(H) * _ref.shape[0]) // H, 0, _ref.shape[0] - 1)
_xi = np.clip((np.arange(W) * _ref.shape[1]) // W, 0, _ref.shape[1] - 1)
_P = ndimage.uniform_filter(_ref[np.ix_(_yi, _xi)], 3, mode="nearest")
_P = (_P / _P.mean()).astype(np.float32)
ta = (tifffile.imread(str(A / f"r{a[0]:03d}_c{a[1]:03d}_ch385.tif")).astype(np.float32) - _dark) / _P
tb = (tifffile.imread(str(A / f"r{b[0]:03d}_c{b[1]:03d}_ch385.tif")).astype(np.float32) - _dark) / _P
# the overlap in field i's pixels, from the true offset; the most textured 72 x 72 window in it
dy, dx = t
ys, ye = int(max(0, np.ceil(dy))) + 4, int(min(H, H + np.floor(dy))) - 4
xs, xe = int(max(0, np.ceil(dx))) + 4, int(min(W, W + np.floor(dx))) - 4
# the sharpest small structure in the overlap (strongest Laplacian-of-Gaussian response), a 32 x 32 window
log = -ndimage.gaussian_laplace(ta, 1.5)
sub = np.full_like(log, -np.inf)
sub[ys + 24:ye - 24, xs + 24:xe - 24] = log[ys + 24:ye - 24, xs + 24:xe - 24]
cy, cx = np.unravel_index(int(np.argmax(sub)), sub.shape)
N, Z = 32, 8
yy, xx = np.mgrid[cy - N // 2:cy + N // 2, cx - N // 2:cx + N // 2].astype(np.float64)
A_crop = ta[cy - N // 2:cy + N // 2, cx - N // 2:cx + N // 2]
crops, meta = {}, {"seam": [list(a), list(b)], "kind": seam["kind"], "q_truth": q, "error_um": err_um,
                   "rule": "most typical well-textured seam", "medians_over_candidates_um": med,
                   "window_px": [int(cy), int(cx), N]}
for name, off in offsets.items():
    B = ndimage.map_coordinates(tb, [yy - off[0], xx - off[1]], order=3, mode="nearest")
    a_ = A_crop / A_crop.mean()
    b_ = B / B.mean()
    up = lambda im: ndimage.zoom(im, Z, order=3)
    a4, b4 = up(a_), up(b_)
    lo, hi = np.percentile(np.concatenate([a4.ravel(), b4.ravel()]), [1, 99.5])
    na, nb = np.clip((a4 - lo) / (hi - lo), 0, 1), np.clip((b4 - lo) / (hi - lo), 0, 1)
    crops[f"overlay|{name}"] = (np.stack([na, nb, na], -1) * 255).astype(np.uint8)
    crops[f"diff|{name}"] = (a4 - b4).astype(np.float32)
meta["diff_scale"] = float(np.percentile(np.abs(crops["diff|truth"]), 99.5)) * 3

# ---- profiles across one sharp structure at two seams: the typical one above, and a tail seam
# (among the same candidates, the seam where the median error of the four offline stitchers is largest)
OFFLINE = ("Fiji", "BigStitcher", "ASHLAR", "MIST")
tail_seam, _te = max(cands, key=lambda c: float(np.median([c[1][k] for k in OFFLINE])))
sm_all = json.loads((HERE / "seam_methods_same_scan.json").read_text())["methods"]
KEYS = {"recalibrated lattice": "lattice", "Fiji": "fiji", "BigStitcher": "bigstitcher", "ASHLAR": "ashlar",
        "MIST": "mist", "FathomScan, online": "seams"}
freq = {name: {"gt_half_px": float(np.mean(np.array(sm_all[k]["errors_um"]) > 0.5 * UPP)),
               "gt_1px": float(np.mean(np.array(sm_all[k]["errors_um"]) > UPP))} for name, k in KEYS.items()}


def load_pair(seam_):
    a_, b_ = tuple(seam_["a"]), tuple(seam_["b"])
    fa = (tifffile.imread(str(A / f"r{a_[0]:03d}_c{a_[1]:03d}_ch385.tif")).astype(np.float32) - _dark) / _P
    fb = (tifffile.imread(str(A / f"r{b_[0]:03d}_c{b_[1]:03d}_ch385.tif")).astype(np.float32) - _dark) / _P
    return fa, fb


def profiles(seam_, tag):
    off = method_offsets(seam_)
    t_ = off["truth"]
    errs = {k: (v - t_) * UPP for k, v in off.items()}                     # (dy, dx) um
    fa, fb = load_pair(seam_)
    dy_, dx_ = t_
    y0_, y1_ = int(max(0, np.ceil(dy_))) + 30, int(min(H, H + np.floor(dy_))) - 30
    x0_, x1_ = int(max(0, np.ceil(dx_))) + 30, int(min(W, W + np.floor(dx_))) - 30
    # the most textured 48 x 48 window of the overlap (tissue structure, not a single bright speck)
    hp_ = fa - ndimage.gaussian_filter(fa, 3)
    mean48 = ndimage.uniform_filter(fa, 48)
    lg = ndimage.uniform_filter(hp_ * hp_, 48)
    bright = mean48 >= np.percentile(mean48[y0_:y1_, x0_:x1_], 50)          # tissue, not glass
    sub_ = np.full_like(lg, -np.inf)
    sub_[y0_:y1_, x0_:x1_] = np.where(bright[y0_:y1_, x0_:x1_], lg[y0_:y1_, x0_:x1_], -np.inf)
    cy_, cx_ = np.unravel_index(int(np.argmax(sub_)), sub_.shape)
    # the line runs along the median offline error vector at this seam (where the errors show)
    v = np.median(np.array([errs[k] for k in OFFLINE]), axis=0)
    v = v / (np.hypot(*v) + 1e-12)
    s_um = np.arange(-8.0, 8.0001, 0.05)
    py, px = cy_ + s_um * v[0] / UPP, cx_ + s_um * v[1] / UPP
    pa = ndimage.map_coordinates(fa, [py, px], order=3)
    out = {"seam": [list(seam_["a"]), list(seam_["b"])], "kind": seam_["kind"], "q_truth": seam_["q_truth"],
           "centre_px": [int(cy_), int(cx_)], "direction_yx": v.tolist(), "s_um": s_um.tolist(),
           "field_i": pa.tolist(), "methods": {}}
    for name in list(KEYS) + ["truth"]:
        o = off[name]
        pb = ndimage.map_coordinates(fb, [py - o[0], px - o[1]], order=3)
        e = errs[name]
        out["methods"][name] = {"field_j": pb.tolist(), "error_um": float(np.hypot(*e)),
                                "error_along_line_um": float(e @ v)}
    print(f"{tag} seam r{seam_['a'][0]}c{seam_['a'][1]}-r{seam_['b'][0]}c{seam_['b'][1]}: " +
          ", ".join(f"{k} {m['error_um']:.2f}" for k, m in out["methods"].items()))
    return out


# median and worst error of each method over the candidate seams (well textured, tissue in both fields
# and in the overlap): what a reader sees where there is tissue
tissue_stats = {k: {"median": float(np.median([c[1][k] for c in cands])), "max": float(max(c[1][k] for c in cands)),
                    "n": len(cands)} for k in cands[0][1]}
prof = {"typical": profiles(seam, "typical"), "tail": profiles(tail_seam, "tail"), "frequency": freq,
        "tissue_seams": tissue_stats,
        "tail_rule": "largest median error of Fiji, BigStitcher, ASHLAR and MIST among well-textured seams"}
# where the tail seam's errors sit in each method's own distribution
for name, k in KEYS.items():
    e_all = np.array(sm_all[k]["errors_um"])
    prof["tail"]["methods"][name]["percentile"] = float(100 * np.mean(e_all <= prof["tail"]["methods"][name]["error_um"]))
    prof["typical"]["methods"][name]["percentile"] = float(100 * np.mean(e_all <= prof["typical"]["methods"][name]["error_um"]))
(ASSETS / "fig4_profiles.json").write_text(json.dumps(prof))


def overlays(seam_, tag, N2=48, Z2=6):
    """Magenta/green overlays of the two fields as each method places them, on the sharpest structure of the
    overlap (the same window for every method; 48 px = 81 um, wide enough for the largest tail errors)."""
    off = method_offsets(seam_)
    fa, fb = load_pair(seam_)
    cy_, cx_ = prof[tag]["centre_px"]
    yy_, xx_ = np.mgrid[cy_ - N2 // 2:cy_ + N2 // 2, cx_ - N2 // 2:cx_ + N2 // 2].astype(np.float64)
    A_ = fa[cy_ - N2 // 2:cy_ + N2 // 2, cx_ - N2 // 2:cx_ + N2 // 2]
    ot = off["truth"]
    B_true = ndimage.map_coordinates(fb, [yy_ - ot[0], xx_ - ot[1]], order=3, mode="nearest")
    B_true = B_true / max(B_true.mean(), 1e-6)
    for name in list(KEYS) + ["truth"]:
        o = off[name]
        B_ = ndimage.map_coordinates(fb, [yy_ - o[0], xx_ - o[1]], order=3, mode="nearest")
        # what the method's placement changes: field j as placed minus field j at its true position
        dmis = B_ / max(B_.mean(), 1e-6) - B_true
        crops[f"mis|{tag}|{name}"] = ndimage.zoom(dmis, Z2, order=3).astype(np.float32)
        prof.setdefault("mis_rms", {}).setdefault(tag, {})[name] = float(np.sqrt(np.mean(dmis ** 2)))
        a4 = ndimage.zoom(A_ / A_.mean(), Z2, order=3)
        b4 = ndimage.zoom(B_ / max(B_.mean(), 1e-6), Z2, order=3)
        lo_, hi_ = np.percentile(np.concatenate([a4.ravel(), b4.ravel()]), [1, 99.5])
        na_, nb_ = np.clip((a4 - lo_) / (hi_ - lo_), 0, 1), np.clip((b4 - lo_) / (hi_ - lo_), 0, 1)
        crops[f"ov2|{tag}|{name}"] = (np.stack([na_, nb_, na_], -1) * 255).astype(np.uint8)
        # field i minus field j (each normalized to its own mean), upsampled like the overlay
        crops[f"df2|{tag}|{name}"] = (a4 - b4).astype(np.float32)
        prof.setdefault("diff_rms", {}).setdefault(tag, {})[name] = float(np.sqrt(np.mean((A_ / A_.mean() - B_ / max(B_.mean(), 1e-6)) ** 2)))


overlays(seam, "typical")
overlays(tail_seam, "tail")
(ASSETS / "fig4_profiles.json").write_text(json.dumps(prof))

# ---- the junction under each illumination correction
from basicpy import BaSiC  # noqa: E402

R = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
S = next((R / "e3_B1" / "scans").glob("scan_*/area1"))
REFS = Path(r"C:\Users\USER\Documents\FathomScan")
FIT = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\flat_2026-10-02\solved")
pos = {k: v[::-1] for k, v in read_layout(S / "TileConfiguration_ch385.txt").items()}      # (x, y)
d = np.load(str(REFS / "dark_reference_bin2.npz"))
dark = (d["offset"] + d["rate"] * 20e-3).astype(np.float32)


def expand(ref):
    yi = np.clip((np.arange(H) * ref.shape[0]) // H, 0, ref.shape[0] - 1)
    xi = np.clip((np.arange(W) * ref.shape[1]) // W, 0, ref.shape[1] - 1)
    up = ndimage.uniform_filter(ref[np.ix_(yi, xi)].astype(np.float64), 3, mode="nearest")
    return (up / up.mean()).astype(np.float32)


tiles = {k: tifffile.imread(str(S / f"r{k[0]:03d}_c{k[1]:03d}_ch568.tif")).astype(np.float32) - dark for k in pos}
b = BaSiC(get_darkfield=False)
b.fit(np.stack([tiles[k] for k in sorted(tiles)]))
profiles = {"none": np.ones((H, W), np.float32),
            "profile from the specimen": expand(np.load(str(REFS / "flat_reference_4x_ch568.npy.walk-20260929"))),
            "BaSiC": np.asarray(b.flatfield, np.float32) / float(np.mean(b.flatfield)),
            "uniform slide": expand(np.load(str(FIT / "flat_uniform_4x_ch568.npy"))),
            "FathomScan": expand(np.load(str(REFS / "flat_reference_4x_ch568.npy")))}
# the 2 x 2 junction with the most tissue (median brightness of its four fields)
best = None
for (r, c) in pos:
    quad = [(r, c), (r + 1, c), (r, c + 1), (r + 1, c + 1)]
    if all(k in pos for k in quad):
        sc = min(np.median(tiles[k]) for k in quad)
        if best is None or sc > best[0]:
            best = (sc, quad)
quad = best[1]
centres = {k: pos[k] + np.array([W / 2, H / 2]) for k in quad}
jx = np.mean([centres[k][0] for k in quad])
jy = np.mean([centres[k][1] for k in quad])
half = 450                                                   # 900 x 900 px, 1.5 mm
gx, gy = np.meshgrid(np.arange(jx - half, jx + half), np.arange(jy - half, jy + half))
dist = np.stack([np.hypot(gx - centres[k][0], gy - centres[k][1]) for k in quad])
own = np.argmin(dist, 0)
for name, P in profiles.items():
    img = np.zeros(gx.shape, np.float32)
    for i, k in enumerate(quad):
        lx, ly = gx - pos[k][0], gy - pos[k][1]
        m = (own == i) & (lx >= 0) & (lx < W - 1) & (ly >= 0) & (ly < H - 1)
        corr = tiles[k] / P
        img[m] = ndimage.map_coordinates(corr, [ly[m], lx[m]], order=1)
    crops[f"flat|{name}"] = img
lo, hi = np.percentile(crops["flat|FathomScan"], [1, 99.5])
meta.update({"junction": [list(k) for k in quad], "flat_range": [float(lo), float(hi)], "flat_px": 2 * half})
np.savez_compressed(ASSETS / "fig4_crops.npz", **crops)
(ASSETS / "fig4_crops.json").write_text(json.dumps(meta, indent=1))
print("junction", quad, "; wrote fig4_crops.npz")
