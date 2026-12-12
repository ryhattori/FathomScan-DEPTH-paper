"""Zaber Launcher with its HL04 laser autofocus beside FathomScan, on the same tissue.

    python launcher_af_side_by_side.py

A review figure, not yet a manuscript panel. Launcher: Multi-D Acquisition with
the HL04 autofocus at every position, from the 30 September benchmark
(reflection reference + offset). It stopped on a limit fault after 26 of the
region's 114 fields, and Fiji Grid/Collection stitched its tiles afterwards
(experiments/fiji_stitch.py, run 1 October: 46 s inside Fiji, 101 s with
start-up). FathomScan: the current default (an audit after every trusted
field), run e3_B1 of E3 (1 October, the median of that arm's three runs), from
its own stitched files.

The view is the stage rectangle of Launcher's 26 fields. The two grids differ
(Launcher 10% overlap, FathomScan 5%), so FathomScan's crop is found from stage
coordinates and then aligned to Launcher's by cross-correlation. Each image is
scaled by its own tissue percentiles (tools/make_docs_examples LEVELS) and
turned a quarter clockwise, as the docs show the slide. Focus error per field is
measured against that day's z-stack ground truth (Brenner): benchmark/
truth_385.json for Launcher, benchmark/replicate/truth_e3_385.json for
FathomScan. Insets are chosen by rule: the Launcher field nearest focus, the one
furthest from it, and the four-field corner the two grids share (their corners
lie 65 um apart).

Writes figures/review/launcher_af_side_by_side.{pdf,png} and
figures/review/launcher_af_side_by_side_half.jpg (both views at half resolution).
"""
import glob
import json
import re
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
REPO = Path(r"C:\Users\USER\FathomScan")
sys.path.insert(0, str(PAPER))
sys.path.insert(0, str(REPO))
from figlib import DARK, ORANGE, render, to_qimage          # noqa: E402
from fathomscan.mosaic import display_colour                 # noqa: E402

BENCH = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30")
LAUNCH = BENCH / "zaberlauncher_surface"
RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
FS = Path(glob.glob(str(RUNS / "e3_B1" / "scans" / "scan_*" / "area1"))[0])
OUT = PAPER / "figures" / "review"
TW, TH = 2048, 1500
CHANNELS = ("385", "473", "568")
LEVELS = {"385": (20.0, 99.6, 0.95), "473": (20.0, 99.95, 0.55), "568": (20.0, 99.2, 1.0)}
DOF = 10.0
STEP = 4                 # overview sampling
INSET = 640              # inset size, full-resolution pixels (1.08 mm)
UPP = 1.6894             # um per pixel, both mosaics (camera pixels, binned 2)
LASER_PX = (981, 739)    # the HL04 spot in every Launcher tile (x, y), measured: saturates 568


def positions(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))
    return out


def affine(stage, px):
    """Stage um -> mosaic px of the tile centres: [px, py] = [X, Y, 1] @ M."""
    keys = sorted(stage)
    a = np.array([[stage[k][0], stage[k][1], 1.0] for k in keys])
    b = np.array([[px[k][0] + TW / 2, px[k][1] + TH / 2] for k in keys])
    m, *_ = np.linalg.lstsq(a, b, rcond=None)
    return m, float(np.abs(a @ m - b).max())


def to_stage(m, x, y):
    return (np.array([x, y]) - m[2]) @ np.linalg.inv(m[:2])


def to_px(m, X, Y):
    return np.array([X, Y, 1.0]) @ m


# ------------------------------------------------------------------ inputs
L_recs = json.loads((LAUNCH / "tiles" / "records.json").read_text())
L_info = {k: L_recs[k] for k in ("seconds", "positions_done", "launcher_message")}
L_stage = {(r["row"], r["col"]): (r["x"], r["y"]) for r in L_recs["records"] if r["channel"] == "385"}
L_z = {(r["row"], r["col"]): r["z"] for r in L_recs["records"] if r["channel"] == "385"}
reg = positions(LAUNCH / "tiles" / "TileConfiguration_385.registered.txt")
mx, my = min(p[0] for p in reg.values()), min(p[1] for p in reg.values())
L_pos = {k: (p[0] - mx, p[1] - my) for k, p in reg.items()}       # in the fused image
M_L, res_L = affine(L_stage, L_pos)
L_img = {ch: tifffile.imread(str(LAUNCH / "fiji" / f"ch{ch}" / "img_t1_z1_c1")) for ch in CHANNELS}
H = min(a.shape[0] for a in L_img.values())
W = min(a.shape[1] for a in L_img.values())
L_img = {ch: a[:H, :W] for ch, a in L_img.items()}
fiji = json.loads((LAUNCH / "fiji" / "fiji_timing.json").read_text())

acq = json.loads((FS / "acquisition.json").read_text())
F_stage = {(r["row"], r["col"]): (r["actual_x_um"], r["actual_y_um"]) for r in acq["records"] if r["channel"] == "385"}
F_z = {(r["row"], r["col"]): r["actual_z_um"] for r in acq["records"] if r["channel"] == "385"}
F_pos = positions(FS / "TileConfiguration_ch385.txt")
M_F, res_F = affine(F_stage, F_pos)
F_img = {ch: tifffile.memmap(str(FS / f"stitched_ch{ch}.tif")) for ch in CHANNELS}
e3 = json.loads((HERE / "stats_e3.json").read_text())["arms"]["B"]
F_files_s = e3["files_s"][0]
print(f"affine residuals: Launcher {res_L:.1f} px, FathomScan {res_F:.1f} px")


def focus_errors(z, truth_file):
    truth = {(f["row"], f["col"]): f for f in json.loads(truth_file.read_text())["fields"]}
    out = {}
    for k, v in z.items():
        t = truth.get(k)
        ok = t is not None and not t["edge"]["brenner"] and t["contrast"]["brenner"] >= 1.2
        out[k] = v - t["best"]["brenner"] if ok else None
    return out


L_err = focus_errors(L_z, PAPER / "benchmark" / "truth_385.json")
F_err = focus_errors(F_z, PAPER / "benchmark" / "replicate" / "truth_e3_385.json")

# ------------------------------------------------- FathomScan's crop, aligned
x0, y0 = (int(round(v)) for v in to_px(M_F, *to_stage(M_L, 0.0, 0.0)))


def window(a, ya, yb, xa, xb, step=1):
    """a[ya:yb:step, xa:xb:step] as float, zero where the window leaves the mosaic."""
    out = np.zeros(((yb - ya + step - 1) // step, (xb - xa + step - 1) // step), np.float32)
    sy, sx = max(0, -ya), max(0, -xa)                 # whole steps already inside
    sy, sx = -(-sy // step) * step, -(-sx // step) * step
    part = np.asarray(a[ya + sy:yb:step, xa + sx:xb:step], np.float32)
    out[sy // step:sy // step + part.shape[0], sx // step:sx // step + part.shape[1]] = part
    return out


def overview(img, oy, ox, step=STEP):
    return {ch: window(a, oy, oy + H, ox, ox + W, step) for ch, a in img.items()}


def highpass(a, valid):
    v = np.log1p(np.maximum(a, 0))
    v = v - ndimage.gaussian_filter(v, 6)
    v[~valid] = 0
    return v


def phase_shift(a, b):
    """s such that a(r) ~ b(r - s), by phase correlation."""
    win = np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1]))
    fa, fb = np.fft.fft2(a * win), np.fft.fft2(b * win)
    r = fa * np.conj(fb)
    c = np.real(np.fft.ifft2(r / np.maximum(np.abs(r), 1e-9)))
    i = np.unravel_index(np.argmax(c), c.shape)
    s = [i[d] if i[d] <= c.shape[d] // 2 else i[d] - c.shape[d] for d in (0, 1)]
    return s, float(c.max() / c.std())


Lo = overview(L_img, 0, 0)
L_valid = Lo["385"] > 0
for _ in range(2):              # stage guess, then the correlation's correction
    Fo = overview(F_img, y0, x0)
    s, snr = phase_shift(highpass(Fo["385"], L_valid), highpass(Lo["385"], L_valid))
    # F(r) = L(r - s), so L(q) = F(q + s): the crop that matches starts s further on
    y0, x0 = y0 + s[0] * STEP, x0 + s[1] * STEP
    print(f"overview alignment: shift {s} (x{STEP} px), peak {snr:.0f} sd")
Fo = overview(F_img, y0, x0)
print(f"FathomScan crop origin ({x0}, {y0}) in a {F_img['385'].shape} mosaic; Launcher view {W} x {H}")


def levels_of(parts):
    out = {}
    for ch, a in parts.items():
        tissue = a[a > 0]
        lo_p, hi_p, w = LEVELS[ch]
        out[ch] = (float(np.percentile(tissue, lo_p)), float(np.percentile(tissue, hi_p)), w)
    return out


def merge(parts, levels):
    rgb = None
    for i, (ch, a) in enumerate(parts.items()):
        lo, hi, w = levels[ch]
        v = np.clip((a - lo) / max(hi - lo, 1.0), 0.0, 1.0) * w
        part = v[..., None] * (np.asarray(display_colour(ch, i), np.float32) / 255.0)
        rgb = part if rgb is None else rgb + part
    return (np.clip(rgb, 0, 1) * 255).astype(np.uint8)


def turn(a):
    return np.ascontiguousarray(np.rot90(a, -1))


def matched(levels, f_parts, l_parts, valid):
    """Launcher levels that show its tissue as bright as FathomScan's: each channel's
    20th and 90th percentiles over the shared view mapped alike. Matching on the
    percentiles of each image's own top end instead would let Launcher's laser spot
    (saturated 473/568) set its white level and dim its tissue to a different colour."""
    out = {}
    for ch in CHANNELS:
        f = f_parts[ch][(f_parts[ch] > 0) & valid]
        g = l_parts[ch][(l_parts[ch] > 0) & valid]
        f20, f90 = np.percentile(f, [20, 90])
        l20, l90 = np.percentile(g, [20, 90])
        lo, hi, w = levels[ch]
        k = (l90 - l20) / max(f90 - f20, 1.0)
        out[ch] = (l20 + (lo - f20) * k, l20 + (hi - f20) * k, w)
    return out


lev_F = levels_of(Fo)
lev_L = matched(lev_F, Fo, Lo, L_valid)
ov_F, ov_L = turn(merge(Fo, lev_F)), turn(merge(Lo, lev_L))

# --------------------------------------------------------------- insets
scored = {k: v for k, v in L_err.items() if v is not None}
best = min(scored, key=lambda k: abs(scored[k]))
worst = max(scored, key=lambda k: abs(scored[k]))
energy = ndimage.uniform_filter(highpass(Fo["385"], np.ones_like(L_valid)) ** 2, INSET // STEP)


def richest(field):
    """Centre (Launcher px) of the inset with most tissue texture inside the field's unshared part."""
    px, py = L_pos[field]
    xa, xb, ya, yb = px + 240 + INSET / 2, px + TW - 240 - INSET / 2, py + 200 + INSET / 2, py + TH - 200 - INSET / 2
    sub = energy[int(ya / STEP):int(yb / STEP) + 1, int(xa / STEP):int(xb / STEP) + 1]
    iy, ix = np.unravel_index(np.argmax(sub), sub.shape)
    return int(ya + iy * STEP), int(xa + ix * STEP)


a00, a01, a10 = L_pos[(0, 0)], L_pos[(0, 1)], L_pos[(1, 0)]
corner = (int(round(0.5 * (a10[1] + TH + a00[1]))), int(round(0.5 * (a00[0] + TW + a01[0]))))
insets = [("b", f"Launcher's field nearest focus (r{best[0]}c{best[1]})", richest(best)),
          ("c", f"Launcher's field furthest from focus (r{worst[0]}c{worst[1]})", richest(worst)),
          ("d", "Four-field corner shared by both grids (r0-1, c0-1)", corner)]


def cut(img, cy, cx, n=INSET):
    return {ch: window(a, cy - n // 2, cy + n // 2, cx - n // 2, cx + n // 2) for ch, a in img.items()}


def laser_spots(cy, cx, n=INSET, reach=90):
    """Launcher's laser spot centres in or just beside an inset (the glow spreads ~90 px), inset px (unturned)."""
    out = []
    for k, (px, py) in L_pos.items():
        u, v = px + LASER_PX[0] - (cx - n // 2), py + LASER_PX[1] - (cy - n // 2)
        if -reach <= u < n + reach and -reach <= v < n + reach:
            out.append((u, v))
    return out


def tile_edges(pos, ox, oy, n=INSET):
    """Each tile edge crossing an inset whose top-left is (ox, oy): ('x', u) for a
    left/right edge at inset column u, ('y', v) for a top/bottom edge at row v."""
    out = set()
    for px, py in pos.values():
        if px < ox + n and px + TW > ox and py < oy + n and py + TH > oy:
            out |= {("x", e - ox) for e in (px, px + TW) if 0 < e - ox < n}
            out |= {("y", e - oy) for e in (py, py + TH) if 0 < e - oy < n}
    return sorted(out)


def spot_free(lc, spots, n=INSET):
    yy, xx = np.mgrid[:n, :n]
    keep = lc["385"] > 0
    for u, v in spots:
        keep &= (xx - u) ** 2 + (yy - v) ** 2 > 90 ** 2
    return keep


crops = []
for letter, title, (cy, cx) in insets:
    lc = cut(L_img, cy, cx)
    spots = laser_spots(cy, cx)
    keep = spot_free(lc, spots)
    fy, fx = cy + y0, cx + x0
    # The sections drifted on the slide between the two days (up to ~70 um,
    # differently for each section), so each inset is aligned on its own tissue:
    # the shift is taken when two channels agree on it, else the view's alignment stands.
    est = []
    for ch in ("385", "473"):
        fc1 = cut({ch: F_img[ch]}, fy, fx)[ch]
        est.append(phase_shift(highpass(fc1, np.ones((INSET, INSET), bool)), highpass(lc[ch], keep)))
    (s1, n1), (s2, n2) = est
    s = [0, 0]
    if max(abs(s1[0] - s2[0]), abs(s1[1] - s2[1])) <= 4 and max(map(abs, s1 + s2)) <= 80:
        s = [round(0.5 * (s1[0] + s2[0])), round(0.5 * (s1[1] + s2[1]))]
    fc = cut(F_img, fy + s[0], fx + s[1])
    print(f"inset {letter} at Launcher ({cx}, {cy}): 385 {s1} ({n1:.0f} sd), 473 {s2} ({n2:.0f} sd) -> {s}")
    edges = (tile_edges(F_pos, fx + s[1] - INSET // 2, fy + s[0] - INSET // 2),
             tile_edges(L_pos, cx - INSET // 2, cy - INSET // 2))
    crops.append((letter, title, (cy, cx), turn(merge(fc, lev_F)), turn(merge(lc, lev_L)), spots, edges))


def centres(pos, ox, oy):
    """Field centres in the view (unturned overview px), for fields inside it."""
    out = {}
    for k, (px, py) in pos.items():
        cx, cy = (px + TW / 2 - ox) / STEP, (py + TH / 2 - oy) / STEP
        if 0 <= cx < W / STEP and 0 <= cy < H / STEP:
            out[k] = (cx, cy)
    return out


C_F, C_L = centres(F_pos, x0, y0), centres(L_pos, 0, 0)


def summary(err_map, keys):
    e = np.array([abs(err_map[k]) for k in keys if err_map.get(k) is not None])
    return len(e), float(np.median(e)), int(np.sum(e <= DOF))


n_F, med_F, in_F = summary(F_err, C_F)
n_L, med_L, in_L = summary(L_err, L_stage)
print(f"FathomScan, {n_F} scored fields in view: median {med_F:.1f} um, {in_F} within +/-{DOF:g} um")
print(f"Launcher, {n_L} scored fields: median {med_L:.1f} um, {in_L} within +/-{DOF:g} um")


def seam_dimming(img, pos, rows=4, cols=6):
    """Median brightness of the row overlaps relative to the fields on either side, per channel.

    For each seam between rows r and r+1 (same column), away from the column
    overlaps: the overlap strip against the two bands a strip's width beyond it,
    on columns where both bands hold tissue (above their 40th percentile)."""
    out = {}
    for ch, m in img.items():
        ratios = []
        for r in range(rows):
            for c in range(cols):
                if (r + 1, c) not in pos or (r, c) not in pos:
                    continue
                y_hi, y_lo = pos[(r, c)][1], pos[(r + 1, c)][1] + TH
                ov = int(round(y_lo - y_hi))
                xa, xb = int(pos[(r, c)][0]) + 300, int(pos[(r, c)][0]) + TW - 300
                strip = np.median(window(m, int(y_hi) + 3, int(y_lo) - 3, xa, xb), 0)
                above = np.median(window(m, int(y_hi) - 3 * ov, int(y_hi) - ov, xa, xb), 0)
                below = np.median(window(m, int(y_lo) + ov, int(y_lo) + 3 * ov, xa, xb), 0)
                ok = (above > np.percentile(above, 40)) & (below > np.percentile(below, 40)) & (strip > 0)
                if ok.sum() > 100:
                    ratios.append(np.median(strip[ok] / (0.5 * (above[ok] + below[ok]))))
        out[ch] = (float(np.median(ratios)), len(ratios))
    return out


dim_F, dim_L = seam_dimming(F_img, F_pos), seam_dimming(L_img, L_pos)
for name, d in (("FathomScan", dim_F), ("Launcher + Fiji", dim_L)):
    print(f"{name}: row seams at " + ", ".join(f"{ch} {100 * v:.0f}% (n {n})" for ch, (v, n) in d.items())
          + " of the fields beside them")


# ----------------------------------------------------------------- figure
def draw(f):
    hv, wv = ov_F.shape[:2]                      # turned overview, px
    pw = 46.0
    ph = pw * hv / wv
    mm = pw / wv                                 # page mm per overview px
    top = 11.0
    f.label(0, 0, "a")
    cols = [(3.0, "FathomScan", "current default: audit after every trusted field", ov_F, C_F, F_err),
            (52.0, "Zaber Launcher + Fiji", "Multi-D Acquisition, HL04 autofocus at every field", ov_L, C_L, L_err)]
    for x, name, sub, ov, cen, err in cols:
        f.text(x + pw / 2, 4.2, name, 6.6, DARK, bold=True, align="center")
        f.text(x + pw / 2, 7.4, sub, 4.8, "#555555", align="center")
        f.image(x, top, pw, ph, ov)
        h_un = H / STEP
        for k, (cx, cy) in cen.items():
            e = err.get(k)
            if e is None:
                continue
            tx, ty = x + (h_un - 1 - cy) * mm, top + cx * mm
            s = f"{e:+.0f}".replace("-", "\u2212")
            colour = "#ffffff" if abs(e) <= DOF else ORANGE
            wtxt = f.text_width(s, 4.4, bold=True)
            f.rect(tx - wtxt / 2 - 0.5, ty - 1.25, wtxt + 1.0, 2.5, fill="#000000", alpha=0.55, radius=0.4)
            f.text(tx, ty, s, 4.4, colour, bold=True, align="center", valign="middle")
        for letter, _t, (cy, cx), *_rest in crops:
            bx0 = x + (h_un - 1 - (cy + INSET / 2) / STEP) * mm
            by0 = top + (cx - INSET / 2) / STEP * mm
            side = INSET / STEP * mm
            f.rect(bx0, by0, side, side, stroke="#ffffff", width=0.3)
            f.text(bx0 - 0.6, by0 + 1.2, letter, 5.5, "#ffffff", bold=True, align="right", valign="middle")
        bar = 2000 / (STEP * UPP) * mm
        f.scalebar(x + pw - 2.0, top + ph - 2.5, bar, "2 mm")
    # Launcher's unimaged corner
    empty_x = 52.0 + pw - 0.5 * (L_pos[(3, 0)][1] / STEP) * mm
    empty_y = top + 0.5 * (L_pos[(4, 1)][0] + TW + W) / STEP * mm
    f.text(empty_x, empty_y, "not imaged: Launcher stopped on an autofocus fault", 4.6, "#bbbbbb",
           align="center", valign="middle", rotate=90)
    y = top + ph + 4.5
    f.lines(3.0, y, [f"{F_files_s:.0f} s from Start to stitched files for all 108 fields",
                     f"In view: {in_F} of {n_F} fields within \u00b1{DOF:g} \u00b5m of best focus",
                     f"median |focus error| {med_F:.1f} \u00b5m"], 5.2, DARK)
    f.lines(52.0, y, [f"{L_info['seconds']:.0f} s for {L_info['positions_done']} fields, then stopped on a fault",
                      f"Fiji stitching afterwards: {fiji['total_inside_s']:.0f} s ({fiji['total_wall_s']:.0f} s with start-up)",
                      f"{in_L} of {n_L} fields within \u00b1{DOF:g} \u00b5m; median {med_L:.1f} \u00b5m"], 5.2, DARK)
    notes = ["Numbers: each field's focus error (\u00b5m) against a z-stack ground truth; orange beyond \u00b1"
             f"{DOF:g} \u00b5m (the 4\u00d7 depth of field).",
             "Same slide and stage rectangle. Launcher: 30 Sep 12:17, 385/473/568 nm at 5/10/20 ms, raw tiles",
             "(no flat-field correction) stitched by Fiji. FathomScan: 1 Oct 20:12, 4/10/20 ms, its own stitched,",
             "flat-corrected output (run e3_B1, the median of three). Shown at matched tissue brightness per channel.",
             "The sections drifted on the slide between the days (up to ~70 \u00b5m), so insets are aligned on the tissue.",
             "Launcher's red-white spot at the centre of every field: the HL04's 785-nm laser, on during its exposures."]
    f.lines(3.0, y + 13.0, notes, 4.6, "#555555")
    # insets
    ix0, iw, gap = 102.0, 36.0, 2.5
    yy = 3.0
    for letter, title, _c, a, b, spots, edges in crops:
        f.label(ix0 - 3.5, yy, letter)
        f.text(ix0, yy + 2.6, title, 5.4, DARK, bold=True)
        sc = iw / INSET
        for j, (img, own) in enumerate(((a, edges[0]), (b, edges[1]))):
            left, top_ = ix0 + j * (iw + gap), yy + 4.2
            f.image(left, top_, iw, iw, img)
            f.text(left + 1.0, top_ + 2.4, ("FathomScan", "Launcher")[j], 5.0, "#ffffff", bold=True)
            if letter == "d":
                # each image's own tile edges, as ticks on the border: an overlap
                # strip lies between two neighbouring ticks (turned: x edges run
                # across the inset, y edges down it)
                for axis, e in own:
                    if axis == "x":
                        t = top_ + e * sc
                        f.line(left, t, left + 1.8, t, "#ffffff", 0.35)
                        f.line(left + iw - 1.8, t, left + iw, t, "#ffffff", 0.35)
                    else:
                        t = left + (INSET - 1 - e) * sc
                        f.line(t, top_, t, top_ + 1.8, "#ffffff", 0.35)
                        f.line(t, top_ + iw - 1.8, t, top_ + iw, "#ffffff", 0.35)
        k = {"b": best, "c": worst}.get(letter)
        cap_y = yy + 4.2 + iw + 2.6
        if k is not None:
            eF = F_err.get(min(F_pos, key=lambda q: (F_pos[q][0] + TW / 2 - x0 - _c[1]) ** 2
                               + (F_pos[q][1] + TH / 2 - y0 - _c[0]) ** 2))
            s = (f"focus error: FathomScan {eF:+.1f} µm, Launcher {L_err[k]:+.1f} µm"
                 .replace("-", "−"))
            f.text(ix0 + iw + gap / 2, cap_y, s, 4.8, "#555555", align="center")
        else:
            pct = lambda d: "/".join(f"{100 * (1 - d[ch][0]):.0f}" for ch in CHANNELS)
            f.lines(ix0 + iw + gap / 2, cap_y,
                    ["Ticks: each image's own tile edges. Row seams darker than the fields beside them",
                     f"(385/473/568 nm, this view): FathomScan {pct(dim_F)}%, Launcher + Fiji {pct(dim_L)}%"],
                    4.6, "#555555", align="center")
        # Launcher's laser spot: an arrow to the glow (its centre may lie just outside the crop)
        lx = ix0 + iw + gap
        for u, v in spots:                         # unturned inset px -> turned page mm
            tx_ = lx + min(max(INSET - 1 - v, 14), INSET - 14) * sc
            ty_ = yy + 4.2 + min(max(u, 14), INSET - 14) * sc
            dx_ = -7.0 if tx_ > lx + iw / 2 else 7.0
            dy_ = -6.0 if ty_ > yy + 4.2 + iw / 2 else 6.0
            f.arrow(tx_ + dx_, ty_ + dy_, tx_ + 0.35 * dx_ / 7.0, ty_ + 0.35 * dy_ / 6.0, "#ffffff", 0.35, head=1.0)
            lab_x, lab_y = tx_ + dx_ + (-0.6 if dx_ < 0 else 0.6), ty_ + dy_ + (-0.6 if dy_ < 0 else 1.8)
            wl = f.text_width("HL04 laser", 4.8, bold=True)
            f.rect(lab_x - (wl if dx_ < 0 else 0) - 0.5, lab_y - 1.9, wl + 1.0, 2.5, fill="#000000", alpha=0.6,
                   radius=0.4)
            f.text(lab_x, lab_y, "HL04 laser", 4.8, "#ffffff", bold=True, align="right" if dx_ < 0 else "left")
        bar = 200 / UPP * iw / INSET
        f.scalebar(ix0 + iw - 1.5, yy + 4.2 + iw - 2.0, bar, "200 µm", size=4.8)
        yy += 4.2 + iw + 5.0


OUT.mkdir(parents=True, exist_ok=True)
hv, wv = ov_F.shape[:2]
render(draw, 180.0, max(3.0 + 3 * (4.2 + 36.0 + 5.0) + 2.5, 11.0 + 46.0 * hv / wv + 36.0), OUT / "launcher_af_side_by_side")

# Both views at half resolution, side by side, for zooming in an image viewer
half_F = turn(merge(overview(F_img, y0, x0, 2), lev_F))
half_L = turn(merge(overview(L_img, 0, 0, 2), lev_L))
hh = min(half_F.shape[0], half_L.shape[0])
gap = np.full((hh, 48, 3), 255, np.uint8)
both = np.concatenate([half_F[:hh], gap, half_L[:hh]], axis=1)
to_qimage(both).save(str(OUT / "launcher_af_side_by_side_half.jpg"), "JPG", 88)
print(f"  launcher_af_side_by_side_half.jpg: {both.shape[1]} x {both.shape[0]} (left FathomScan, right Launcher)")
