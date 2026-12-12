"""The whole slide: FathomScan beside Zaber Launcher with its HL04 autofocus.

    python wholeslide_side_by_side.py

A review figure, not yet a manuscript panel. Both tools imaged the same 168
fields (8 x 21) on 2 October 2026 - the slide's edges found from a survey
(experiments/slide_survey.py), the label excluded. FathomScan: one Start, its
own stitched files (run ws_fs1, 07:30). Launcher: Multi-D Acquisition with the
HL04 laser autofocus at every field (reflection reference + offset, re-made at
08:22), one row segment per run; a field whose autofocus faulted was skipped
and the row restarted at the next field (experiments/zl_wholeslide.py), and Fiji
Grid/Collection fused what it imaged at the stage positions
(experiments/fiji_stitch.py ... stage: its registration cannot place a grid with
holes - each island of tiles lands at the origin).

Focus error per field against that day's z-stack ground truth (truth_ws_385.json,
Brenner), fields with no structure to focus on (edge of the stack or contrast
below 1.2) left unscored. Launcher's mosaic is placed in FathomScan's by stage
coordinates and aligned by correlation; each image is scaled by its own tissue
percentiles, Launcher's then matched to FathomScan's on the tissue both imaged.

Writes figures/review/wholeslide_side_by_side.{pdf,png} and
figures/review/wholeslide_side_by_side_quarter.jpg (both views at a quarter resolution).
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

WS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\wholeslide_2026-10-02")
LAUNCH = WS / "launcher_ws"
FS = Path(glob.glob(str(WS / "fathomscan_runs" / "ws_fs1" / "scans" / "scan_*" / "area1"))[0])
OUT = PAPER / "figures" / "review"
TW, TH = 2048, 1500
CHANNELS = ("385", "473", "568")
LEVELS = {"385": (20.0, 99.6, 0.95), "473": (20.0, 99.95, 0.55), "568": (20.0, 99.2, 1.0)}
DOF = 10.0
STEP = 8                 # overview sampling
INSET = 800              # inset size, full-resolution pixels (1.35 mm)
UPP = 1.6894             # um per pixel, both mosaics
FS_FILES_S = 103.0       # FathomScan Start -> stitched files on disk (ws_fs1 log)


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
L_stage = {(r["row"], r["col"]): (r["x"], r["y"]) for r in L_recs["records"] if r["channel"] == "385"}
L_z = {(r["row"], r["col"]): r["z"] for r in L_recs["records"] if r["channel"] == "385"}
L_skipped = {(s["row"], s["col"]) for s in L_recs["skipped"]}
# Placed at the stage positions (fiji_stitch.py ... stage): with 122 fields
# missing the tiles form islands, and Fiji's registration piled them all at (0, 0).
reg = positions(LAUNCH / "tiles" / "TileConfiguration_385.txt")
mx, my = min(p[0] for p in reg.values()), min(p[1] for p in reg.values())
L_pos = {k: (p[0] - mx, p[1] - my) for k, p in reg.items()}       # in the fused image
M_L, res_L = affine(L_stage, L_pos)
L_img = {ch: tifffile.imread(str(LAUNCH / "fiji_stage" / f"ch{ch}" / "img_t1_z1_c1")) for ch in CHANNELS}
LH = min(a.shape[0] for a in L_img.values())
LW = min(a.shape[1] for a in L_img.values())
L_img = {ch: a[:LH, :LW] for ch, a in L_img.items()}
fiji = json.loads((LAUNCH / "fiji_stage" / "fiji_timing.json").read_text())

acq = json.loads((FS / "acquisition.json").read_text())
F_stage = {(r["row"], r["col"]): (r["actual_x_um"], r["actual_y_um"]) for r in acq["records"] if r["channel"] == "385"}
F_z = {(r["row"], r["col"]): r["actual_z_um"] for r in acq["records"] if r["channel"] == "385"}
F_pos = positions(FS / "TileConfiguration_ch385.txt")
M_F, res_F = affine(F_stage, F_pos)
F_img = {ch: tifffile.memmap(str(FS / f"stitched_ch{ch}.tif")) for ch in CHANNELS}
H, W = F_img["385"].shape
print(f"affine residuals: Launcher {res_L:.1f} px , "
      f"FathomScan {res_F:.1f} px")

truth = {(f["row"], f["col"]): f for f in json.loads((WS / "truth_ws_385.json").read_text())["fields"]}


def focus_errors(z):
    out = {}
    for k, v in z.items():
        t = truth.get(k)
        ok = t is not None and not t["edge"]["brenner"] and t["contrast"]["brenner"] >= 1.2
        out[k] = v - t["best"]["brenner"] if ok else None
    return out


L_err, F_err = focus_errors(L_z), focus_errors(F_z)


def window(a, ya, yb, xa, xb, step=1):
    """a[ya:yb:step, xa:xb:step] as float, zero where the window leaves the mosaic."""
    out = np.zeros(((yb - ya + step - 1) // step, (xb - xa + step - 1) // step), np.float32)
    sy, sx = max(0, -ya), max(0, -xa)
    sy, sx = -(-sy // step) * step, -(-sx // step) * step
    part = np.asarray(a[ya + sy:yb:step, xa + sx:xb:step], np.float32)
    out[sy // step:sy // step + part.shape[0], sx // step:sx // step + part.shape[1]] = part
    return out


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


# ------------------------------------- Launcher's mosaic in FathomScan's frame
# Launcher pixel (0, 0) sits at FathomScan pixel (ox, oy): F(q) = L(q - o)
ox, oy = (int(round(v)) for v in to_px(M_F, *to_stage(M_L, 0.0, 0.0)))
Fo = {ch: window(a, 0, H, 0, W, STEP) for ch, a in F_img.items()}
for _ in range(2):
    Lo = {ch: window(a, -oy, H - oy, -ox, W - ox, STEP) for ch, a in L_img.items()}
    valid = Lo["385"] > 0
    s, snr = phase_shift(highpass(Lo["385"], valid), highpass(Fo["385"], valid))
    # L_view(r) = F(r - s): Launcher's content lies s too far on, so place it s back
    ox, oy = ox - s[1] * STEP, oy - s[0] * STEP
    print(f"overview alignment: shift {s} (x{STEP} px), peak {snr:.0f} sd")
Lo = {ch: window(a, -oy, H - oy, -ox, W - ox, STEP) for ch, a in L_img.items()}
L_valid = Lo["385"] > 0
print(f"Launcher mosaic origin at FathomScan ({ox}, {oy}); FathomScan mosaic {W} x {H}")
L_in_F = {k: (p[0] + ox, p[1] + oy) for k, p in L_pos.items()}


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
    """Launcher levels that map each channel's 20th and 90th tissue percentiles,
    over what both imaged, where FathomScan's go (its laser spot would otherwise
    set its white level)."""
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
both = {k: v for k, v in L_err.items() if v is not None and F_err.get(k) is not None}
worst = max(both, key=lambda k: abs(both[k]))
best = min(both, key=lambda k: abs(both[k]))


def richest(field):
    """Centre (FathomScan px) of the inset with most texture inside the field's own part."""
    px, py = (int(round(v)) for v in F_pos[field])
    xa, xb, ya, yb = px + 200, px + TW - 200 - INSET, py + 150, py + TH - 150 - INSET
    sub = np.asarray(F_img["385"][ya:yb + INSET:4, xa:xb + INSET:4], np.float32)
    e = ndimage.uniform_filter(highpass(sub, np.ones_like(sub, bool)) ** 2, INSET // 4)
    e = e[INSET // 8:INSET // 8 + (yb - ya) // 4 + 1, INSET // 8:INSET // 8 + (xb - xa) // 4 + 1]
    iy, ix = np.unravel_index(np.argmax(e), e.shape)
    return int(ya + iy * 4 + INSET // 2), int(xa + ix * 4 + INSET // 2)


def cut(img, cy, cx, oy_=0, ox_=0, n=INSET):
    return {ch: window(a, cy - oy_ - n // 2, cy - oy_ + n // 2, cx - ox_ - n // 2, cx - ox_ + n // 2)
            for ch, a in img.items()}


insets = []
for letter, k, what in (("c", worst, "furthest from focus"), ("d", best, "nearest focus")):
    cy, cx = richest(k)
    fc, lc = cut(F_img, cy, cx), cut(L_img, cy, cx, oy, ox)
    keep = lc["385"] > 0
    s, snr = phase_shift(highpass(fc["385"], np.ones_like(keep)), highpass(lc["385"], keep))
    if max(map(abs, s)) <= 40 and snr > 8:      # same day: only a few px of local error
        fc = cut(F_img, cy + s[0], cx + s[1])
    print(f"inset {letter} r{k[0]}c{k[1]}: local shift {s} ({snr:.0f} sd)")
    insets.append((letter, f"Launcher's imaged field {what} (r{k[0]}c{k[1]})", k, (cy, cx),
                   turn(merge(fc, lev_F)), turn(merge(lc, lev_L))))


def centres(pos):
    return {k: ((px + TW / 2) / STEP, (py + TH / 2) / STEP) for k, (px, py) in pos.items()}


C_F = centres(F_pos)


def summary(err_map):
    e = np.array([abs(v) for v in err_map.values() if v is not None])
    return len(e), float(np.median(e)), int(np.sum(e <= DOF))


n_F, med_F, in_F = summary(F_err)
n_L, med_L, in_L = summary(L_err)
n_Fb, med_Fb, in_Fb = summary({k: F_err.get(k) for k in L_err})
n_trusted = sum(1 for k in truth if focus_errors({k: 0.0})[k] is not None)
print(f"FathomScan: {len(F_z)} fields imaged, {n_F} scored: median {med_F:.1f} um, {in_F} within +/-{DOF:g} um")
print(f"  on Launcher's {len(L_z)} fields: {n_Fb} scored, median {med_Fb:.1f} um, {in_Fb} within")
print(f"Launcher: {len(L_z)} imaged, {len(L_skipped)} skipped, {n_L} scored: median {med_L:.1f} um, {in_L} within")
L_acq_s = float(L_recs["seconds"])
L_wall_s = float(L_recs["wall_s_this_call"])
n_runs = int(L_recs["runs"])


# ----------------------------------------------------------------- figure
PW = 174.0                                    # panel width, mm
hv, wv = ov_F.shape[:2]
PH = PW * hv / wv
MM = PW / wv                                  # page mm per overview px
H_UN = H / STEP


def page(cx, cy):
    """Unturned overview px -> turned page offsets (mm) inside a panel."""
    return (H_UN - 1 - cy) * MM, cx * MM


def draw(f):
    x0 = 3.0
    tops = (9.0, 9.0 + PH + 13.0)
    panels = [("a", "FathomScan", f"one Start: {len(F_z)} of 168 fields, its own flat-corrected stitched files",
               ov_F, F_err, None),
              ("b", "Zaber Launcher + Fiji",
               f"Multi-D Acquisition, HL04 autofocus at every field: {len(L_z)} imaged, "
               f"{len(L_skipped)} skipped on autofocus faults", ov_L, L_err, L_skipped)]
    for (letter, name, sub, ov, err, skipped), top in zip(panels, tops):
        f.label(0, top - 6.0, letter)
        f.text(x0, top - 3.2, name, 6.6, DARK, bold=True)
        f.text(x0 + f.text_width(name, 6.6, bold=True) + 2.0, top - 3.2, sub, 5.2, "#555555")
        f.image(x0, top, PW, PH, ov)
        for k, (cx, cy) in C_F.items():
            tx, ty = page(cx, cy)
            tx, ty = x0 + tx, top + ty
            if skipped is not None and k in skipped:
                hw, hh = TH / 2 / STEP * MM * 0.93, TW / 2 / STEP * MM * 0.93
                f.rect(tx - hw, ty - hh, 2 * hw, 2 * hh, stroke="#777777", width=0.25, dash=(2, 2))
                f.text(tx, ty, "\u00d7", 5.0, "#888888", align="center", valign="middle")
                continue
            e = err.get(k)
            if e is None:
                continue
            s = f"{e:+.0f}".replace("-", "\u2212")
            colour = "#ffffff" if abs(e) <= DOF else ORANGE
            wtxt = f.text_width(s, 4.0, bold=True)
            f.rect(tx - wtxt / 2 - 0.4, ty - 1.1, wtxt + 0.8, 2.2, fill="#000000", alpha=0.55, radius=0.4)
            f.text(tx, ty, s, 4.0, colour, bold=True, align="center", valign="middle")
        for il, _t, _k, (cy, cx), *_r in insets:
            bx, by = page((cx + INSET / 2) / STEP, (cy + INSET / 2) / STEP)
            side = INSET / STEP * MM
            f.rect(x0 + bx, top + by - side, side, side, stroke="#ffffff", width=0.3)
            f.text(x0 + bx - 0.5, top + by - side + 1.2, il, 5.5, "#ffffff", bold=True, align="right",
                   valign="middle")
        f.scalebar(x0 + PW - 2.0, top + PH - 2.5, 5000 / (STEP * UPP) * MM, "5 mm")
    y = tops[1] + PH + 4.0
    f.lines(x0, y, [f"FathomScan: {FS_FILES_S:.0f} s from Start to stitched files, all {len(F_z)} fields; "
                    f"{in_F} of {n_F} scored fields within \u00b1{DOF:g} \u00b5m of best focus "
                    f"(median |error| {med_F:.1f} \u00b5m)",
                    f"Launcher: {L_acq_s:.0f} s of acquisition over {n_runs} runs ({L_wall_s / 60:.0f} min with "
                    f"the restarts after each fault), then Fiji {fiji['total_inside_s']:.0f} s "
                    f"({fiji['total_wall_s']:.0f} s with start-up)",
                    f"On Launcher's {len(L_z)} fields: Launcher {in_L} of {n_L} within \u00b1{DOF:g} \u00b5m "
                    f"(median {med_L:.1f} \u00b5m), FathomScan {in_Fb} of {n_Fb} (median {med_Fb:.1f} \u00b5m)"],
            5.0, DARK)
    notes = ["Numbers: each field's focus error (\u00b5m) against a z-stack ground truth taken the same morning; "
             f"orange beyond \u00b1{DOF:g} \u00b5m (the 4\u00d7 depth of field); blank: nothing in the field to focus on.",
             "\u00d7: Launcher's autofocus faulted (Limit Error) and the field was skipped - Launcher aborts the whole "
             "run on a fault, so it was restarted at the next field.",
             "Same slide, same 168 stage positions, 385/473/568 nm at 4/10/20 ms. Launcher tiles raw (no flat-field), "
             "shown at FathomScan's tissue brightness per channel. Turned a quarter clockwise."]
    f.lines(x0, y + 9.5, notes, 4.6, "#555555")
    iy = y + 18.0
    iw, gap = 41.0, 2.0
    for j, (letter, title, k, _c, a, b) in enumerate(insets):
        lx = x0 + j * (2 * iw + gap + 6.0)
        f.label(lx - 3.0, iy, letter)
        f.text(lx, iy + 2.6, title, 5.2, DARK, bold=True)
        for i, (img, nm) in enumerate(((a, "FathomScan"), (b, "Launcher"))):
            left = lx + i * (iw + gap)
            f.image(left, iy + 4.2, iw, iw, img)
            f.text(left + 1.0, iy + 6.6, nm, 5.0, "#ffffff", bold=True)
        s = f"focus error: FathomScan {F_err[k]:+.1f} \u00b5m, Launcher {L_err[k]:+.1f} \u00b5m".replace("-", "\u2212")
        f.text(lx + iw + gap / 2, iy + 4.2 + iw + 2.6, s, 4.8, "#555555", align="center")
        f.scalebar(lx + iw - 1.5, iy + 4.2 + iw - 2.0, 200 / UPP * iw / INSET, "200 \u00b5m", size=4.8)


OUT.mkdir(parents=True, exist_ok=True)
page_h = 9.0 + 2 * PH + 13.0 + 4.0 + 18.0 + 4.2 + 41.0 + 5.0
render(draw, 180.0, page_h, OUT / "wholeslide_side_by_side")

# Both views at a quarter resolution, one above the other, for zooming in an image viewer
q = 4
qF = turn(merge({ch: window(a, 0, H, 0, W, q) for ch, a in F_img.items()}, lev_F))
qL = turn(merge({ch: window(a, -oy, H - oy, -ox, W - ox, q) for ch, a in L_img.items()}, lev_L))
both_img = np.concatenate([qF, np.full((48, qF.shape[1], 3), 255, np.uint8), qL], axis=0)
to_qimage(both_img).save(str(OUT / "wholeslide_side_by_side_quarter.jpg"), "JPG", 88)
print(f"  wholeslide_side_by_side_quarter.jpg: {both_img.shape[1]} x {both_img.shape[0]} (top FathomScan, bottom Launcher)")
