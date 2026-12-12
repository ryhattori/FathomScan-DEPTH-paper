"""Figures for the FathomScan manuscript.

    python make_figures.py            # every figure
    python make_figures.py 1 2 S3     # just these

Every number drawn here is read from analysis/*.json (computed from the scan
records by the scripts in analysis/) or is a measured value quoted with its
source in MEASURED below. Every picture is cut from a real scan. Nothing is
simulated.
"""
from __future__ import annotations

import json
import math
import statistics as st
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = Path(r"C:\Users\USER\FathomScan")
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "tools"))
from figlib import (BLUE, CH, DARK, GREEN, GREY, ORANGE, PURPLE, SKY,  # noqa: E402
                    VERMILLION, YELLOW, colormap, render)

A = HERE / "analysis"
OUT = HERE / "figures"
ASSETS = OUT / "assets"
SCAN = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs\cal1\scans\scan_20260930_224721\area1")
CALDIR = Path(r"C:\Users\USER\Documents\FathomScan")
# Fig. 1b: the whole slide, from the final code's kept scan (experiments/final_batch.sh,
# fin_new_02, 3 Oct 2026; FathomScan-paper/NOTES.md). Its timing comes from final_summary.json.
WS_TAG = "fin_new_02"
WS_RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\speed_2026-10-02\fathomscan_runs")
WS_SCAN = next(iter(sorted((WS_RUNS / WS_TAG / "scans").glob("scan_*/area1"))), WS_RUNS)

# Measured values quoted from logs, with where they came from.
MEASURED = {
    # FathomScan log of the example scan (2026-09-30 22:47, cal1,
    # scan_20260930_224721: commit ef89dae - pooled focus score, every-seam
    # calibration - default settings, 108 fields x 3 channels, 4x): "seconds
    # per field: capture 0.19, focus 0.18, move 0.13, ... settle 0.01
    # (accounted 0.51 of 0.52)", "scan finished ... in 57 s", "total 1 min
    # 00 s from Start: scanning 57 s, then 3 s finishing". (Until that
    # evening the example was example_head, 12:37, release 61b3fb2: 0.54 s
    # per field, 59 s, then 21 s.)
    "current": dict(focus=0.18, capture=0.19, move=0.13, settle=0.01, other=0.01,
                    wall=0.52, scan_s=57, finish_s=3),
    # Whole-slide render of the stitched image, 3 channels, compiled kernel
    # (benchmark of 2026-09-29).
    "render_s": dict(compiled=7.7),
    "area_mm2": 790.76, "fields": 108, "images": 324,
    # The whole slide (WS_SCAN): its log, "seconds per field: focus 0.24, capture 0.19,
    # move 0.13, grab 0.13, laser 0.07, led_on 0.06, settle 0.01 ... (accounted 0.65 of
    # 0.69 wall clock)", "scan finished: 504 image(s) from 168 tile(s) in 1 min 56 s;
    # 6 laser lock(s)", "total 2 min 00 s from Start: scanning 1 min 56 s, then 4 s".
    # grab and led_on overlap the capture; "other" is the rest of the wall clock.
    "wholeslide": dict(focus=0.24, capture=0.19, move=0.13, settle=0.01, other=0.12,
                       wall=0.69, scan_s=116, finish_s=4, fields=168, area_mm2=1272.45),
    # the second whole-slide scan (ws_cur2): "focus 0.28, capture 0.19, move 0.13, grab 0.13,
    # laser 0.10, led_on 0.06, settle 0.01 ... (accounted 0.72 of 0.75 wall clock)"
    "wholeslide_2": dict(focus=0.28, capture=0.19, move=0.13, settle=0.01, other=0.14, wall=0.75),
    "um_per_px": 1.69, "objective": "4x / NA 0.20",
}

# Depth of field of the 4x / NA 0.20 objective with 2x2-binned 6.9 um pixels
# at the measured 4.08x: lambda/NA^2 + e/(M NA) = 0.46/0.04 + 6.9/(4.08*0.2)
# = 11.5 + 8.5 = 20 um in all, i.e. +-10 um.
DOF_HALF_UM = 10.0


def boxplot(f, ax, xc, vals, color, width=3.2, r=0.42, seed=0):
    """A box (quartiles, median; whiskers to the furthest points within 1.5 IQR) with every
    value drawn over it as a point, jittered sideways."""
    v = np.sort(np.asarray(vals, float))
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    lo = v[v >= q1 - 1.5 * (q3 - q1)].min()
    hi = v[v <= q3 + 1.5 * (q3 - q1)].max()
    X = ax.X(xc)
    f.line(X, ax.Y(q3), X, ax.Y(hi), color, 0.3)
    f.line(X, ax.Y(q1), X, ax.Y(lo), color, 0.3)
    for e in (lo, hi):
        f.line(X - width / 4, ax.Y(e), X + width / 4, ax.Y(e), color, 0.3)
    f.rect(X - width / 2, ax.Y(q3), width, max(ax.Y(q1) - ax.Y(q3), 0.05), fill=color, alpha=0.18)
    f.rect(X - width / 2, ax.Y(q3), width, max(ax.Y(q1) - ax.Y(q3), 0.05), stroke=color, width=0.3)
    f.line(X - width / 2, ax.Y(med), X + width / 2, ax.Y(med), color, 0.55)
    jit = np.random.default_rng(seed).uniform(-0.32 * width, 0.32 * width, len(vals))
    for j, val in zip(jit, vals):
        f.circle(X + j, ax.Y(val), r, fill=color, stroke="#ffffff", width=0.12)
    return med, q1, q3


def load(name):
    return json.loads((A / name).read_text())


def sci(p):
    """7e-17 -> '7 × 10⁻¹⁷'."""
    m, e = f"{p:.0e}".split("e")
    sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"{m} × 10{str(int(e)).translate(sup)}"


def hexrgb(rgb):
    return "#%02x%02x%02x" % tuple(int(v) for v in rgb)


# ---------------------------------------------------------------- assets
def slide_assets(scan=None, name="slide", section=(0.370, 0.489, 0.489), hi_pct=None,
                 patch_hi_pct=None):
    """Upright slide composite, one section, and a full-resolution patch.

    hi_pct {channel: percentile} raises a channel's white level to that percentile of the
    slide (the docs' 99.2 clipped 6% of the 568-nm tissue and 22% of the hippocampus);
    patch_hi_pct lifts each channel's white level for the full-resolution patch to that
    percentile of the patch where it is higher, so its brightest layer is not clipped."""
    scan = SCAN if scan is None else scan
    ASSETS.mkdir(parents=True, exist_ok=True)
    cache = ASSETS / f"{name}.npz"
    if cache.exists():
        d = np.load(cache)
        return {k: d[k] for k in d.files}
    import make_docs_examples as mde
    images = {n: mde.Upright(m, True) for n, m in mde.stitched(scan).items()}
    H, W = next(iter(images.values())).shape
    levels = mde.channel_levels(images)
    for ch, q in (hi_pct or {}).items():
        lo, _hi, w = levels[ch]
        levels[ch] = (lo, float(np.percentile(images[ch].crop(0, H, 0, W, 4), q)), w)
    slide = mde.region(images, levels, 0, H, 0, W, 8)
    sx, sy, ss = section
    size = int(ss * H)
    sc0 = max(0, min(W - size, int(sx * W) - size // 2))
    sr0 = max(0, min(H - size, int(sy * H) - size // 2))
    section = mde.region(images, levels, sr0, sr0 + size, sc0, sc0 + size, 4)
    pw, ph = 900, 600
    pc0, pr0 = int(0.3715 * W) - pw // 2, int(0.425 * H) - ph // 2
    plevels = dict(levels)
    if patch_hi_pct is not None:
        for ch, (lo, hi, w) in levels.items():
            q = float(np.percentile(images[ch].crop(pr0, pr0 + ph, pc0, pc0 + pw, 1), patch_hi_pct))
            plevels[ch] = (lo, max(hi, q), w)
    patch = mde.region(images, plevels, pr0, pr0 + ph, pc0, pc0 + pw, 1)
    per_channel = {name: mde.region(images, levels, sr0, sr0 + size, sc0, sc0 + size, 8, only=name)
                   for name in images}
    patch_channel = {name: mde.region(images, plevels, pr0, pr0 + ph, pc0, pc0 + pw, 1, only=name)
                     for name in images}
    np.savez_compressed(cache, slide=slide, section=section, patch=patch,
                        sect=np.array([sr0, sc0, size, H, W]), pat=np.array([pr0, pc0, ph, pw]),
                        **{f"ch{k}": v for k, v in per_channel.items()},
                        **{f"patch_ch{k}": v for k, v in patch_channel.items()})
    return slide_assets(scan, name, section, hi_pct, patch_hi_pct)


def seam_overlays():
    """One textured seam, overlaid as placed by nominal and by calibrated geometry."""
    cache = ASSETS / "seam.npz"
    if cache.exists():
        d = np.load(cache)
        return {k: d[k] for k in d.files}
    import tifffile
    from scipy.ndimage import shift as subshift
    geo = load("seam_geometry.json")
    fit = load("seam_geometry_fit.json")["axes"]["X"]
    xs = [p for p in geo["pairs"] if p["axis"] == "X" and p["peak"] >= 0.3
          and abs(abs(p["along"]) * 1.69 - p["step_um"]) < 150]
    best = max(xs, key=lambda p: p["peak"])
    acq = json.loads((SCAN / "acquisition.json").read_text())
    recs = {(r["row"], r["col"]): r for r in acq["records"] if r["channel"] == "385"}
    a = tifffile.imread(str(SCAN / recs[tuple(best["a"])]["file"])).astype(np.float32)
    b = tifffile.imread(str(SCAN / recs[tuple(best["b"])]["file"])).astype(np.float32)
    h, w = a.shape
    sign = 1.0 if best["along"] > 0 else -1.0

    def overlay(sx, sy, crop=240):
        # b(q) = a(q + s): move b by +s into a's frame, sub-pixel.
        bb = subshift(b, (sy, sx), order=1, mode="constant", cval=np.nan)
        x0 = int(max(0, sx)) if sx > 0 else 0
        x1 = w if sx > 0 else int(w + sx)
        xc = (x0 + x1) // 2
        strip = a[:, max(0, xc - 60):xc + 60]
        k = np.convolve(strip.std(axis=1), np.ones(crop) / crop, mode="valid")
        yc = int(np.argmax(k)) + crop // 2
        ys = slice(max(0, yc - crop // 2), max(0, yc - crop // 2) + crop)
        xsl = slice(max(0, xc - crop // 2), max(0, xc - crop // 2) + crop)
        A_, B_ = a[ys, xsl], bb[ys, xsl]
        B_ = np.nan_to_num(B_, nan=np.nanmedian(B_))

        def norm(v):
            lo, hi = np.percentile(v, 2), np.percentile(v, 99.6)
            return np.clip((v - lo) / (hi - lo), 0, 1)
        A_, B_ = norm(A_), norm(B_)
        rgb = np.stack([A_, B_, A_], axis=-1)       # magenta / green
        return (rgb * 255).astype(np.uint8)
    step = best["step_um"]
    nominal = overlay(sign * step / geo["nominal_upp"], 0.0)
    cal_along = sign * step / fit["upp"]
    calibrated = overlay(cal_along, abs(cal_along) * math.tan(math.radians(fit["rot_deg"])))
    np.savez_compressed(cache, nominal=nominal, calibrated=calibrated,
                        info=np.array([best["peak"], step, geo["nominal_upp"], fit["upp"]]))
    return seam_overlays()



def _fig1a(f):
    """Panel a of Fig. 1: the instrument, the three threads, the stored calibration, the files.
    Every text 5 pt or larger at print size (Nature's minimum)."""
    BOX, EDGE, SUB = "#ffffff", "#9aa5b4", "#3f3f3f"
    ACQ, SCOUT, WRITE = "#dbe8f6", "#e3f1ea", "#f6ead8"
    T5, T55, T6 = 5.0, 5.5, 6.0

    # -- the microscope (left)
    cx = 16
    f.text(4.2, 3.4, "Microscope", 6.5, DARK, bold=True)
    f.box(cx - 7.5, 6.5, 15, 5.6, "Camera", "USB3", size=6.0)
    f.rect(cx - 1.2, 12.1, 2.4, 22.9, fill="#e9edf2", stroke="#9aa5b4", width=0.2)
    f.box(cx - 7, 15.0, 14, 4.4, "Filter turret", size=T55, bold=False)
    f.box(0.3, 20.8, 12.3, 6.0, "LEDs", "385·473·568", size=T55)
    f.arrow(12.6, 23.8, cx - 1.4, 23.8, SKY, 0.45, 0.9)
    f.rect(0.3, 28.0, 12.3, 7.0, fill="#f7f7f7", stroke="#a8a8a8", width=0.25, radius=1.2, dash=(1.5, 1.0))
    f.text(6.45, 30.6, "Laser AF", T55, "#777777", bold=True, align="center", valign="middle")
    f.text(6.45, 33.1, "optional", T5, "#888888", align="center", valign="middle")
    f.line(12.6, 31.5, cx, 31.5, "#a8a8a8", 0.25, dash=(1.2, 1.2))
    f.line(cx, 31.5, cx, 42.4, "#a8a8a8", 0.25, dash=(1.2, 1.2))
    f.polygon([(cx - 3.3, 35.2), (cx + 3.3, 35.2), (cx + 2.1, 39.9), (cx - 2.1, 39.9)], fill="#cfd6df",
              stroke="#7d8896", width=0.2)
    f.text(cx + 3.6, 38.2, "Objective", T55, "#555555")
    f.arrow(cx - 5.4, 40.0, cx - 5.4, 35.4, DARK, 0.3, 0.7)
    f.arrow(cx - 5.4, 35.6, cx - 5.4, 40.2, DARK, 0.3, 0.7)
    f.text(cx - 6.4, 38.6, "Focus", T55, "#555555", align="right")
    f.rect(cx - 11.5, 42.4, 23, 1.1, fill="#bcd8f5", stroke="#6b93bd", width=0.15)
    f.box(cx - 12.5, 43.8, 25, 4.8, "XY stage", size=T55, bold=False)
    f.lines(cx, 52.8, ["stage, focus, LEDs,", "turret: one Zaber", "serial chain"], T5, "#555555", align="center")
    f.arrow(cx + 9.5, 21.0, 39.6, 21.0, DARK, 0.35, 1.0)
    f.arrow(39.6, 26.4, cx + 9.5, 26.4, DARK, 0.35, 1.0)
    f.text(32.6, 19.6, "images", T5, "#555555", align="center")
    f.text(32.6, 29.6, "control", T5, "#555555", align="center")

    # -- FathomScan: one process, three threads
    sx, sy, sw, sh = 40, 1.5, 98.5, 77.5
    f.rect(sx, sy, sw, sh, fill="#f7f9fc", stroke=BLUE, width=0.35, radius=1.5)
    f.text(sx + 2, sy + 4.4, "FathomScan", 6.8, DARK, bold=True)
    f.text(sx + 2 + f.text_width("FathomScan ", 6.8, True), sy + 4.4,
           "one process on the microscope's PC, three threads", T55, SUB)
    lx, lw, cx0 = sx + 1.5, sw - 3, sx + 16.0          # lanes; steps start at cx0
    stw, gap = 18.75, 1.4

    def lane(y, h, colour, name, sub):
        f.rect(lx, y, lw, h, fill=colour, stroke="#b3bcc8", width=0.2, radius=0.9)
        f.text(lx + 1.3, y + 3.6, name, T6, DARK, bold=True)
        f.lines(lx + 1.3, y + 6.4, sub, T5, SUB, lead=1.2)

    def step(i, y, h, title, body, n=None):
        x = cx0 + i * (stw + gap)
        f.rect(x, y, stw, h, fill=BOX, stroke=EDGE, width=0.22, radius=0.7)
        if n is not None:
            f.circle(x + 2.1, y + 2.5, 1.5, fill=BLUE)
            f.text(x + 2.1, y + 2.55, str(n), T5, "#ffffff", bold=True, align="center", valign="middle")
        f.text(x + (4.2 if n is not None else 1.2), y + 3.4, title, 5.8, DARK, bold=True)
        f.lines(x + 1.2, y + 6.3, body, T5, SUB, lead=1.17)
        return x

    # acquisition: the per-field loop, and the focus tiers
    y1 = sy + 6.5
    lane(y1, 31.0, ACQ, "Acquisition", ["every field", "", "first field:", "image sweep;", "laser only if",
                                         "it finds none"])
    ys1 = y1 + 2.4
    xs = [step(0, ys1, 13.4, "Move", ["next field;", "issued during", "the last readout"], 1),
          step(1, ys1, 13.4, "Focus", ["predicted from", "neighbours; its", "error sets tier ↓"], 2),
          step(2, ys1, 13.4, "Image", ["385·473·568 nm,", "each LED lit only", "in its exposure"], 3),
          step(3, ys1, 13.4, "Save", ["frame + record", "to disk; field to", "both threads ↓"], 4)]
    for i in range(3):
        f.arrow(xs[i] + stw + 0.15, ys1 + 6.7, xs[i + 1] - 0.15, ys1 + 6.7, DARK, 0.28, 0.7)
    f.polyline([(xs[3] + stw / 2, ys1), (xs[3] + stw / 2, ys1 - 1.3), (xs[0] + stw / 2, ys1 - 1.3)],
               DARK, 0.28)
    f.arrow(xs[0] + stw / 2, ys1 - 1.3, xs[0] + stw / 2, ys1 - 0.1, DARK, 0.28, 0.7)
    f.text((xs[1] + xs[2] + stw) / 2, ys1 - 1.9, "next field", T5, SUB, align="center")
    yt = ys1 + 15.2
    tiers = [("learn", "no neighbour measured:", "full sweep, 120 µm"),
             ("verify", "sweep from prediction,", "as wide as recent errors"),
             ("trust", "3 errors within 4 µm:", "no sweep; audits re-check")]
    tw_ = (4 * stw + 3 * gap - 2 * 1.2) / 3
    f.line(xs[1] + stw / 2, ys1 + 13.4, xs[1] + stw / 2, yt - 0.45, DARK, 0.25)
    f.line(cx0 + tw_ / 2, yt - 0.45, cx0 + 2 * (tw_ + 1.2) + tw_ / 2, yt - 0.45, DARK, 0.25)
    for i, (name, l1, l2) in enumerate(tiers):
        x = cx0 + i * (tw_ + 1.2)
        f.line(x + tw_ / 2, yt - 0.45, x + tw_ / 2, yt, DARK, 0.25)
        f.rect(x, yt, tw_, 11.0, fill="#eef4fb", stroke="#8fb0d6", width=0.22, radius=0.7)
        f.text(x + 1.2, yt + 3.3, name, 5.8, BLUE, bold=True)
        f.lines(x + 1.2, yt + 6.2, [l1, l2], T5, SUB, lead=1.17)

    # the seam scout
    y2 = y1 + 32.0
    lane(y2, 12.6, SCOUT, "Seam scout", ["each new seam,", "X and Y"])
    sb = (4 * stw + 3 * gap - 1.4) / 2
    for i, (title, body) in enumerate([("Rigid shift", "whole overlap, raw frames; ~0.1 s"),
                                       ("Knots", "along the seam; bend the blend band")]):
        x = cx0 + i * (sb + 1.4)
        f.rect(x, y2 + 1.7, sb, 9.2, fill=BOX, stroke=EDGE, width=0.22, radius=0.7)
        f.text(x + 1.2, y2 + 5.0, title, 5.8, DARK, bold=True)
        f.text(x + 1.2, y2 + 8.6, body, T5, SUB)
    xd = xs[3] + stw - 2.0
    f.arrow(xd, ys1 + 13.4, xd, y2 + 1.6, DARK, 0.28, 0.7)
    xe = xs[3] + stw + 0.65
    f.polyline([(xs[3] + stw, ys1 + 6.7), (xe, ys1 + 6.7), (xe, y2 + 13.1)], DARK, 0.28)
    f.arrow(xe, y2 + 13.0, xe, y2 + 14.7, DARK, 0.28, 0.7)

    # the stitch writer: online reconstruction, band by band
    y3 = y2 + 13.6
    lane(y3, 22.4, WRITE, "Stitch writer", ["online", "reconstruction,", "band by band"])
    ys3 = y3 + 2.0
    ws = [step(0, ys3, 13.4, "Wait", ["for the band's", "fields and the", "row after them"]),
          step(1, ys3, 13.4, "Place", ["one offset per", "field from all its", "seams; then frozen"]),
          step(2, ys3, 13.4, "Render", ["dark, flat field,", "camera angle;", "blend and bend"]),
          step(3, ys3, 13.4, "Write", ["BigTIFF band,", "flushed to disk", "at once"])]
    for i in range(3):
        f.arrow(ws[i] + stw + 0.15, ys3 + 6.7, ws[i + 1] - 0.15, ys3 + 6.7, DARK, 0.28, 0.7)
    f.arrow(cx0 + sb / 2, y2 + 10.9, ws[1] + stw / 2, ys3 - 0.1, DARK, 0.28, 0.7)
    f.arrow(cx0 + sb + 1.4 + sb / 2, y2 + 10.9, ws[2] + stw / 2, ys3 - 0.1, DARK, 0.28, 0.7)
    f.text(cx0, y3 + 19.6, "the last bands follow the last field by ~5 s; the threads use the cores the",
           T5, SUB)
    f.text(cx0, y3 + 21.6, "stage and camera leave idle", T5, SUB)

    # -- right: the file following the stage, the stored calibration, the files
    rx, rw = 141, 39
    f.text(rx, 4.4, "The file follows the stage", 5.8, DARK, bold=True)
    gx, gy, cw, chh, ncol, nrow = rx + 0.5, 6.5, 5.6, 4.1, 6, 5
    done, held, now = "#9ec5ea", "#dbe8f6", "#ffffff"
    for r in range(nrow):
        for c in range(ncol):
            x, y = gx + c * cw, gy + r * chh
            if r <= 2:
                f.rect(x, y, cw, chh, fill=done, stroke="#5b8dc4", width=0.2)
            elif r == 3:
                f.rect(x, y, cw, chh, fill=held, stroke="#5b8dc4", width=0.2)
            else:
                k = ncol - 1 - c                      # row 4 runs right to left
                if k < 3:
                    f.rect(x, y, cw, chh, fill=held, stroke="#5b8dc4", width=0.2)
                elif k == 3:
                    f.rect(x, y, cw, chh, fill=now, stroke=BLUE, width=0.55)
                else:
                    f.rect(x, y, cw, chh, stroke="#9aa5b4", width=0.2, dash=(1.0, 0.8))
    yb = gy + 3 * chh - 1.0
    f.rect(gx - 0.4, yb, ncol * cw + 0.8, 2.0, fill=ORANGE, alpha=0.55)
    f.arrow(gx + 2.5 * cw, gy + 4.5 * chh, gx + 1.3 * cw, gy + 4.5 * chh, BLUE, 0.3, 0.7)
    ly = gy + nrow * chh + 3.0
    for i, (fill, stroke, name) in enumerate([
            (done, "#5b8dc4", "written; offsets frozen"),
            (held, "#5b8dc4", "imaged; held back one row"),
            (ORANGE, None, "the band being written"),
            (now, BLUE, "the current field")]):
        y = ly + i * 2.55
        f.rect(rx + 0.5, y - 1.6, 2.8, 1.9, fill=fill, stroke=stroke, width=0.3 if stroke else 0.2,
               alpha=0.55 if fill == ORANGE else 1.0)
        f.text(rx + 4.2, y, name, T5, SUB)

    cy = 42.3
    f.rect(rx, cy, rw, 14.6, fill="#f4f6f9", stroke=EDGE, width=0.22, radius=0.9)
    f.text(rx + 1.3, cy + 3.5, "Calibration, per objective", 5.6, DARK, bold=True)
    f.lines(rx + 1.3, cy + 6.4, ["field size, camera angle:", "from every seam of one scan;",
                                 "lamp profiles: uniform slide;", "dark frame"], T5, SUB, lead=1.12)
    f.arrow(rx - 0.2, y3 + 6.0, lx + lw + 0.25, y3 + 6.0, DARK, 0.3, 0.8)
    f.line(rx - 0.2, y3 + 6.0, rx - 0.2, cy + 14.6, DARK, 0.3)
    oy = 58.6
    f.rect(rx, oy, rw, 20.4, fill="#f4f6f9", stroke=EDGE, width=0.22, radius=0.9)
    f.text(rx + 1.3, oy + 3.5, "On disk, per scan", 5.6, DARK, bold=True)
    f.lines(rx + 1.3, oy + 6.6, ["stitched_ch385/473/568.tif", "records.jsonl", "acquisition.json",
                                 "registered_offsets.json", "fields + TileConfiguration"], T5, SUB, lead=1.17)
    f.arrow(ws[3] + stw + 0.2, ys3 + 10.5, rx - 0.2, ys3 + 10.5, DARK, 0.3, 0.8)

# ------------------------------------------------------------ figure 1
def fig1(f):
    m = MEASURED
    # ---- a: what the software does, thread by thread (drafted from the manual's drawings,
    # docs/figures/overview, scan, focus and calibration, brought up to the current code)
    f.label(0, 0, "a")
    _fig1a(f)
    DY = 84                                   # b-e sit below the schematic
    # ---- b: the slide; one section merged and in each channel; a patch at full resolution
    f.label(92, DY, "b")
    s = slide_assets(WS_SCAN, "wholeslide_final", (0.388, 0.493, 0.40), hi_pct={"568": 99.95},
                     patch_hi_pct=99.8)
    ws = dict(next(r for r in load("final_summary.json")["runs"] if r["tag"] == WS_TAG),
              area_mm2=1272.45)
    slide, section, patch = s["slide"], s["section"], s["patch"]
    sr0, sc0, size, H, W = s["sect"]
    x0, y0, w = 96, DY + 4, 84
    h = w * slide.shape[0] / slide.shape[1]
    f.image(x0, y0, w, h, slide)
    k = w / W
    f.rect(x0 + sc0 * k, y0 + sr0 * k, size * k, size * k, stroke=YELLOW, width=0.35)
    f.scalebar(x0 + w - 2, y0 + h - 2.2, 5000 / m["um_per_px"] * k, "5 mm")
    f.text(x0, y0 + h + 3.2, f"a whole slide, 12 mouse brain sections, 3 channels: {ws['fields']} fields, "
           f"{ws['area_mm2']:,.0f} mm², {m['objective']}", 5.2, "#444444")
    f.text(x0, y0 + h + 5.6, f"scanned in {ws['scan_s'] // 60} min {ws['scan_s'] % 60} s; stitched files "
           f"on disk {ws['finish_s']} s later", 5.2, "#444444")
    # the boxed section: merged, then each channel in its display colour
    ys = y0 + h + 8.5
    gap = 1.2
    sh = (w - 3 * gap) / 4
    panels = [(section, "merged")] + [(s[f"ch{c}"], f"{c} nm") for c in ("385", "473", "568")]
    for i, (img, name) in enumerate(panels):
        px = x0 + i * (sh + gap)
        f.image(px, ys, sh, sh, img)
        f.text(px + 1.0, ys + 2.2, name, 5.0, "#ffffff", bold=True)
    f.scalebar(x0 + 4 * sh + 3 * gap - 1.5, ys + sh - 1.8, 2000 / m["um_per_px"] * sh / size, "2 mm")
    pr0, pc0, ph, pw = s["pat"]
    k2 = sh / size
    bx, by = x0 + (pc0 - sc0) * k2, ys + (pr0 - sr0) * k2
    f.rect(bx, by, pw * k2, ph * k2, stroke=YELLOW, width=0.35)
    # the patch, every pixel as saved: merged and each channel, in one row like the section
    yp = ys + sh + 2.2
    pw_mm = sh
    ph_mm = pw_mm * ph / pw
    cells = [(patch, "merged")] + [(s[f"patch_ch{c}"], f"{c} nm") for c in ("385", "473", "568")]
    for i, (img, name) in enumerate(cells):
        px, py = x0 + i * (sh + gap), yp
        f.image(px, py, pw_mm, ph_mm, img)
        f.rect(px, py, pw_mm, ph_mm, stroke=YELLOW, width=0.3)
        f.text(px + 1.0, py + 2.2, name, 5.0, "#ffffff", bold=True)
    f.scalebar(x0 + 4 * sh + 3 * gap - 3.2, yp + ph_mm - 1.8, 200 / m["um_per_px"] * pw_mm / pw, "200 µm")
    f.text(x0, yp + ph_mm + 3, "the boxed patch at full resolution, as saved (1.69 µm per pixel)",
           5.0, "#444444")

    # ---- c: where a field's time goes, every whole-slide scan
    f.label(0, DY, "c")
    # the final code's ten whole-slide scans (experiments/final_batch.sh; analysis/speed_ab_summary.py fin)
    sp = load("final_summary.json")
    new = [r for r in sp["runs"] if r["arm"] == "new"]
    cats = [("focus", BLUE), ("capture", GREEN), ("move", ORANGE), ("laser", VERMILLION),
            ("other", GREY), ("all", DARK)]
    ax = f.axes(24, DY + 3, 62, 22, (0, len(cats)), (0, 0.8), yticks=[0, 0.2, 0.4, 0.6, 0.8],
                xticks=[i + 0.5 for i in range(len(cats))], xticklabels=[c for c, _ in cats],
                ylabel="seconds per field", size=5.3)
    for i, (c, col) in enumerate(cats):
        vals = [r["phases"]["wall" if c == "all" else c] for r in new]
        boxplot(f, ax, i + 0.5, vals, col, width=5.2, r=0.45, seed=i)
    f.lines(24, DY + 30.4, [f"mean time per field in each of {len(new)} whole-slide scans (168 fields",
                            "each); grab and lamp switching overlap the capture; other: the rest",
                            "of the wall clock; all: the whole field"], 5.0, "#555555")

    # ---- d: time to stitched files against the area scanned, up to the slide's scannable area
    f.label(0, DY + 38, "d")
    series = load("speed_series_summary.json")
    pts = [(r["area_mm2"], r["total_s"], r["fields"]) for r in series["runs"]]
    a_arr = np.array([p[0] for p in pts]); t_arr = np.array([p[1] for p in pts])
    slope, icpt = np.polyfit(a_arr, t_arr, 1)
    mm2_per_field = 1272.45 / 168                       # the 4x grid at 5% minimum overlap
    # The slide's scannable area: its edges found by the survey, the label excluded
    # (stage X 3.8-29.3 mm, Y 25.1-75.0 mm: 25.5 x 49.9 mm), which the whole-slide scans cover.
    slide_mm2 = 1272.45
    ax = f.axes(24, DY + 43, 62, 17, (0, 1400), (0, 120), xticks=[0, 400, 800, 1200],
                yticks=[0, 40, 80, 120], xlabel="area scanned at 4× (mm², 3 channels)",
                ylabel="Start to stitched files (s)", size=5.5)
    # the number of fields along the top
    for nf in (0, 50, 100, 150):
        X = ax.X(nf * mm2_per_field)
        f.line(X, ax.y, X, ax.y - 0.9, DARK, 0.3)
        f.text(X, ax.y - 1.4, str(nf), 5.0, DARK, align="center", valign="bottom")
    f.line(ax.x, ax.y, ax.x + ax.w, ax.y, DARK, 0.3)
    f.line(ax.x + ax.w, ax.y, ax.x + ax.w, ax.y + ax.h, DARK, 0.3)
    f.text(ax.x + ax.w / 2, ax.y - 3.9, "fields at 4×", 5.0, "#444444", align="center", valign="bottom")
    ax.vline(slide_mm2, GREEN, 0.45)
    ax.plot([0, slide_mm2], [icpt, icpt + slope * slide_mm2], GREY, 0.4)
    for a, t, _n in pts:
        ax.scatter([a], [t], BLUE, r=0.55, alpha=0.85)
    f.text(ax.X(40), ax.Y(112), f"{icpt:.1f} s + {slope:.3f} s per mm² ({slope * mm2_per_field:.2f} s per field)",
           5.0, "#444444", valign="middle")
    f.text(ax.X(40), ax.Y(97), f"{len(pts)} scans at 4×, 9 mm² to the whole slide", 5.0, "#444444", valign="middle")
    # 10x and 20x series: to be acquired (draft 5 placeholders)
    for j, lab in enumerate(("10×", "20×")):
        cx_, cy_ = ax.X(40) + 1.0 + j * 15, ax.Y(82)
        f.p.save()
        from PySide6.QtCore import QPointF, Qt
        f.p.setPen(f.pen("#9a9a9a", 0.3, (2, 1.5)))
        f.p.setBrush(Qt.NoBrush)
        f.p.drawEllipse(QPointF(cx_, cy_), 0.8, 0.8)
        f.p.restore()
        f.text(cx_ + 1.6, cy_, lab, 5.0, "#7f7f7f", valign="middle")
    f.text(ax.X(40), ax.Y(70), "⟦to be acquired⟧", 5.0, "#7f7f7f", valign="middle")
    f.text(ax.X(slide_mm2) - 1.0, ax.Y(42), "whole slide", 5.0, GREEN, bold=True, align="right", valign="middle")
    f.text(ax.X(slide_mm2) - 1.0, ax.Y(28), f"{slide_mm2:,.0f} mm² (25.5 × 49.9 mm,", 5.0, GREEN,
           align="right", valign="middle")
    f.text(ax.X(slide_mm2) - 1.0, ax.Y(15), "label excluded; 168 fields)", 5.0, GREEN,
           align="right", valign="middle")

    # ---- e: the headline numbers, every whole-slide scan
    f.label(0, DY + 70, "e")
    panels_e = [("mm² s⁻¹ scanned", (0, 16), [0, 5, 10, 15], [r["throughput_mm2_s"] for r in new], "{:.1f}"),
                ("s, last field to files", (0, 20), [0, 5, 10, 15, 20], [r["finish_s"] for r in new], "{:.0f}"),
                ("% fields in focus", (80, 100), [80, 90, 100], [100 * r["in_dof"] for r in new], "{:.1f}")]
    for i, (ylabel, ylim, yt, vals, fmt_) in enumerate(panels_e):
        x = 10 + i * 30
        ax = f.axes(x, DY + 73, 16, 13, (0, 1), ylim, yticks=yt, ylabel=ylabel, size=5.0)
        med, q1, q3 = boxplot(f, ax, 0.5, vals, BLUE, width=7.0, r=0.5, seed=10 + i)
        lo, hi = fmt_.format(min(vals)), fmt_.format(max(vals))
        f.text(x + 8, DY + 90.6, f"median {fmt_.format(med)} " + (f"(all {lo})" if lo == hi else f"(range {lo}–{hi})"),
               5.0, DARK, align="center", bold=True)
    f.lines(10, DY + 93.6, [f"each point one whole-slide scan (n = {len(new)}); fields in focus against",
                            "a same-night z-stack ground truth"], 5.0, "#555555")


# ------------------------------------------------------------ figure 2
def fig2(f):
    # ---- a: the tiers
    f.label(0, 0, "a")
    bx = 3
    tiers = [("learn", "nothing known nearby:", "full sweep, 120 µm", "#6d6d6d"),
             ("verify", "sweep from the prediction,", "as wide as recent errors", BLUE),
             ("trust", "3 errors within 4 µm:", "no sweep; audits re-measure", GREEN)]
    for i, (t, a1, a2, col) in enumerate(tiers):
        y = 3.5 + i * 11
        f.rect(bx, y, 37, 8.2, fill="#ffffff", stroke=col, width=0.45, radius=1.2)
        f.text(bx + 2, y + 3.3, t, 6.2, col, bold=True)
        f.text(bx + 12, y + 3.3, a1, 5.0, "#444444")
        f.text(bx + 12, y + 6.2, a2, 5.0, "#444444")
        if i < 2:
            f.arrow(bx + 10, y + 8.2, bx + 10, y + 11, DARK, 0.3, 0.8)
            f.text(bx + 11, y + 10.2, ("neighbours measured", "3 errors ≤ 4 µm")[i], 5.0, "#666666")
    f.polyline([(bx + 37, 30.6), (bx + 40.5, 30.6), (bx + 40.5, 7.6), (bx + 37.6, 7.6)], VERMILLION, 0.35)
    f.arrow(bx + 39, 7.6, bx + 37.4, 7.6, VERMILLION, 0.35, 0.8)
    f.text(bx + 42.6, 19.2, "error > 4 µm, or peak", 5.0, VERMILLION, rotate=-90, align="center")
    f.text(bx + 44.6, 19.2, "at the edge: drop back", 5.0, VERMILLION, rotate=-90, align="center")

    # ---- c: focus over the example slide, and which tier set it
    f.label(108, 0, "c")
    ef = load("example_focus.json")
    rows = ef["rows"]
    slide = slide_assets()["slide"]
    x0, w = 111, 60
    h = w * slide.shape[0] / slide.shape[1]
    y0 = 3
    f.image(x0, y0, w, h, slide)
    nr = max(r["row"] for r in rows) + 1
    nc = max(r["col"] for r in rows) + 1
    cw, chh = w / nr, h / nc
    zs = np.array([r["z"] for r in rows])
    zrel = zs - np.median(zs)
    lo, hi = -40, 40
    y1 = y0 + h + 6.5
    f.text(x0, y1 - 1.3, "focus height per field (µm, from the median)", 5.2, DARK, bold=True)
    for r, zr in zip(rows, zrel):
        f.rect(x0 + r["row"] * cw, y1 + r["col"] * chh, cw, chh,
               fill=hexrgb(colormap(np.array([zr]), lo, hi)[0]), stroke="#ffffff", width=0.1)
    for i in range(40):
        v = lo + (hi - lo) * i / 39
        f.rect(x0 + w + 1.2, y1 + h - (i + 1) * h / 40, 1.6, h / 40 + 0.02,
               fill=hexrgb(colormap(np.array([v]), lo, hi)[0]))
    f.text(x0 + w + 3.2, y1 + 0.6, f"+{hi}", 5.0, DARK, valign="top")
    f.text(x0 + w + 3.2, y1 + h / 2, "0", 5.0, DARK, valign="middle")
    f.text(x0 + w + 3.2, y1 + h, f"{lo}".replace("-", "−"), 5.0, DARK)
    # The surface itself is described from the z-stack ground truth at these
    # fields (benchmark/replicate/truth_ab_385.json, Brenner best planes): the
    # heights drawn above also carry the scan's own errors - the first field
    # was seeded 60 um off - and would overstate how far the tissue departs
    # from a plane.
    gt = [g for g in json.loads((HERE / "benchmark" / "replicate" / "truth_ab_385.json").read_text())["fields"]
          if not g["edge"]["brenner"] and g["contrast"]["brenner"] >= 1.2]
    gx = np.array([g["x"] for g in gt]) / 1000
    gy = np.array([g["y"] for g in gt]) / 1000
    gz = np.array([g["best"]["brenner"] for g in gt])
    Am = np.c_[gx, gy, np.ones_like(gx)]
    coef, *_ = np.linalg.lstsq(Am, gz, rcond=None)
    res = gz - Am @ coef
    f.text(x0, y1 + h + 2.8, f"in-focus surface (ground truth): range {gz.max() - gz.min():.0f} µm, up to "
           f"{np.abs(res).max():.0f} µm off its best-fit plane", 5.0, "#444444")
    y2 = y1 + h + 8.8
    f.text(x0, y2 - 1.3, "how each field's focus was found", 5.2, DARK, bold=True)
    tier_col = {"seeded": "#444444", "learn": "#444444", "verify": BLUE, "verify+escalated": VERMILLION,
                "trust": GREEN}
    for r in rows:
        f.rect(x0 + r["row"] * cw, y2 + r["col"] * chh, cw, chh, fill=tier_col.get(r["mode"], GREY),
               stroke="#ffffff", width=0.1)
    counts = {}
    for r in rows:
        counts[r["mode"]] = counts.get(r["mode"], 0) + 1
    lx = x0
    for key, lab in (("trust", "trust"), ("verify", "verify"), ("verify+escalated", "escalated"),
                     ("seeded", "first or learned")):
        f.rect(lx, y2 + h + 1.4, 2.2, 2.0, fill=tier_col[key])
        n = counts.get(key, 0) + (counts.get("learn", 0) if key == "seeded" else 0)
        t = f"{lab} {n}"
        f.text(lx + 3, y2 + h + 3.0, t, 5.0)
        lx += 3 + f.text_width(t, 5.0) + 2.6

    # ---- b: predicting from neighbours vs from the laser
    f.label(52, 0, "b")
    lv = load("laser_vs_neighbours.json")
    ea = [abs(e) for e in lv["abs"]]
    el = [abs(e) for e in lv["lock"]]
    ax = f.axes(62, 6, 40, 34, (0.3, 150), (0, 1), xticks=[1, 3, 10, 30, 100], yticks=[0, 0.5, 1],
                xlabel="|predicted − measured focus| (µm)", ylabel="fraction of fields", xlog=True, size=5.5)
    ax.step_cdf([max(v, 0.31) for v in ea], BLUE, 0.6)
    ax.step_cdf([max(v, 0.31) for v in el], VERMILLION, 0.6)
    from scipy.stats import wilcoxon
    pval = wilcoxon(ea, el).pvalue
    tx = ax.X(11)
    f.text(tx, ax.Y(0.30), "from neighbours", 5.0, BLUE, bold=True)
    f.text(tx, ax.Y(0.30) + 2.1, f"median {st.median(ea):.1f} µm", 5.0, BLUE)
    f.text(tx, ax.Y(0.12), "laser lock + offset", 5.0, VERMILLION, bold=True)
    f.text(tx, ax.Y(0.12) + 2.1, f"median {st.median(el):.1f} µm", 5.0, VERMILLION)
    f.text(ax.X(0.36), ax.Y(0.93), f"n = {len(ea)} fields", 5.0, "#555555")
    f.text(ax.X(0.36), ax.Y(0.83), f"P = {sci(pval)}", 5.0, "#555555")

    # ---- d: short sweeps land within the depth of field
    f.label(0, 60, "d")
    fa = load("focus_accuracy.json")
    pts = []
    for t in ("f", "g"):
        pts += fa[t]["results"]["linear"]["pairs"]
    lim = 15
    ax = f.axes(12, 66, 34, 34, (-lim, lim), (-lim, lim), xticks=[-10, 0, 10], yticks=[-10, 0, 10],
                xlabel="start: offset from focus (µm)", ylabel="after the sweep (µm)", size=5.5)
    f.rect(ax.x, ax.Y(DOF_HALF_UM), ax.w, ax.Y(-DOF_HALF_UM) - ax.Y(DOF_HALF_UM), fill=GREEN, alpha=0.10)
    ax.plot([-lim, lim], [-lim, lim], GREY, 0.3, dash=(2, 1.5))

    def clip(v):
        return max(-lim + 0.4, min(lim - 0.4, v))
    mv = [(o, e) for o, e, moved in pts if moved]
    nm = [(o, e) for o, e, moved in pts if not moved]
    ax.scatter([clip(o) for o, _ in mv], [clip(e) for _, e in mv], BLUE, 0.45, 0.85)
    ax.scatter([clip(o) for o, _ in nm], [clip(e) for _, e in nm], GREY, 0.45, 0.85)
    errs = [abs(e) for _, e, _ in pts]
    inside = sum(1 for e in errs if e <= DOF_HALF_UM) / len(errs)
    f.text(ax.x + 1, ax.y + 2.6, f"median |error| {st.median(errs):.1f} µm", 5.0, DARK)
    f.text(ax.x + 1, ax.y + 4.8, f"{100 * inside:.0f}% within the depth of field", 5.0, "#2e7d5b")
    # ---- e: what sets the verify sweep's accuracy (was Supplementary Fig. 2)
    f.label(52, 60, "e")
    figS2(f, ox=52, oy=62)


# ------------------------------------------------------------ figure 3
REG_RUN = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03\fathomscan_runs\reg_1")


def registered_offsets():
    """{(row, col): (dx, dy) um, mosaic axes} from the registered run's registered_offsets.json."""
    found = sorted(REG_RUN.glob("scans/scan_*/area1/registered_offsets.json")) + \
        sorted(REG_RUN.glob("scans/scan_*/registered_offsets.json"))
    if not found:
        return {}, {}
    d = json.loads(found[0].read_text())
    out = {}
    for fid, (dx, dy) in d["offsets_um"].items():
        out[(int(fid[1:4]), int(fid[6:9]))] = (float(dx), float(dy))
    return out, d


def fig3(f):
    # ---- a: where its seams put each field. Turned a quarter clockwise like Fig. 1b, so a stage row
    # is a column here (row 0 on the left) and an offset (dx, dy) on the stage's canvas shows as (-dy, dx).
    f.label(0, 0, "a")
    offs, meta_ = registered_offsets()
    step_r, step_c, fw_, fh_ = 2.368, 3.149, 2.534, 3.460      # mm: row and column steps, the field
    x0, y0, k = 3.0, 6.0, 1.0                                    # page mm per slide mm
    mag = 1000.0                                                 # offsets drawn x1000
    rows = 1 + max((rc[0] for rc in offs), default=20)
    cols = 1 + max((rc[1] for rc in offs), default=7)
    for r in range(rows):
        for c in range(cols):
            f.rect(x0 + k * r * step_r, y0 + k * c * step_c, k * fw_, k * fh_, stroke="#c4cad3", width=0.12)
    for (r, c), (dx, dy) in offs.items():
        cx_ = x0 + k * (r * step_r + fw_ / 2)
        cy_ = y0 + k * (c * step_c + fh_ / 2)
        ex, ey = -dy * mag / 1000.0 * k, dx * mag / 1000.0 * k
        if math.hypot(ex, ey) < 0.15:
            f.circle(cx_, cy_, 0.18, fill=BLUE)
            continue
        f.arrow(cx_, cy_, cx_ + ex, cy_ + ey, BLUE, 0.28, 0.55)
    yb = y0 + k * ((cols - 1) * step_c + fh_) + 3.2
    f.arrow(x0, yb, x0 + 2.0 * mag / 1000.0 * k, yb, BLUE, 0.3, 0.6)
    f.text(x0 + 2.0 * mag / 1000.0 * k + 1.0, yb, "2 µm, drawn ×1,000", 5.0, DARK, valign="middle")
    if meta_:
        dis = meta_.get("seam_disagreement_um") or {}
        mags_ = [math.hypot(*v) for v in offs.values()]
        f.text(x0, yb + 3.6, f"{len(offs)} fields placed by {meta_.get('seams', 0)} seams: moved a median "
               f"{st.median(mags_):.1f} µm (up to {max(mags_):.1f})", 5.0, DARK, valign="middle")
        if dis.get("median") is not None:
            f.text(x0, yb + 6.4, f"the seams then agree to {dis['median']:.2f} µm (median; 90th percentile "
                   f"{dis['p90']:.2f})", 5.0, DARK, valign="middle")
    f.text(x0, 3.4, "each field's offset from the stage lattice, solved from every seam", 5.0, DARK)

    # ---- b: five ways to place the same scan's fields, scored on the same 285 seams against
    # frames taken right after it (analysis/seam_methods_same_scan.py, reg_1, 3 Oct): the objective's
    # nominal scale, the calibration stored when it was installed, the recalibrated lattice,
    # Fiji's registration of the same tiles, FathomScan placing each field by its seams.
    f.label(56, 0, "b")
    sm = load("seam_methods_same_scan.json")["methods"]
    groups = [("nominal scale", "nominal", VERMILLION), ("stored calibration", "stored", GREY),
              ("recalibrated lattice", "lattice", BLUE), ("Fiji registration", "fiji", GREEN),
              ("FathomScan, by seams", "seams", PURPLE)]
    nrow = len(groups)
    ax = f.axes(86, 4, 25, 33, (0.05, 200), (0, nrow), xticks=[0.1, 1, 10, 100],
                xticklabels=["0.1", "1", "10", "100"], yticks=[],
                xlabel="error placing neighbours (µm)", xlog=True, size=5.5)
    rng = np.random.default_rng(1)
    px = MEASURED["um_per_px"]
    ax.vline(px, GREY, 0.3)
    f.text(ax.X(px) + 0.5, ax.y + 2.0, "1 px", 5.0, "#777777")
    vx = ax.x + ax.w + 1.6                      # the medians, in a column of their own
    f.text(vx, ax.y - 0.8, "median", 5.0, "#555555")
    for i, (name, key, col) in enumerate(groups):
        d = sm[key]
        vals = d["errors_um"]
        yc = nrow - 0.5 - i
        jitter = rng.uniform(-0.28, 0.28, len(vals))
        ax.scatter([min(max(v, 0.055), 190) for v in vals], [yc + j for j in jitter], col, 0.3, 0.5)
        med = d["summary"]["median_um"]
        f.line(ax.X(med), ax.Y(yc + 0.4), ax.X(med), ax.Y(yc - 0.4), DARK, 0.55)
        f.text(85, ax.Y(yc), name, 5.5, DARK, align="right", valign="middle")
        big = med >= 10
        lab = f"{med:.0f} µm" if big else f"{med:.2f} µm"
        fmt_ = "{:.0f}" if big else "{:.2f}"
        f.text(vx, ax.Y(yc) - 1.1, lab, 5.5, DARK, bold=True, valign="middle")
        f.text(vx, ax.Y(yc) + 1.3, f"X {fmt_.format(d['summary']['median_x_um'])} · "
               f"Y {fmt_.format(d['summary']['median_y_um'])}", 5.0, "#555555", valign="middle")
    f.text(61, 2.4, f"one scan; the same {sm['seams']['summary']['n']} seams", 5.0, "#555555", valign="middle")

    # ---- c: what that looks like at a seam
    f.label(124, 0, "c")
    so = seam_overlays()
    f.image(127, 5, 25, 25, so["nominal"][3:-3, 3:-3])
    f.image(155, 5, 25, 25, so["calibrated"][3:-3, 3:-3])
    f.text(127 + 12.5, 33, "nominal geometry", 5.2, DARK, align="center")
    f.text(155 + 12.5, 33, "FathomScan", 5.2, DARK, align="center")
    f.scalebar(127 + 25 - 1.2, 5 + 25 - 1.6, 100 / MEASURED["um_per_px"] * 25 / 234, "100 µm")

    # ---- d: a stitched section with the fields outlined
    f.label(0, 46, "d")
    from PySide6.QtGui import QImage
    img = QImage(str(REPO / "docs" / "examples" / "fields.jpg"))
    f.image(3, 51, 55, 55, img)

    # ---- e: illumination correction
    f.label(62, 46, "e")
    fl = load("flats.json")
    x = 65
    for i, ch in enumerate(("385", "473", "568")):
        prof = np.load(CALDIR / f"flat_reference_4x_ch{ch}.npy").astype(float)
        prof /= prof.max()
        hh = 17 * prof.shape[0] / prof.shape[1]
        f.image(x + i * 19, 52, 17, hh, colormap(prof, 0.4, 1.0))
        f.text(x + i * 19 + 8.5, 52 + hh + 2.8, f"{ch} nm", 5.2, CH[ch], align="center", bold=True)
        f.text(x + i * 19 + 8.5, 52 + hh + 5.0, f"corners down to {100 * fl[ch]['corner_min']:.0f}%", 5.0,
               "#555555", align="center")
    for i in range(30):
        v = 0.4 + 0.6 * i / 29
        f.rect(x + 57.5, 52 + 12.4 - (i + 1) * 12.4 / 30, 1.5, 12.4 / 30 + 0.02,
               fill=hexrgb(colormap(np.array([v]), 0.4, 1.0)[0]))
    f.text(x + 59.6, 52.8, "100%", 5.0, DARK, valign="top")
    f.text(x + 59.6, 64.4, "40%", 5.0, DARK)

    # ---- f: how many fields a slide takes, by minimum overlap
    f.label(62, 75, "f")
    from fathomscan.tiling import compute_grid
    field = (3461.34, 2534.35)                      # the calibrated field, um (4x, 2x2 binned)
    areas = [((25000.0, 55000.0), "25 × 55 mm", BLUE), ((26000.0, 56000.0), "26 × 56 mm", ORANGE)]
    ov = np.arange(0.0, 0.2001, 0.0025)
    ax = f.axes(76, 80, 56, 24, (0, 20), (150, 290), xticks=[0, 5, 10, 15, 20], yticks=[150, 200, 250],
                xlabel="minimum overlap (% of the field)", ylabel="fields", size=5.5)
    for (W, H), lab, col in areas:
        n = []
        for o in ov:
            # no floor since 2026-10-03: below 5% is the user's call, down to fields that just meet
            g = compute_grid((field[0] / 2, field[1] / 2), (W - field[0] / 2, H - field[1] / 2), field,
                             float(o), True)
            n.append(len(g))
        ax.plot(100 * ov, n, col, 0.5)
        f.text(ax.X(20) + 1, ax.Y(n[-1]), lab, 5.0, col, valign="middle")
        for mark in (0.05, 0.10):
            k = int(round(mark / 0.0025))
            f.circle(ax.X(100 * mark), ax.Y(n[k]), 0.55, fill=col)
    ax.vline(10, GREY, 0.25)


# ------------------------------------------------------- supplementary
def figS1(f):
    from PySide6.QtGui import QImage
    img = QImage(str(REPO / "docs" / "shots" / "window_annotated.png"))
    w = 180
    h = w * img.height() / img.width()
    f.image(0, 0, w, h, img)


def figS2(f, ox=0.0, oy=0.0):
    fa = load("focus_accuracy.json")
    groups = [("5", "a", "5000.0"), ("10", "b", "10000.0"), ("15", "b", "15000.0"),
              ("60", "a", "60000.0"), ("held", "c", "held"), ("pulsed", "c", "pulsed"),
              ("γ 0.8", "g", "gamma"), ("linear", "g", "linear")]
    w = 74 if ox == 0 else 42
    ax = f.axes(ox + 12, oy + 6, w, 32, (-0.5, len(groups) - 0.5), (0, 12), xticks=list(range(len(groups))),
                xticklabels=[g[0] for g in groups], yticks=[0, 4, 8, 12],
                ylabel="|error| vs full sweep (µm)", size=5.0, grid=True)
    for i, (lab, t, arm) in enumerate(groups):
        r = fa[t]["results"][arm]
        errs = [abs(e) for _, e, _ in r["pairs"]]
        med, p90 = st.median(errs), sorted(errs)[int(0.9 * (len(errs) - 1))]
        f.rect(ax.X(i - 0.3), ax.Y(med), ax.X(i + 0.3) - ax.X(i - 0.3), ax.Y(0) - ax.Y(med), fill=BLUE,
               alpha=0.85)
        f.line(ax.X(i), ax.Y(med), ax.X(i), ax.Y(p90), DARK, 0.3)
        f.line(ax.X(i) - 1, ax.Y(p90), ax.X(i) + 1, ax.Y(p90), DARK, 0.3)
        f.text(ax.X(i), ax.Y(p90) - 1.2, f"{100 * r['declined']:.0f}%", 5.0, "#666666", align="center")
    for lab, i0, i1 in (("exposure (ms)", 0, 3), ("lamp", 4, 5), ("camera", 6, 7)):
        xa, xb = ax.X(i0 - 0.35), ax.X(i1 + 0.35)
        f.line(xa, oy + 43.2, xb, oy + 43.2, "#999999", 0.25)
        f.text((xa + xb) / 2, oy + 45.2, lab, 5.0, "#555555", align="center")


def figS3(f):
    fit = load("seam_geometry_fit.json")["axes"]
    ax = f.axes(14, 6, 60, 28, (0, 2), (0, 1), xticks=[0, 0.5, 1, 1.5, 2], yticks=[0, 0.5, 1],
                xlabel="per-seam residual after one scale and rotation per axis (µm)",
                ylabel="fraction of seams", size=5.2)
    ax.step_cdf(fit["X"]["resid_um"], BLUE, 0.6)
    ax.step_cdf(fit["Y"]["resid_um"], ORANGE, 0.6)
    f.text(44, 22, f"X seams (n = {fit['X']['kept']}): median {fit['X']['resid_med']:.2f} µm", 5.0, BLUE)
    f.text(44, 24.4, f"Y seams (n = {fit['Y']['kept']}): median {fit['Y']['resid_med']:.2f} µm", 5.0, ORANGE)
    f.text(14, 44, "Displacement between neighbours measured by full-resolution correlation (no", 5.0, "#555555")
    f.text(14, 46, "stage information), minus the displacement the calibrated stage model predicts.", 5.0,
           "#555555")


def figS4(f):
    ex = np.load(ASSETS / "benchmark_examples.npz")
    meta = json.loads((ASSETS / "benchmark_examples.json").read_text())
    tools = meta["tools"]
    err = {(tuple(i["field"]), i["tool"]): i["err_um"] for i in meta["items"]}
    size, gap, x0, y0 = 38, 2.0, 24, 7
    for j, name in enumerate(tools):
        f.text(x0 + j * (size + gap) + size / 2, y0 - 2.2, name, 6.0, DARK, bold=True, align="center")
    for k, rc in enumerate(meta["fields"]):
        y = y0 + k * (size + gap)
        f.text(x0 - 2, y + size / 2 - 1.4, f"row {rc[0]}, column {rc[1]}", 5.5, DARK, align="right",
               valign="middle")
        for j, name in enumerate(tools):
            x = x0 + j * (size + gap)
            img = (np.stack([ex[f"f{k}_{name}"]] * 3, -1) * 255).astype(np.uint8)
            f.image(x, y, size, size, img)
            e = err[(tuple(rc), name)]
            f.rect(x + 0.8, y + 0.8, 15.5, 4.4, fill="#000000", alpha=0.6)
            f.text(x + 1.6, y + 3.0, f"{e:+.0f} µm".replace("-", "−"), 5.5, "#ffffff" if abs(e) <= DOF_HALF_UM else "#ffb3a1",
                   bold=True, valign="middle")
            if k == len(meta["fields"]) - 1 and j == 0:
                f.scalebar(x + size - 1.5, y + size - 1.8,
                           200 / MEASURED["um_per_px"] * size / meta["crop_px"], "200 µm")
    y = y0 + len(meta["fields"]) * (size + gap) + 1.5
    for i, line in enumerate([
            "Centre 1.2 mm of three benchmark fields at 385 nm. Numbers: imaging height minus the ground-truth",
            "best plane (red: outside the ±10-µm depth of field). Each crop is shown from its own 1st to 99.5th",
            "percentile. The disk near the centre of the Micro-Manager and Zaber Launcher crops is the HL04",
            "autofocus laser, which both leave on while the camera exposes."]):
        f.text(x0, y + 2 * i, line, 5.0, "#555555")


from fig_laser import fig_laser  # noqa: E402
from fig_laser_ed import fig_laser_ed  # noqa: E402
from fig_benchmark import fig_benchmark  # noqa: E402
from fig_ed_extra import fig_seams, fig_stitched  # noqa: E402
from fig_focus_score import fig_focus_score  # noqa: E402
from fig_h2h import fig_h2h  # noqa: E402

FIGURES = {
    # Article figures (lineup of 3 October 2026: the scanner, focus, calibration and registration,
    # the head-to-head; the commercial scanner and generality follow when measured)
    "1": (fig1, 180, 184),              # FathomScan: the software, a whole slide, time against area
    "2": (fig2, 180, 110),              # focus predicted from neighbours, checked on the image
    "3": (fig3, 180, 112),              # calibrated geometry, seam registration, illumination
    "4": (fig_h2h, 180, 210),           # 3 Oct head-to-head: time, focus, seams, flatness
    # Extended Data
    "ED1": (figS1, 180, 102),           # the window during a scan
    "ED2": (fig_laser, 180, 90),        # a reflection autofocus does not follow tissue (was Fig. 2)
    "ED3": (fig_laser_ed, 180, 104),    # where the reflection-referenced lock fails, and its drift
    "ED4": (fig_seams, 180, 112),        # seams at 5% and 10% overlap
    "ED5": (fig_focus_score, 180, 124),  # how the focus score decides where a sweep lands
    "ED6": (fig_benchmark, 180, 163),   # the 30 Sep benchmark (was Fig. 5; Micro-Manager crops withdrawn)
    # ED7 (the whole slide beside Launcher, 2 Oct) is figures/ExtDataFig7.*, made from review/.
    # fig_stitched (the old ED3, stitched outputs compared) used Micro-Manager tiles taken with every
    # LED lit (a script error found on 3 Oct) and is not rendered; Fig. 4f shows the corrected run.
    # figS3 (per-seam residual CDF) repeats Fig. 3b's calibrated rows, so it is not rendered.
}


def main(which):
    for key, (draw, w, h) in FIGURES.items():
        if which and key not in which:
            continue
        stem = OUT / (f"ExtDataFig{key[2:]}" if key.startswith("ED") else f"Fig{key}")
        render(draw, w, h, stem)


if __name__ == "__main__":
    main(sys.argv[1:])
