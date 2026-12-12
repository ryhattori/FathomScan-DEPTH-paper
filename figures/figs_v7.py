"""Figures for draft 6 of the FathomScan manuscript: draft 5's (figs_v5.py, lineup of 4 October 2026,
PLAN_v5.md) with the 10x data of 6 October 2026 in place of their placeholders - Fig. 1d (10x scans on the
time-area axes), 1e (the same place at 4x and 10x), 2c (the measured 10x neighbour prediction and
semivariance), 2e (measured 10x frames per field) and 6d (focus and seams per section, 4x and 10x).
20x, the VS120 and further slides stay placeholders.

    python figs_v6.py            # every figure
    python figs_v6.py 2 4        # just these

Draft 5 reorganizes the paper around a principle (the in-focus surface sets the cost of focus) and
around the comparisons a reader makes (offline stitchers, a commercial scanner). Panels that carry over
from draft 4 are drawn by draft 4's own code (make_figures.py, fig_h2h.py, ...) into a clipped region of
the new page, their panel letters remapped (embed()). Data still to be collected - 10x and 20x, the
Olympus VS120, further slides - are drawn as placeholders (placeholder()): dashed outlines saying what
will go there, never invented numbers.

Writes figures/v5/Fig*.{pdf,png} and figures/v5/ExtDataFig*.{pdf,png}.
"""
from __future__ import annotations

import json
import math
import statistics as st
import sys
from pathlib import Path

import numpy as np
from PySide6.QtCore import QRectF, Qt

import make_figures as mf
from figlib import (BLUE, DARK, GREEN, GREY, ORANGE, PURPLE, SKY, VERMILLION, YELLOW, colormap,
                    render)

HERE = Path(__file__).resolve().parent
A = HERE / "analysis"
OUT = HERE / "figures" / "v7"
TENX = Path(r"E:\Ryoma\FathomScan-data\from_Z_FathomScan-data\obj10x_2026-10-06")
load = mf.load
hexrgb = mf.hexrgb
PH = "#9a9a9a"                       # placeholder ink
OBJ_COL = {"4x/0.20": BLUE, "10x/0.45": "#009e73", "20x/0.75": VERMILLION}
OBJ_LAB = {"4x/0.20": "4×/0.20", "10x/0.45": "10×/0.45", "20x/0.75": "20×/0.75"}


# ------------------------------------------------------------------ helpers
def embed(f, draw, src, dst, letters=None, keep_letters=True):
    """Draw `draw(f)` (a draft-4 figure function) so that its region `src` = (x, y, w, h) lands at
    `dst` = (x, y), clipped to that region. `letters` maps old panel letters to new ones (None drops
    a letter); the draft-4 function's own labels outside the region are clipped away anyway."""
    sx, sy, sw, sh = src
    dx, dy = dst
    letters = letters or {}
    old_label = f.label

    def label(x, y, s):
        if s in letters:
            if letters[s] is None:
                return
            s = letters[s]
        elif not keep_letters:
            return
        old_label(x, y, s)

    f.label = label
    p = f.p
    p.save()
    p.setClipRect(QRectF(dx, dy, sw, sh), Qt.IntersectClip)
    p.translate(dx - sx, dy - sy)
    try:
        draw(f)
    finally:
        p.restore()
        f.label = old_label


def placeholder(f, x, y, w, h, title, lines=(), size=5.0):
    """A dashed box for data still to be collected: what goes there, and from which experiment."""
    f.rect(x, y, w, h, fill="#fafafa", stroke=PH, width=0.3, dash=(4, 3))
    cy = y + h / 2 - (len(lines) * size * 0.45) / 2
    f.text(x + w / 2, cy, title, size, "#6f6f6f", bold=True, align="center", valign="middle")
    for i, s in enumerate(lines):
        f.text(x + w / 2, cy + (i + 1) * size * 0.45, s, size, "#7f7f7f", align="center", valign="middle")


def ph_marker(f, x, y, r=0.7, color=PH):
    """A hollow dashed marker: a point that will be measured."""
    f.p.save()
    f.p.setPen(f.pen(color, 0.3, (2, 1.5)))
    from PySide6.QtCore import QPointF
    from PySide6.QtCore import Qt
    f.p.setBrush(Qt.NoBrush)
    f.p.drawEllipse(QPointF(x, y), r, r)
    f.p.restore()


def colorbar(f, x, y, w, h, lo, hi, ticks, fmt="{:+.0f}", stops=None, label=None):
    for i in range(48):
        v = lo + (hi - lo) * i / 47
        rgb = colormap(np.array([v]), lo, hi, stops) if stops else colormap(np.array([v]), lo, hi)
        f.rect(x, y + h - (i + 1) * h / 48, w, h / 48 + 0.02, fill=hexrgb(rgb[0]))
    for t in ticks:
        yy = y + h - (t - lo) / (hi - lo) * h
        f.text(x + w + 0.8, yy, (fmt.format(t) if t else "0").replace("-", "−"), 5.0, DARK, valign="middle")
    if label:
        f.text(x + w + 0.8, y - 1.4, label, 5.0, DARK)


DIVERGING = ["#2166ac", "#67a9cf", "#d1e5f0", "#f7f7f7", "#fddbc7", "#ef8a62", "#b2182b"]


# ------------------------------------------------------------------ figure 2: the in-focus surface
def fig2(f):
    fs = load("focus_surface.json")
    fe = load("focus_effort.json")
    fields = fs["fields"]
    nr = max(r["row"] for r in fields) + 1
    nc = max(r["col"] for r in fields) + 1
    nr, nc = max(nr, 21), max(nc, 8)

    # ---- a: the slide and its in-focus surface (ground truth), same orientation as Fig. 1b
    f.label(0, 0, "a")
    s = mf.slide_assets(mf.WS_SCAN, "wholeslide_final", (0.388, 0.493, 0.40), hi_pct={"568": 99.95},
                        patch_hi_pct=99.8)
    slide = s["slide"]
    x0, y0, w = 3, 3, 54
    h = w * slide.shape[0] / slide.shape[1]
    f.image(x0, y0, w, h, slide)
    y1 = y0 + h + 5.5
    cw, chh = w / nr, h / nc
    f.text(x0, y1 - 1.3, "in-focus height (µm, from the median)", 5.0, DARK, bold=True)
    tissue = {(r["row"], r["col"]) for r in fields}
    for i in range(nr):
        for j in range(nc):
            if (i, j) not in tissue:
                f.rect(x0 + i * cw, y1 + j * chh, cw, chh, fill="#e9e9e9", stroke="#ffffff", width=0.1)
    for r in fields:
        f.rect(x0 + r["row"] * cw, y1 + r["col"] * chh, cw, chh,
               fill=hexrgb(colormap(np.array([r["z_um"]]), -40, 40)[0]), stroke="#ffffff", width=0.1)
    colorbar(f, x0 + w + 1.0, y1, 1.5, h, -40, 40, (-40, 0, 40))
    su = fs["surface"]
    f.lines(x0, y1 + h + 3.0, [f"{su['n_fields']} tissue fields; range {su['range_um']:.0f} µm; grey, no tissue",
                               f"three z-stack truths agree to {su['one_truth_sd_um']:.2f} µm (s.d.)"],
            5.0, "#555555")

    # ---- b: what a plane misses, and one transect
    f.label(64, 0, "b")
    bx, bw = 68, 54
    yb = y1
    f.text(bx, yb - 1.3, "departure from the best-fit plane (µm)", 5.0, DARK, bold=True)
    for i in range(nr):
        for j in range(nc):
            if (i, j) not in tissue:
                f.rect(bx + i * cw, yb + j * chh, cw, chh, fill="#e9e9e9", stroke="#ffffff", width=0.1)
    for r in fields:
        f.rect(bx + r["row"] * cw, yb + r["col"] * chh, cw, chh,
               fill=hexrgb(colormap(np.array([r["plane_res_um"]]), -20, 20, DIVERGING)[0]),
               stroke="#ffffff", width=0.1)
    colorbar(f, bx + bw + 1.0, yb, 1.5, h, -20, 20, (-20, 0, 20), stops=DIVERGING)
    f.lines(bx, yb + h + 3.0, [f"up to {su['plane_max_dev_um']:.0f} µm; {100 * su['plane_frac_beyond_10um']:.0f}% of "
                               f"fields beyond ±10 µm",
                               f"best quadric: up to {su['quadric_max_dev_um']:.0f} µm"], 5.0, "#555555")
    # the transect: the stage column with most tissue, truth against plane and neighbour prediction
    col_counts = {}
    for r in fields:
        col_counts[r["col"]] = col_counts.get(r["col"], 0) + 1
    tc = max(col_counts, key=col_counts.get)
    tr = sorted([r for r in fields if r["col"] == tc], key=lambda r: r["row"])
    ax = f.axes(bx + 4, 6, bw - 6, h - 6, (-0.5, nr - 0.5), (-45, 45), xticks=[0, 10, 20],
                xticklabels=["0", "10", "20"], yticks=[-40, 0, 40], xlabel="", ylabel="µm", size=5.0)
    xs = [r["row"] for r in tr]
    ax.plot(xs, [r["z_um"] for r in tr], DARK, 0.5)
    ax.scatter(xs, [r["z_um"] for r in tr], DARK, 0.45, 0.9)
    ax.plot(xs, [r["z_um"] - r["plane_res_um"] for r in tr], GREY, 0.4, dash=(2, 1.5))
    f.text(ax.x + 1, ax.y + 2.4, f"stage column {tc}: truth (black), plane (dashed)", 5.0, "#555555")
    f.text(ax.x + ax.w / 2, ax.y + ax.h + 4.6, "field along the column (stage row)", 5.0, DARK, align="center")

    # ---- c: how different two fields' heights are, against their distance
    f.label(128, 0, "c")
    vg = fs["variogram"]
    fit = vg["fit"]
    ax = f.axes(140, 4, 37, 44, (0.1, 50), (0.3, 40), xticks=[0.1, 1, 10], xticklabels=["0.1", "1", "10"],
                yticks=[0.5, 1, 2, 5, 10, 20], yticklabels=["0.5", "1", "2", "5", "10", "20"],
                xlabel="distance between fields (mm)", ylabel="r.m.s. height difference (µm)",
                xlog=True, ylog=True, size=5.0)
    for obj, tol in (("4x/0.20", 10.0), ("10x/0.45", 1.9), ("20x/0.75", 0.66)):
        ax.hline(tol, OBJ_COL[obj], 0.35, dash=(2, 1.5))
        f.text(ax.x + ax.w - 0.5, ax.Y(tol) - 0.7, f"±DOF {OBJ_LAB[obj]}", 5.0, OBJ_COL[obj], align="right")
    hh = np.logspace(math.log10(0.1), math.log10(30), 60)
    rms = np.sqrt(2 * (fit["c"] * hh ** fit["alpha"]))
    hh, rms = hh[rms <= 40], rms[rms <= 40]
    data_lo = min(r["lag_mm"] for r in vg["surface"])
    ax.plot([v for v in hh if v >= data_lo], [r for v, r in zip(hh, rms) if v >= data_lo], DARK, 0.45)
    ax.plot([v for v in hh if v <= data_lo], [r for v, r in zip(hh, rms) if v <= data_lo], DARK, 0.4,
            dash=(2, 1.5))
    pts = [r for r in vg["surface"] if r["lag_mm"] <= 30]
    ax.scatter([r["lag_mm"] for r in pts], [math.sqrt(2 * max(r["gamma_um2"] - fit["nugget_um2"], 0.05)) for r in pts],
               DARK, 0.5, 0.9)
    blk = load("focus_surface_blocks.json")["variogram"]
    for r in blk:
        xv, yv = r["lag_mm"], math.sqrt(2 * r["gamma_um2"])
        f.rect(ax.X(xv) - 0.45, ax.Y(yv) - 0.45, 0.9, 0.9, fill="#b0b0b0")
    for obj, sc in fs["scaling"].items():
        xv, yv = sc["field_step_mm"], sc["pred_sd_um"]
        f.circle(ax.X(xv), ax.Y(yv), 0.8, fill="#ffffff", stroke=OBJ_COL[obj], width=0.45)
    # measured at 10x (6 Oct): r.m.s. height difference between fields of three sections, and the
    # held-out neighbour prediction (s.d.) at the 10x field step
    tx = load("tenx_surface.json")
    for r in tx["pooled"]["variogram"]:
        yv = math.sqrt(2 * max(r["gamma_um2"] - tx["pooled"]["nugget_sd_um"] ** 2, 0.05))
        if 0.1 <= r["lag_mm"] <= 50 and 0.3 <= yv <= 40:
            f.circle(ax.X(r["lag_mm"]), ax.Y(yv), 0.55, fill=OBJ_COL["10x/0.45"])
    step10 = float(np.mean([s["field_step_mm"] for s in tx["sections"].values()]))
    nb10 = tx["pooled"]["neighbours"]["sd_um"]
    f.circle(ax.X(step10), ax.Y(nb10), 0.95, fill=OBJ_COL["10x/0.45"], stroke=DARK, width=0.3)
    # measured at 20x (7 Oct): fields of three sections (checkerboards) and every field of a 42-field block, whose
    # one-step neighbours give the held-out prediction
    t20 = load("twentyx_surface.json")
    for r in t20["pooled"]["variogram"]:
        yv = math.sqrt(2 * max(r["gamma_um2"] - t20["pooled"]["nugget_sd_um"] ** 2, 0.05))
        if 0.1 <= r["lag_mm"] <= 50 and 0.3 <= yv <= 40:
            f.circle(ax.X(r["lag_mm"]), ax.Y(yv), 0.55, fill=OBJ_COL["20x/0.75"])
    blk20 = t20["sections"]["9 block"]
    step20, nb20 = blk20["field_step_mm"], blk20["neighbours"]["sd_um"]
    f.circle(ax.X(step20), ax.Y(nb20), 0.95, fill=OBJ_COL["20x/0.75"], stroke=DARK, width=0.3)
    f.text(ax.X(0.12), ax.Y(30), f"log–log slope {fit['alpha'] / 2:.2f}", 5.0, DARK)
    f.lines(ax.x, ax.y + ax.h + 7.4, ["●, between fields (4×; orange, 10×; red, 20×); ■, blocks",
                                      "within fields (upper bound); dashed, extrapolated; ○,",
                                      f"predicted at one field step; ◉, measured there (10× {nb10:.1f},",
                                      f"20× {nb20:.1f} µm s.d.)"], 5.0, "#555555")

    # ---- d: accuracy against focus effort on the whole slide
    f.label(0, 72, "d")
    ax = f.axes(12, 76, 64, 36, (0, 6), (0, 100), xticks=[0, 1, 2, 3, 4, 5, 6], yticks=[0, 25, 50, 75, 100],
                xlabel="focus frames per field", ylabel="tissue fields in focus (%)", size=5.0)
    mp = fe["maps"]
    ax.plot([m["frames_per_field"] for m in mp], [100 * m["in_dof"] for m in mp], GREY, 0.45)
    for m in mp:
        ax.scatter([m["frames_per_field"]], [100 * m["in_dof"]], GREY, 0.55, 0.95)
        lab = "one height" if m["n"] == 1 else f"{m['n']}×{m['n']}"
        if m["n"] in (1, 2, 3, 4):
            f.text(ax.X(m["frames_per_field"]) + 1.0, ax.Y(100 * m["in_dof"]) + 2.0, lab, 5.0, "#777777")
        elif m["n"] in (6, 8):
            f.text(ax.X(m["frames_per_field"]), ax.Y(100 * m["in_dof"]) + 3.4, lab, 5.0, "#777777",
                   align="center")
    f.text(ax.X(2.2), ax.Y(62), "focus maps, perfect heights", 5.0, "#777777")
    f.text(ax.X(2.2), ax.Y(62) + 2.1, "at the map points (upper bound)", 5.0, "#777777")
    for mode, col, lab in (("trust (default)", BLUE, "FathomScan"),
                           ("verify every field", SKY, "verify every field"),
                           ("full sweep every field", PURPLE, "full sweep every field")):
        md = fe["modes"][mode]
        lo_, hi_ = md["in_dof_range"]
        X = ax.X(md["frames_per_field"])
        f.line(X, ax.Y(100 * lo_), X, ax.Y(100 * hi_), col, 0.45)
        f.circle(X, ax.Y(100 * md["in_dof_tissue"]), 0.8, fill=col)
    md = fe["modes"]["trust (default)"]
    f.text(ax.X(md["frames_per_field"]) - 0.2, ax.Y(100 * md["in_dof_tissue"]) - 2.0,
           f"FathomScan {100 * md['in_dof_tissue']:.0f}%", 5.0, BLUE, bold=True, align="center")
    f.text(ax.X(fe["modes"]["verify every field"]["frames_per_field"]), ax.Y(91), "verify every",
           5.0, SKY, align="center")
    f.text(ax.X(fe["modes"]["verify every field"]["frames_per_field"]), ax.Y(91) + 2.1, "field",
           5.0, SKY, align="center")
    f.text(ax.X(fe["modes"]["full sweep every field"]["frames_per_field"]), ax.Y(91), "full sweep",
           5.0, PURPLE, align="center")
    f.text(ax.X(fe["modes"]["full sweep every field"]["frames_per_field"]), ax.Y(91) + 2.1, "every field",
           5.0, PURPLE, align="center")
    f.text(ax.x, ax.y + ax.h + 7.4, f"whole slide, 4×; FathomScan {md['runs']:.0f} scans "
           f"(bar, range), others 2 each; maps from the ground truth", 5.0, "#555555")

    # ---- e: what the surface predicts at higher magnification
    f.label(92, 72, "e")
    ax = f.axes(106, 76, 44, 36, (0, 3), (1, 200), xticks=[0.5, 1.5, 2.5],
                xticklabels=["4×/0.20", "10×/0.45", "20×/0.75"], yticks=[1, 3, 10, 30, 100],
                yticklabels=["1", "3", "10", "30", "100"], ylabel="focus frames per field", ylog=True, size=5.0)
    span = 120.0
    rows = []
    blk = load("focus_surface_blocks.json")["variogram"]

    def block_rms(h):
        """r.m.s. difference between blocks within a field at distance h (interpolated, log-log)."""
        xs = np.log([r["lag_mm"] for r in blk])
        ys = np.log([math.sqrt(2 * r["gamma_um2"]) for r in blk])
        return float(np.exp(np.interp(math.log(h), xs, ys)))
    for i, (obj, sc) in enumerate(fs["scaling"].items()):
        dof = sc["dof_um"]
        exhaustive = span / (2 * dof)
        centred = max(1.0, 6 * sc["pred_sd_um"] / (2 * dof))
        upper = max(1.0, 6 * block_rms(sc["field_step_mm"]) / (2 * dof))
        rows.append((obj, exhaustive, centred))
        xc = i + 0.5
        if obj != "4x/0.20":
            f.line(ax.X(xc + 0.18), ax.Y(centred), ax.X(xc + 0.18), ax.Y(min(upper, exhaustive)),
                   OBJ_COL[obj], 0.6)
            f.rect(ax.X(xc + 0.18) - 0.45, ax.Y(min(upper, exhaustive)) - 0.45, 0.9, 0.9, fill=OBJ_COL[obj])
            f.text(ax.X(xc + 0.18) + 1.4, ax.Y(min(upper, exhaustive)), f"{min(upper, exhaustive):.0f}", 5.0,
                   OBJ_COL[obj], valign="middle")
        xc = i + 0.5
        f.circle(ax.X(xc - 0.18), ax.Y(exhaustive), 0.75, fill=GREY)
        f.circle(ax.X(xc + 0.18), ax.Y(centred), 0.75, fill=OBJ_COL[obj])
        f.text(ax.X(xc - 0.18) - 1.0, ax.Y(exhaustive), f"{exhaustive:.0f}", 5.0, GREY, align="right",
               valign="middle")
        f.text(ax.X(xc + 0.18) + (1.0 if obj == "4x/0.20" else 2.4), ax.Y(centred), f"{centred:.0f}", 5.0,
               OBJ_COL[obj], valign="middle")
    measured = fe["modes"]["trust (default)"]["frames_per_field"]
    f.text(ax.X(0.5 + 0.18) + 1.0, ax.Y(measured) + 3.6, f"measured {measured:.1f}", 5.0, BLUE)
    m10 = load("tenx_step_ab.json")["frames_per_field"]["step4"]   # 4-um verify step, sections 5 and 9
    f.circle(ax.X(1.5 + 0.42), ax.Y(m10), 0.95, fill=OBJ_COL["10x/0.45"], stroke=DARK, width=0.3)
    f.text(ax.X(1.5 + 0.42) + 1.4, ax.Y(m10), f"measured {m10:.1f}", 5.0, OBJ_COL["10x/0.45"], valign="middle")
    m20 = load("twentyx_surface.json")["pooled"]["frames_per_field_mean"]
    f.circle(ax.X(2.5 + 0.42), ax.Y(m20), 0.95, fill=OBJ_COL["20x/0.75"], stroke=DARK, width=0.3)
    f.text(ax.X(2.5 + 0.42), ax.Y(m20) + 2.6, f"measured {m20:.1f}", 5.0, OBJ_COL["20x/0.75"], align="center",
           valign="middle")
    lx = ax.x + ax.w + 1.5
    f.circle(lx + 0.8, ax.y + 2.0, 0.75, fill=GREY)
    f.lines(lx + 2.4, ax.y + 2.8, ["sweep all 120 µm in", "steps of the depth", "of field"], 5.0, "#555555")
    f.circle(lx + 0.8, ax.y + 12.0, 0.75, fill=BLUE)
    f.lines(lx + 2.4, ax.y + 12.8, ["sweep ±3 s.d. of", "the neighbour", "prediction (●, from",
                                     "fields; ■, from blocks)"], 5.0, "#555555")
    f.circle(lx + 0.8, ax.y + 24.0, 0.95, fill=OBJ_COL["10x/0.45"], stroke=DARK, width=0.3)
    f.lines(lx + 2.4, ax.y + 24.8, ["10× and 20× scans,", "measured (10×: 4-µm", "step, 2 sections;",
                                     "20×: 3 sections)"], 5.0, "#555555")
    f.text(ax.x, ax.y + ax.h + 7.4, "predicted from c: between the field-level (lower) and block-level (upper) bounds",
           5.0, "#555555")


# ------------------------------------------------------------------ figure 1: the scanner
def _stage_to_px(area):
    """(inverse affine stage um -> stitched px, um per stitched px) fitted on the tile centres."""
    import re
    tc = {}
    for line in (area / "TileConfiguration_ch385.txt").read_text().splitlines():
        m = re.match(r"(r\d+_c\d+)_ch\d+\.tif; ; \(([-\d.]+), ([-\d.]+)\)", line)
        if m:
            tc[m.group(1)] = (float(m.group(2)), float(m.group(3)))
    st = {}
    for line in open(area / "records.jsonl"):
        r = json.loads(line)
        if r["channel"] == "385":
            st[r["tile"]] = (r["actual_x_um"], r["actual_y_um"])
    th, tw = 1500, 2048                     # binned frames; stitched at the frames' own scale
    keys = sorted(set(tc) & set(st))
    P = np.array([[tc[k][0] + tw / 2, tc[k][1] + th / 2, 1.0] for k in keys])
    S = np.array([st[k] for k in keys])
    coef = np.linalg.lstsq(P, S, rcond=None)[0]
    inv = np.linalg.inv(np.vstack([coef.T, [0, 0, 1]]))
    return inv, float(np.hypot(coef[0, 0], coef[0, 1]))


def same_place_patches(sx, sy, side_um):
    """The same square of the slide, 385 nm, from the 4x whole-slide scan, the 10x scan and the 20x scan (the slide
    moved to slot 3 for 20x: its position there found by cross-correlation, analysis/twentyx_same_place.py)."""
    import tifffile
    out = {}
    sp = load("twentyx_same_place.json")
    for tag, area, (qx, qy) in (
            ("4×/0.20", mf.WS_SCAN, (sx, sy)),
            ("10×/0.45", next((TENX / "fathomscan_runs" / "s8_rep1" / "scans").glob("scan_*/area1")), (sx, sy)),
            ("20×/0.75", Path(sp["scan"].replace("D:\FathomScan-data", "E:\Ryoma\FathomScan-data")),   # data moved 3 Nov 2026
             tuple(sp["stage_um_20x"]))):
        inv, um = _stage_to_px(Path(area))
        m = tifffile.memmap(str(Path(area) / "stitched_ch385.tif"), mode="r")
        px, py, _ = inv @ np.array([qx, qy, 1.0])
        half = side_um / um / 2
        a = np.asarray(m[int(py - half):int(py + half), int(px - half):int(px + half)], np.float32)
        lo, hi = np.percentile(a[a > 0], [1, 99.7])
        g = (np.clip((a - lo) / max(hi - lo, 1), 0, 1) * 255).astype(np.uint8)
        out[tag] = (np.repeat(g[..., None], 3, -1), um)
    return out


def fig1(f):
    # a (the software), b (a whole slide), c (time per field) and d (time against area) as drawn for
    # draft 4, with today's 10x scans added to d; e, the same place at 4x and 10x (20x to be acquired).
    embed(f, mf.fig1, (0, 0, 180, 84), (0, 0))
    embed(f, mf.fig1, (0, 84, 92, 69), (0, 84))
    embed(f, mf.fig1, (92, 84, 88, 102), (92, 84))
    # d: time against area on log-log axes (9 Oct 2026). Start-up + a cost per mm2 (lines) or per field (labels),
    # fitted on relative error so that one field counts as much as the whole slide; all three objectives with the
    # final code, the lines carried on to the area of the whole slide
    DY = 84
    f.rect(0, DY + 37.0, 92, 32.0, fill="#ffffff")
    f.label(0, DY + 38, "d")

    def relfit(x, t):
        x, t = np.asarray(x, float), np.asarray(t, float)
        m = np.vstack([np.ones_like(x), x]).T / t[:, None]
        c, k = np.linalg.lstsq(m, np.ones_like(t), rcond=None)[0]
        return float(c), float(k)

    def series(doc, extra=True):
        rows = [(s_["area_mm2"], s_["fields"], t) for s_ in doc["scans"] for t in s_["seconds"]]
        if extra:
            w_ = doc["slide_9_sections"]
            rows.append((w_["area_mm2"], w_["fields"], w_["seconds"]))
        return rows

    slide_mm2 = 1272.45
    ax = f.axes(24, DY + 43, 62, 17, (0.25, 2500), (0.025, 60), xticks=[1, 10, 100, 1000], xlog=True,
                xticklabels=["1", "10", "100", "1,000"], yticks=[0.1, 0.3, 1, 3, 10, 30], ylog=True,
                yticklabels=["0.1", "0.3", "1", "3", "10", "30"],
                xlabel="area scanned (mm², 3 channels)", ylabel="Start to stitched files (min)", size=5.5)
    ax.vline(slide_mm2, GREEN, 0.45)
    t4 = load("fourx_timing_final.json")
    tt = load("tenx_timing_final.json")
    t2 = load("twentyx_timing.json")
    c10, c20 = OBJ_COL["10x/0.45"], OBJ_COL["20x/0.75"]
    labels = []
    for doc, col, name, extra in ((t4, BLUE, "4×", False), (tt, c10, "10×", True), (t2, c20, "20×", True)):
        rows = series(doc, extra)
        ca, ka = relfit([r[0] for r in rows], [r[2] for r in rows])
        cf, kf = relfit([r[1] for r in rows], [r[2] for r in rows])
        xs = np.geomspace(min(r[0] for r in rows) * 0.9, slide_mm2, 200)
        ax.plot(list(xs), list((ca + ka * xs) / 60), col, 0.4)
        for a_, _n, t_ in rows:
            ax.scatter([a_], [t_ / 60], col, r=0.55, alpha=0.9)
        labels.append((name, col, cf, kf, len(rows)))
    for (name, col, cf, kf, n), y in zip(labels, (30, 17, 9.6)):
        f.text(ax.X(0.32), ax.Y(y), f"{name}: {cf:.1f} s + {kf:.2f} s/field", 5.0, col, valign="middle")
    f.text(ax.X(slide_mm2) - 1.0, ax.Y(0.04), f"whole slide ({slide_mm2:,.0f} mm²)", 5.0, GREEN,
           bold=True, align="right", valign="middle")
    # e: the same place (section 8, hippocampus) at each objective
    f.label(0, 154, "e")
    side = 300.0
    pt = same_place_patches(15900.0, 66500.0, side)
    W = 26.0
    for i, obj in enumerate(("4×/0.20", "10×/0.45", "20×/0.75")):
        img, um = pt[obj]
        x = 4 + i * (W + 3)
        f.image(x, 158, W, W, img)
        ZF, ZX, ZY, IW = 0.2, 0.17, 0.48, 11.0          # zoom: side and top-left as fractions of the square; inset mm
        n = img.shape[0]
        z = img[int(ZY * n):int((ZY + ZF) * n), int(ZX * n):int((ZX + ZF) * n), 0].astype(np.float32)
        zlo, zhi = np.percentile(z, [1, 99.7])
        zg = (np.clip((z - zlo) / max(zhi - zlo, 1), 0, 1) * 255).astype(np.uint8)
        f.rect(x + ZX * W, 158 + ZY * W, ZF * W, ZF * W, stroke=YELLOW, width=0.3)
        ix, iy = x + W - IW - 0.6, 158 + W - IW - 0.6
        f.image(ix, iy, IW, IW, np.ascontiguousarray(np.repeat(zg[..., None], 3, -1)))
        f.rect(ix, iy, IW, IW, stroke=YELLOW, width=0.4)
        f.text(x, 157.0, f"{obj}, {um:.2f} µm per px", 5.0, OBJ_COL[obj.replace("×", "x")], bold=True)
        if i == 0:
            f.scalebar(x + 1.0 + 50.0 / side * W, 158 + W - 1.4, 50.0 / side * W, "50 µm", size=5.0)
            f.scalebar(x + W - 3.0, 158 + W - 1.9, 10.0 / (0.2 * side) * 11.0, "10 µm", size=4.4)


# ------------------------------------------------------------------ figure 3: the controller
H2H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")


def tier_map(tag):
    acq = next((H2H / "fathomscan_runs" / tag / "scans").glob("scan_*/area1/acquisition.json"))
    recs = [r for r in json.loads(acq.read_text())["records"] if r["channel"] == "385"]
    return {(r["row"], r["col"]): (r.get("fine_focus_mode") or "") for r in recs}


def fig3(f):
    # ---- a: the controller (draft 4, Fig. 2a)
    embed(f, mf.fig2, (0, 0, 50, 40), (0, 0))
    # ---- b: neighbours predict focus better than the laser (draft 4, Fig. 2b)
    embed(f, mf.fig2, (52, 0, 54, 56), (52, 0))

    # ---- c: which tier set each field of the whole slide
    f.label(110, 0, "c")
    tm = tier_map("fs_1")
    nr = max(k[0] for k in tm) + 1
    nc = max(k[1] for k in tm) + 1
    x0, y0, w = 114, 4, 62
    cw = w / nr
    chh = cw * 3148.6 / 2368.3
    col = {"trust": GREEN, "verify": BLUE, "verify+escalated": VERMILLION, "learn": "#444444",
           "learn+escalated": "#444444", "empty": "#e3e3e3", "full": PURPLE}
    counts = {}
    for (r, c), m in tm.items():
        f.rect(x0 + r * cw, y0 + c * chh, cw, chh, fill=col.get(m, GREY), stroke="#ffffff", width=0.1)
        key = {"learn+escalated": "learn", "verify+escalated": "escalated"}.get(m, m)
        counts[key] = counts.get(key, 0) + 1
    h = nc * chh
    lx, ly = x0, y0 + h + 3.4
    for key, lab, cc in (("trust", "trusted", GREEN), ("verify", "verified", BLUE),
                         ("escalated", "escalated", VERMILLION), ("learn", "learned", "#444444"),
                         ("empty", "nothing to focus on", "#e3e3e3")):
        if key not in counts:
            continue
        t = f"{lab} {counts[key]}"
        if lx + 2.7 + f.text_width(t, 5.0) > x0 + w + 4:
            lx, ly = x0, ly + 3.2
        f.rect(lx, ly - 1.7, 2.0, 2.0, fill=cc)
        f.text(lx + 2.7, ly, t, 5.0)
        lx += 2.7 + f.text_width(t, 5.0) + 2.4
    fe = load("focus_effort.json")["modes"]["trust (default)"]
    f.lines(x0, ly + 4.0, [f"whole slide, 168 fields, orientation of Fig. 1b; over {fe['runs']:.0f} scans",
                           f"{100 * (1 - fe['frac_swept']):.0f}% trusted, {fe['frames_per_field']:.1f} focus "
                           f"frames per field, {100 * fe['in_dof_tissue']:.0f}% of tissue fields in focus"],
            5.0, "#555555")

    # ---- d: the replay reproduces the instrument
    f.label(0, 60, "d")
    fsr = load("focus_strategies.json")
    e3 = load("stats_e3.json")["arms"]
    rep = {r["strategy"]: r for r in fsr["frontier"]}
    rows_ = fsr["rows"]
    pairs = [("audit every 4th", rep["trust, tol 4 um, audit every 4"]["within_dof"], e3["A"]["in_dof"]),
             ("audit every", rep["trust, tol 4 um, audit every 1"]["within_dof"], e3["B"]["in_dof"]),
             ("verify all", next(r for r in rows_ if r["strategy"].startswith("verify every"))["within_dof"],
              e3["C"]["in_dof"])]
    ax = f.axes(12, 65, 30, 30, (0, 100), (0, 100), xticks=[0, 50, 100], yticks=[0, 50, 100],
                xlabel="replay, in focus (%)", ylabel="instrument, in focus (%)", size=5.0)
    ax.plot([0, 100], [0, 100], GREY, 0.3, dash=(2, 1.5))
    for i, (lab, xr, yi) in enumerate(pairs):
        ax.scatter([100 * xr], [100 * yi], (BLUE, GREEN, SKY)[i], 0.7, 0.95)
    f.text(ax.X(60), ax.Y(97), "4×: 3 settings", 5.0, BLUE, align="right", valign="middle")
    # 10x (7 Oct): replay on the saved stacks of section 8 against the instrument
    tr = load("tenx_replay.json")
    ab = load("tenx_step_ab.json")["runs"]
    hw4 = np.mean([ab["s9_step4"]["in_dof"]] * 55 + [ab["s5_step4"]["in_dof"]] * 50)
    tx = [("4× settings", tr["strategies"]["4x settings"]["in_dof"], 0.20),
          ("6-µm step", tr["validation"]["twin"]["in_dof"], tr["validation"]["hardware"]["in_dof"]),
          ("4-µm step*", load("tenx_replay_step4.json")["strategies"]["default (verify every field)"]["in_dof"], hw4)]
    for lab, xr, yi in tx:
        ax.scatter([100 * xr], [100 * yi], OBJ_COL["10x/0.45"], 0.7, 0.95)
        f.text(ax.X(100 * xr) + 1.3, ax.Y(100 * yi) + 0.2, lab, 5.0, OBJ_COL["10x/0.45"], valign="middle")
    f.lines(ax.x, ax.y + ax.h + 7.4, ["4×: 108 fields, 3 interleaved scans per", "setting; 10× (orange): 55 fields;",
                                      "*instrument on sections 5 and 9"], 5.0, "#555555")

    # ---- e: the time-accuracy frontier from the replay
    f.label(52, 60, "e")
    ax = f.axes(64, 65, 54, 34, (0, 0.3), (20, 100), xticks=[0, 0.1, 0.2, 0.3], yticks=[20, 40, 60, 80, 100],
                xlabel="focus time per field (s, modelled)", ylabel="fields in focus (%)", size=5.0)
    for r in fsr["frontier"]:
        ax.scatter([r["focus_s_per_field"]], [100 * r["within_dof"]], "#9ecae1", 0.5, 0.9)
    mp = [r for r in rows_ if r["strategy"].startswith(("focus map", "one height"))]
    mp.sort(key=lambda r: r["focus_s_per_field"])
    ax.plot([r["focus_s_per_field"] for r in mp], [100 * r["within_dof"] for r in mp], GREY, 0.45)
    for r in mp:
        ax.scatter([r["focus_s_per_field"]], [100 * r["within_dof"]], GREY, 0.55, 0.95)
    f.text(ax.X(0.012), ax.Y(26), "one height", 5.0, "#777777")
    f.text(ax.X(0.10), ax.Y(72), "focus maps 2×2–6×6", 5.0, "#777777")
    for strat, cc, lab, dx in (("trust, tol 4 um, audit every 4", BLUE, "audit every 4th", 1.2),
                               ("trust, tol 4 um, audit every 1", GREEN, "default: audit every", -1.2)):
        r = rep[strat]
        f.circle(ax.X(r["focus_s_per_field"]), ax.Y(100 * r["within_dof"]), 0.8, fill=cc)
        f.text(ax.X(r["focus_s_per_field"]) + dx, ax.Y(100 * r["within_dof"]) + (2.6 if dx > 0 else -2.0), lab,
               5.0, cc, align="left" if dx > 0 else "right")
    for strat, cc, lab in (("verify every field (twin)", SKY, "verify all"),
                           ("full sweep every field", PURPLE, "full sweep all")):
        r = next(x for x in rows_ if x["strategy"] == strat)
        f.circle(ax.X(r["focus_s_per_field"]), ax.Y(100 * r["within_dof"]), 0.8, fill=cc)
        f.text(ax.X(r["focus_s_per_field"]) - 1.0, ax.Y(100 * r["within_dof"]) + 3.2, lab, 5.0, cc, align="right")
    f.text(ax.x + ax.w, ax.y + ax.h + 7.4, "pale: trust tolerance 1–6 µm × audit every 1–4", 5.0, "#555555",
           align="right")

    # ---- f: how accurate a verify sweep is (draft 4, Fig. 2d)
    embed(f, mf.fig2, (0, 60, 50, 48), (126, 60), letters={"d": "f"})


# ------------------------------------------------------------------ figure 4: online reconstruction
def fig4(f):
    # ---- a: the seam ground truth
    f.label(0, 0, "a")
    x0, y0 = 6, 6
    fw, fh = 20, 15
    f.rect(x0, y0, fw, fh, fill="#dbe9f6", stroke=BLUE, width=0.4)
    f.rect(x0 + fw - 2.0, y0 + 0.8, fw, fh, fill="#d9f0e6", stroke=GREEN, width=0.4, alpha=0.85)
    f.rect(x0 + fw - 2.0 - fw / 2 + 1.0, y0 - 1.8, fw, fh + 4.0, stroke=VERMILLION, width=0.45, dash=(3, 2))
    f.text(x0 + 2, y0 + 3.4, "field i", 5.0, BLUE, bold=True)
    f.text(x0 + 2 * fw - 3.0, y0 + fh - 0.8, "field j", 5.0, GREEN, bold=True, align="right")
    f.text(x0 + fw - 1.0, y0 + fh + 5.2, "one frame centred on the seam", 5.0, VERMILLION, align="center")
    f.lines(2, y0 + fh + 10.0, ["Registering its two halves against the two fields",
                                "gives their true offset, from one exposure,",
                                "independent of the stage and of any registration."], 5.0, "#444444")
    f.lines(2, y0 + fh + 18.6, ["validation: Fiji's fused image against its own",
                                "layout, 0.10 µm (61 seams); control frames at",
                                "field centres (truth 0), 0.07–0.55 µm"], 5.0, "#555555")
    # ---- b: where its seams put each field (draft 4, Fig. 3a)
    embed(f, mf.fig3, (0, 0, 60, 46), (50, 0), letters={"a": "b", "b": None})
    # ---- c: one seam, nominal against FathomScan (draft 4, Fig. 3c)
    embed(f, mf.fig3, (126, 0, 54, 38), (126, 0), letters={"c": None})
    f.label(122, 0, "c")

    # ---- d: every placement of the same scan on the same 285 seams, offline stitchers included
    f.label(0, 50, "d")
    sm = load("seam_methods_same_scan.json")["methods"]
    groups = [("nominal scale", "nominal", VERMILLION), ("stored calibration", "stored", GREY),
              ("recalibrated lattice", "lattice", BLUE), ("Fiji Grid/Collection", "fiji", GREEN),
              ("BigStitcher", "bigstitcher", ORANGE), ("ASHLAR", "ashlar", SKY), ("MIST", "mist", YELLOW),
              ("FathomScan, online", "seams", PURPLE)]
    nrow = len(groups)
    ax = f.axes(32, 55, 34, 44, (0.05, 200), (0, nrow), xticks=[0.1, 1, 10, 100],
                xticklabels=["0.1", "1", "10", "100"], yticks=[],
                xlabel="error placing neighbouring fields (µm)", xlog=True, size=5.0)
    rng = np.random.default_rng(1)
    px = mf.MEASURED["um_per_px"]
    ax.vline(px, GREY, 0.3)
    f.text(ax.X(px) + 0.5, ax.y + 1.8, "1 px", 5.0, "#777777")
    vx = ax.x + ax.w + 1.6
    f.text(vx, ax.y - 0.8, "median", 5.0, "#555555")
    for i, (name, key, col) in enumerate(groups):
        yc = nrow - 0.5 - i
        f.text(31, ax.Y(yc), name, 5.0, DARK if key else "#7f7f7f", align="right", valign="middle")
        if key is None:
            f.rect(ax.x + 0.6, ax.Y(yc + 0.36), ax.w - 1.2, ax.Y(yc - 0.36) - ax.Y(yc + 0.36), fill="#fafafa",
                   stroke=PH, width=0.25, dash=(3, 2))
            f.text(ax.x + ax.w / 2, ax.Y(yc), "⟦to be run on these tiles⟧", 5.0, "#8a8a8a", align="center",
                   valign="middle")
            continue
        d = sm[key]
        vals = d["errors_um"]
        jitter = rng.uniform(-0.3, 0.3, len(vals))
        ax.scatter([min(max(v, 0.055), 190) for v in vals], [yc + j for j in jitter], col, 0.25, 0.5)
        med = d["summary"]["median_um"]
        f.line(ax.X(med), ax.Y(yc + 0.42), ax.X(med), ax.Y(yc - 0.42), DARK, 0.55)
        lab = f"{med:.0f} µm" if med >= 10 else f"{med:.2f} µm"
        f.text(vx, ax.Y(yc), lab, 5.0, DARK, bold=True, valign="middle")
    f.text(ax.x, ax.y + ax.h + 9.0, f"one whole-slide scan; the same {sm['seams']['summary']['n']} seams", 5.0,
           "#555555")

    # ---- e: accuracy against the wait for a stitched image
    f.label(84, 50, "e")
    h2h = {r["tag"]: r for r in load("headtohead_summary.json")["runs"]}
    fiji_s = h2h["launcher_noaf"]["time"]["fiji_s"]
    ax = f.axes(98, 55, 46, 38, (1, 1000), (0.1, 3), xticks=[1, 10, 100, 1000],
                xticklabels=["1", "10", "100", "1,000"], yticks=[0.1, 0.3, 1, 3],
                yticklabels=["0.1", "0.3", "1", "3"], xlabel="stitched image, s after the last field",
                ylabel="median seam error (µm)", xlog=True, ylog=True, size=5.0)
    REG1 = next((H2H / "fathomscan_runs" / "reg_1" / "scans").glob("scan_*/area1"))
    ash = json.loads((REG1 / "ashlar_positions.json").read_text())
    mist = json.loads((REG1 / "mist" / "mist_timing.json").read_text())
    bst = json.loads((REG1 / "bigstitcher" / "bigstitcher_timing.json").read_text())
    pts = [("stored calibration", 3, sm["stored"]["summary"]["median_um"], GREY, 1),
           ("recalibrated lattice", 3, sm["lattice"]["summary"]["median_um"], BLUE, 1),
           ("FathomScan, online", 5, sm["seams"]["summary"]["median_um"], PURPLE, 1),
           ("Fiji", fiji_s, sm["fiji"]["summary"]["median_um"], GREEN, -1),
           ("ASHLAR", ash["register_s"] + ash["mosaic_s"], sm["ashlar"]["summary"]["median_um"], SKY, -1),
           ("MIST", mist["three_channel_wall_s"], sm["mist"]["summary"]["median_um"], YELLOW, -1)]
    bx_ = float(bst["inside_ms"][0]) / 1000
    f.circle(ax.X(bx_), ax.Y(sm["bigstitcher"]["summary"]["median_um"]), 0.85, fill="#ffffff", stroke=ORANGE,
             width=0.45)
    f.text(ax.X(bx_) - 1.4, ax.Y(sm["bigstitcher"]["summary"]["median_um"]) + 2.6, "BigStitcher", 5.0, ORANGE,
           align="right")
    for lab, t, e, col, side in pts:
        f.circle(ax.X(t), ax.Y(e), 0.85, fill=col)
        f.text(ax.X(t) + 1.4 * side, ax.Y(e) - 1.6, lab, 5.0, "#9a8600" if col == YELLOW else col,
               align="left" if side > 0 else "right")
    f.lines(ax.x + ax.w + 2.0, ax.y + 3.0, ["whole slide, three", "channels, the same", "PC; ○ BigStitcher:",
                                            "registration only"], 5.0, "#555555")

    # ---- f: illumination profiles (draft 4, Fig. 3e)
    embed(f, mf.fig3, (62, 46, 70, 28), (0, 106), letters={"e": "f", "f": None})
    # ---- g: what each illumination correction leaves at the seams of two held-out scans: every seam
    f.label(70, 106, "g")
    bf = load("basic_flat.json")["scans"]
    cats = [("none", ["none", "(raw tiles)"]), ("specimen (2 Oct)", ["profile from", "the specimen"]),
            ("basic_flat", ["BaSiC"]), ("basic_autotuned", ["BaSiC,", "autotuned"]),
            ("basic_flat_dark", ["BaSiC +", "dark field"]), ("uniform (2 Oct)", ["uniform", "slide"]),
            ("current", ["uniform slide", "+ in focus", "(FathomScan)"])]
    YLO, YHI = -40, 60
    ax = f.axes(84, 109, 76, 32, (0, len(cats)), (YLO, YHI), xticks=[i + 0.5 for i in range(len(cats))],
                xticklabels=[""] * len(cats), yticks=[-40, -20, 0, 20, 40, 60],
                ylabel="seam step (%)", size=5.0)
    ax.hline(0, GREY, 0.3, dash=None)
    for i, (_k, lab) in enumerate(cats):
        f.lines(ax.X(i + 0.5), ax.y + ax.h + 3.2, lab, 5.0, DARK, align="center")

    def tint(hexc, k=0.55):
        c = [int(hexc[q:q + 2], 16) for q in (1, 3, 5)]
        return "#" + "".join(f"{int(v + (255 - v) * k):02x}" for v in c)
    rng = np.random.default_rng(3)
    bw = 0.22 * ax.w / len(cats)
    for i, (key, _lab) in enumerate(cats):
        for j, ch in enumerate(("385", "473", "568")):
            cols = np.concatenate([bf[t][ch][key]["col_pct"] for t in bf])
            rows = np.concatenate([bf[t][ch][key]["row_pct"] for t in bf])
            X = ax.X(i + 0.5 + (j - 1) * 0.28)
            over = 0
            for vals, colr in ((rows, tint(mf.CH[ch])), (cols, mf.CH[ch])):
                for jj, v in zip(rng.uniform(-0.42 * bw, 0.42 * bw, len(vals)), vals):
                    if v > YHI:
                        over += 1
                        f.polygon([(X + jj - 0.3, ax.Y(YHI) + 0.5), (X + jj + 0.3, ax.Y(YHI) + 0.5),
                                   (X + jj, ax.Y(YHI) - 0.1)], fill=colr)
                    else:
                        f.circle(X + jj, ax.Y(max(v, YLO)), 0.16, fill=colr)
            allv = np.concatenate([cols, rows])
            q1, med, q3 = np.percentile(allv, [25, 50, 75])
            lo = allv[allv >= q1 - 1.5 * (q3 - q1)].min()
            hi = allv[allv <= q3 + 1.5 * (q3 - q1)].max()
            top = ax.Y(min(q3, YHI))
            f.rect(X - bw / 2, top, bw, max(ax.Y(q1) - top, 0.05), stroke=DARK, width=0.3)
            if med <= YHI:
                f.line(X - bw / 2, ax.Y(med), X + bw / 2, ax.Y(med), DARK, 0.6)
            if q3 < YHI:
                f.line(X, ax.Y(q3), X, ax.Y(min(hi, YHI)), DARK, 0.3)
            f.line(X, ax.Y(q1), X, ax.Y(max(lo, YLO)), DARK, 0.3)
            if over:
                big = allv[allv > YHI]
                f.text(X, ax.Y(YHI) - 1.6, f"▲ {over} seams at {big.min():.0f}–{big.max():.0f}%", 5.0,
                       mf.CH[ch], align="center")
    lx = ax.x + ax.w + 2
    f.circle(lx + 0.6, ax.y + 2.0, 0.5, fill=DARK)
    f.text(lx + 1.6, ax.y + 2.0, "column seams", 5.0, "#555555", valign="middle")
    f.circle(lx + 0.6, ax.y + 4.6, 0.5, fill=tint(DARK))
    f.text(lx + 1.6, ax.y + 4.6, "row seams", 5.0, "#555555", valign="middle")
    f.lines(lx, ax.y + 8.6, ["blue, green, red:", "385, 473, 568 nm;", "two held-out", "scans, n = 384",
                             "per box; ▲ above", "the axis"], 5.0, "#555555")


    # ---- h: the same seam as each method places it; i: the same junction under each correction
    cz = np.load(mf.ASSETS / "fig4_crops.npz")
    cm = json.loads((mf.ASSETS / "fig4_crops.json").read_text())
    y0 = 160
    f.label(0, y0 - 3, "h")
    pr = json.loads((mf.ASSETS / "fig4_profiles.json").read_text())
    meths = [("recalibrated lattice", ["recalibrated", "lattice"]), ("Fiji", ["Fiji"]),
             ("BigStitcher", ["BigStitcher"]), ("ASHLAR", ["ASHLAR"]), ("MIST", ["MIST"]),
             ("FathomScan, online", ["FathomScan,", "online"]), ("truth", ["truth"])]
    cw, gap, x0h = 16.6, 0.9, 30.0
    ts = pr["tissue_seams"]
    MIS = 0.12                                               # shared colour scale of the misplacement maps
    for i, (name, lab) in enumerate(meths):
        x = x0h + i * (cw + gap)
        f.lines(x + cw / 2, y0 - 1.2 - 2.1 * (len(lab) - 1), lab, 5.0, DARK, align="center")
        y = y0 + 0.8
        f.image(x, y, cw, cw, cz[f"ov2|typical|{name}"])
        ym = y + cw + gap
        mm = np.clip(cz[f"mis|typical|{name}"] / MIS, -1, 1)
        f.image(x, ym, cw, cw, colormap(mm, -1, 1, DIVERGING))
        lab_ = f"r.m.s. {pr['mis_rms']['typical'][name]:.3f}"
        f.rect(x + 0.4, ym + cw - 3.1, f.text_width(lab_, 5.0) + 0.9, 2.5, fill="#ffffff", alpha=0.85)
        f.text(x + 0.8, ym + cw - 1.0, lab_, 5.0, DARK)
        if name != "truth":
            e = pr["typical"]["methods"][name]["error_um"]
            f.text(x + 0.8, y + cw - 1.0, f"{e:.2f} µm", 5.0, "#ffffff", bold=True)
            f.text(x + cw / 2, ym + cw + 2.6, f"{ts[name]['median']:.2f}", 5.0, "#444444", align="center")
            f.text(x + cw / 2, ym + cw + 4.7, f"{ts[name]['max']:.2f}", 5.0, "#444444", align="center")
    n_t = ts["Fiji"]["n"]
    f.lines(2, y0 + 0.8 + cw / 2 - 1.6, ["the two fields", "as placed"], 5.0, DARK, bold=True)
    f.lines(2, y0 + 0.8 + cw + gap + cw / 2 - 3.2, ["change caused", "by misplace-", "ment"], 5.0, DARK, bold=True)
    f.text(2, y0 + 0.8 + 2 * cw + gap + 2.6, f"median, {n_t} tissue seams", 5.0, "#444444")
    f.text(2, y0 + 0.8 + 2 * cw + gap + 4.7, "worst (µm)", 5.0, "#444444")
    f.scalebar(x0h + 7 * (cw + gap) - gap - 1.0, y0 + 0.8 + cw - 1.4, 20 / (48 * 1.69) * cw, "20 µm", size=5.0)
    cbx = x0h + 7 * (cw + gap) + 0.6
    colorbar(f, cbx, y0 + 0.8 + cw + gap, 1.3, cw, -MIS, MIS, (-0.1, 0, 0.1), fmt="{:+.1f}", stops=DIVERGING)
    cw = 2 * cw + gap + 7.0                                   # the space h takes, for the row below

    y1 = y0 + cw + 8
    f.label(0, y1 - 3, "i")
    flats = [("none", ["none (raw tiles)"]), ("profile from the specimen", ["profile from the specimen"]),
             ("BaSiC", ["BaSiC"]), ("uniform slide", ["uniform slide"]),
             ("FathomScan", ["uniform slide + in", "focus (FathomScan)"])]
    lo, hi = cm["flat_range"]
    fw, fg = 28.0, 1.0
    for i, (name, lab) in enumerate(flats):
        x = 3 + i * (fw + fg)
        im = np.clip((cz[f"flat|{name}"] - lo) / (hi - lo), 0, 1)
        f.image(x, y1, fw, fw, (np.repeat(im[..., None], 3, -1) * 255).astype(np.uint8))
        f.lines(x + fw / 2, y1 + fw + 2.6, lab, 5.0, DARK, align="center")
    f.scalebar(3 + fw - 1.0, y1 + fw - 1.6, 500 / (cm["flat_px"] * 1.69) * fw, "500 µm", size=5.0)
    f.lines(3 + 5 * (fw + fg) + 2, y1 + 3, ["568 nm, the same", "1.5 × 1.5 mm where", "four fields meet,",
                                            "hard seams (no", "blending), one", "display range;", "a held-out scan"],
            5.0, "#555555")


# ------------------------------------------------------------------ figure 5: head-to-head
def fig5(f):
    from fig_h2h import fig_h2h
    # a-d: the software supplied for the microscope, one whole slide (draft 4, Fig. 4a-d)
    embed(f, fig_h2h, (0, 0, 180, 108), (0, 0))
    # e-i: the commercial scanner, the same slides - to be acquired
    y = 112
    f.line(0, y - 1.5, 180, y - 1.5, "#cccccc", 0.3)
    f.text(0, y + 2.2, "Against a commercial whole-slide scanner (Olympus VS120), the same ⟦n⟧ slides, "
           "4×, 3 channels, 2 scans per slide per instrument", 5.5, DARK, bold=True)
    boxes = [("e", "time from loading to stitched image", ["per slide: overview, focus map,", "scan, export",
                                                           "⟦VS120 runs⟧"]),
             ("f", "tissue fields in focus", ["each instrument against", "its own z-stack truth;",
                                              "equivalence margin ±5 points ⟦⟧"]),
             ("g", "seam placement error", ["FathomScan frames straddling", "VS120 seams ⟦⟧"]),
             ("h", "image quality", ["SNR in tissue, FRC resolution,", "corner fall-off ⟦⟧"])]
    bw = 42
    for i, (lt, title, lines) in enumerate(boxes):
        x = 2 + i * (bw + 2.5)
        f.label(x - 2, y + 5, lt)
        placeholder(f, x + 1, y + 8, bw - 1, 26, title, lines)
    yi = y + 38
    f.label(0, yi, "i")
    s = mf.slide_assets(mf.WS_SCAN, "wholeslide_final", (0.388, 0.493, 0.40), hi_pct={"568": 99.95},
                        patch_hi_pct=99.8)
    f.image(4, yi + 3, 24, 24, s["section"])
    f.text(16, yi + 30.5, "FathomScan", 5.0, "#555555", align="center")
    placeholder(f, 31, yi + 3, 24, 24, "VS120", ["same section", "⟦to be acquired⟧"])
    f.label(60, yi, "j")
    placeholder(f, 64, yi + 3, 114, 24, "cost and footprint", ["hardware list prices: Nucleus + camera + PC",
                                                              "against VS120 ⟦to be filled⟧"])


# ------------------------------------------------------------------ figure 6: generality
def fig6(f):
    DETS = [("cells_defocus_spots.json", "spot detector", BLUE),
            ("cells_defocus_cp_tuned.json", "Cellpose, tuned", VERMILLION),
            ("cells_defocus_cp_default.json", "Cellpose, defaults", GREY)]
    dets = [(load(n), lab, col) for n, lab, col in DETS if (A / n).exists()]
    ce = np.load(mf.ASSETS / "cells_examples.npz")
    cej = json.loads((mf.ASSETS / "cells_examples.json").read_text())
    h2h = load("headtohead_summary.json")["tools"]

    # ---- a: one field at four distances from focus; nuclei found by two detectors
    f.label(0, 0, "a")
    lo, hi = cej["range"]
    cw, gap = 17.0, 0.8
    for r, (key, lab, col) in enumerate((("cent", "Cellpose", VERMILLION), ("spot", "spot detector", BLUE))):
        y = 4 + r * (cw + gap)
        f.text(2, y + cw / 2, lab, 5.0, col, bold=True, rotate=-90, align="center")
        for i, pl in enumerate(cej["planes"]):
            x = 5 + i * (cw + gap)
            t = pl["target_um"]
            full_ = ce[f"img|{t}"]
            S0, SN = (full_.shape[0] - 64) // 2, 64
            im = np.clip((full_[S0:S0 + SN, S0:S0 + SN] - lo) / (hi - lo), 0, 1)
            f.image(x, y, cw, cw, (np.repeat(im[..., None], 3, -1) * 255).astype(np.uint8))
            k = cw / SN
            for cy, cx in ce[f"{key}|{t}"]:
                if S0 <= cy < S0 + SN and S0 <= cx < S0 + SN:
                    f.circle(x + (cx - S0 + 0.5) * k, y + (cy - S0 + 0.5) * k, 0.5, stroke=YELLOW, width=0.16)
            if r == 1:
                f.text(x + cw / 2, y + cw + 2.6, "in focus" if abs(pl["offset_um"]) < 3 else f"{pl['offset_um']:+.0f} µm",
                       5.0, DARK, align="center")
    f.scalebar(5 + cw - 0.8, 4 + cw - 1.2, 25 / (64 * 1.69) * cw, "25 µm", size=5.0)

    # ---- b: in-focus nuclei found again, above chance, against defocus
    f.label(80, 0, "b")
    ax = f.axes(92, 4, 48, 30, (0, 52), (0, 1), xticks=[0, 10, 20, 30, 40, 50], yticks=[0, 0.5, 1],
                xlabel="distance from focus (µm)", ylabel="in-focus nuclei found (above chance)", size=5.0)
    f.rect(ax.X(0), ax.y, ax.X(10) - ax.X(0), ax.h, fill=GREEN, alpha=0.10)
    for d, lab, col in dets:
        cv = d["curve"]
        xs = [c["abs_offset_um"] for c in cv]
        ax.plot(xs, [c["recall_median"] for c in cv], col, 0.6)
    for i, (d, lab, col) in enumerate(dets):
        f.text(ax.x + ax.w + 1.5, ax.y + 2.5 + i * 2.3, lab, 5.0, col)
    for tool, lab in (("FathomScan", "FathomScan"), ("Zaber Launcher, no AF", "Launcher, 1 height"),
                      ("Zaber Launcher + AF", "Launcher + AF")):
        m = h2h[tool]["median_abs_um"]
        f.line(ax.X(m), ax.y + ax.h, ax.X(m), ax.y + ax.h - 2.0, DARK, 0.4)
        f.text(ax.X(m) + 0.4, ax.y + ax.h - 2.6, lab, 5.0, DARK, rotate=-90)
    f.lines(ax.x + ax.w + 1.5, ax.y + 11, ["ticks, median focus", "error of each route", "(Micro-Manager's,", "58 µm, off the axis)"],
            5.0, "#555555")
    f.text(ax.x, ax.y + ax.h + 8.6, "24 fields, every plane of the saved stacks; medians", 5.0, "#555555")

    # ---- c: what each route's focus errors cost, by each detector
    f.label(0, 48, "c")
    order = [("FathomScan", "FathomScan"), ("verify every field", "verify every field"),
             ("full sweep every field", "full sweep every field"), ("Launcher, one height", "Launcher, one height"),
             ("Launcher + AF", "Launcher + AF"), ("Micro-Manager + AF", "Micro-Manager + AF")]
    ax = f.axes(34, 52, 70, 28, (0, 100), (0, len(order)), xticks=[0, 25, 50, 75, 100], yticks=[],
                xlabel="expected in-focus nuclei found (%)", size=5.0)
    for i, (key, lab) in enumerate(order):
        yc = len(order) - 0.5 - i
        vals = [100 * d["tools"][key]["expected_recall"] for d, _, _ in dets]
        f.rect(ax.X(min(vals)), ax.Y(yc + 0.3), max(ax.X(max(vals)) - ax.X(min(vals)), 0.3),
               ax.Y(yc - 0.3) - ax.Y(yc + 0.3), fill=BLUE if key == "FathomScan" else "#cfcfcf", alpha=0.6)
        for (d, _, col), v in zip(dets, vals):
            f.circle(ax.X(v), ax.Y(yc), 0.6, fill=col)
        f.text(33, ax.Y(yc), lab, 5.0, DARK, align="right", valign="middle")
        f.text(ax.X(max(vals)) + 1.4, ax.Y(yc), f"{min(vals):.0f}–{max(vals):.0f}%", 5.0, DARK, valign="middle")
    f.lines(112, 56, ["each route's focus errors on the whole slide", "(every tissue field of every run) read",
                      "through each detector's curve in b; bar,", "range over the detectors"], 5.0, "#555555")

    # ---- d-g: generality, to be acquired
    specs = [("d", "focus and seams per slide and objective",
              ["≥5 slides × 2 stains × 4×, 10×, 20× ⟦E2⟧"]),
             ("e", "cell counts per section, FathomScan vs VS120",
              ["Bland–Altman; rescans as reference ⟦E1, E6⟧"]),
             ("f", "atlas registration of the same sections", ["on both instruments ⟦E6⟧"]),
             ("g", "a region at 20×", ["cells resolved ⟦E2⟧"])]
    w, hh = 42.5, 26
    for i, (lt, title, lines) in enumerate(specs):
        x = 2 + i * (w + 2.5)
        f.label(x - 2, 92, lt)
        if lt != "d":
            placeholder(f, x + 1, 95, w - 1, hh, title, lines)
            continue
        # d, measured so far: one slide, 4x (12 sections), 10x with the 4-um verify step (sections 5 and 9) and
        # 20x (sections 11 x3, 9, 5); open, fields at >=95% of their best sharpness
        ps = load("per_section.json")
        v4 = [100 * v["in_dof"] for v in ps["focus"]["FathomScan"].values()]
        abr = load("tenx_step_ab.json")["runs"]
        v10 = [100 * abr[t]["in_dof"] for t in ("s9_step4", "s5_step4")]
        s10 = [100 * abr[t]["sharp95"] for t in ("s9_step4", "s5_step4")]
        tw = load("twentyx_replicates.json")["runs"]
        v20 = [100 * r["in_dof"] for r in tw.values()]
        s20 = [100 * r["sharp95"] for r in tw.values()]
        ax = f.axes(x + 8, 97, 21, 18, (0, 5), (0, 100), xticks=[0.5, 1.5, 2.5, 3.5, 4.5],
                    xticklabels=["4×", "10×", "*", "20×", "*"], yticks=[0, 50, 100], ylabel="fields in focus (%)",
                    size=5.0)
        for j, (vals, col, opn) in enumerate(((v4, OBJ_COL["4x/0.20"], False), (v10, OBJ_COL["10x/0.45"], False),
                                              (s10, OBJ_COL["10x/0.45"], True), (v20, OBJ_COL["20x/0.75"], False),
                                              (s20, OBJ_COL["20x/0.75"], True))):
            jit = np.random.default_rng(j).uniform(-0.22, 0.22, len(vals))
            for jj, v in zip(jit, vals):
                f.circle(ax.X(j + 0.5 + jj), ax.Y(v), 0.4, fill="#ffffff" if opn else col, stroke=col, width=0.3)
            m = float(np.mean(vals))
            f.line(ax.X(j + 0.2), ax.Y(m), ax.X(j + 0.8), ax.Y(m), DARK, 0.5)
        seam4 = float(np.median([v["median_um"] for v in ps["seams"]["FathomScan, online"].values()]))
        f.lines(x + 30.5, 99, ["in DOF ±10, ±1.9,", "±0.66 µm; *, ≥95%", "of best sharpness",
                               f"seams: 4× {seam4:.2f},", "10× 0.60, 20×", "0.86 µm (1 run each)",
                               "⟦more slides and", "stains: E2⟧"], 4.4, "#555555")
        f.text(x + 1, 94.2, "focus and seams per section, one slide", 5.0, DARK, bold=True)


# ------------------------------------------------------------------ extended data
def ed_flat(f):
    from fig_h2h import fig_h2h
    # draft 4, Fig. 4e,f: what each route leaves across a field, and the same place in each image
    embed(f, fig_h2h, (0, 108, 180, 102), (0, 0), letters={"e": "a", "f": "b"})


# ------------------------------------------------------------------ Extended Data: ablation and sections
def ed_ablation_sections(f):
    ab = load("focus_ablation.json")["rows"]
    ps = load("per_section.json")
    secj = load("sections.json")

    # ---- a: the controller with one part taken away at a time (replay, 108 fields)
    f.label(0, 0, "a")
    names = [r["ablation"] for r in ab]
    n = len(names)
    ax = f.axes(34, 5, 40, 4.6 * n, (50, 100), (0, n), xticks=[50, 75, 100], yticks=[], xlabel="fields in focus (%)",
                size=5.0)
    ax2 = f.axes(84, 5, 30, 4.6 * n, (0, 0.3), (0, n), xticks=[0, 0.1, 0.2, 0.3], yticks=[],
                 xlabel="focus time per field (s)", size=5.0)
    for i, r in enumerate(ab):
        yc = n - 0.5 - i
        col = BLUE if i == 0 else (VERMILLION if r["within_dof"] < ab[0]["within_dof"] - 0.02 else GREY)
        f.text(33, ax.Y(yc), r["ablation"], 5.0, DARK, align="right", valign="middle")
        lo, hi = r["within_dof_ci"]
        f.line(ax.X(100 * lo), ax.Y(yc), ax.X(100 * hi), ax.Y(yc), col, 0.45)
        f.circle(ax.X(100 * r["within_dof"]), ax.Y(yc), 0.75, fill=col)
        f.rect(ax2.x, ax2.Y(yc + 0.3), ax2.X(r["focus_s_per_field"]) - ax2.x, ax2.Y(yc - 0.3) - ax2.Y(yc + 0.3),
               fill=col, alpha=0.8)
        if "vs_full" in r:
            v = r["vs_full"]
            parts = ([f"−{v['lost']}"] if v["lost"] else []) + ([f"+{v['gained']}"] if v["gained"] else [])
            txt = "no change" if not parts else f"{' / '.join(parts)} field{'s' if v['lost'] + v['gained'] > 1 else ''}, P = {v['mcnemar_p']:.1g}"
            f.text(ax2.x + ax2.w + 2, ax.Y(yc), txt, 5.0, "#555555", valign="middle")
    f.lines(34, ax.y + ax.h + 8.4, ["replay on the saved stacks of 108 fields, current code (audit after every trusted",
                                    "field); bars, 95% CI; changes are fields gained or lost against the full",
                                    "controller (exact McNemar test). No plane, escalation or clamp: never triggered here"],
            5.0, "#555555")

    # ---- b: the twelve sections
    f.label(0, 56, "b")
    s = mf.slide_assets(mf.WS_SCAN, "wholeslide_final", (0.388, 0.493, 0.40), hi_pct={"568": 99.95},
                        patch_hi_pct=99.8)
    slide = s["slide"]
    x0, y0, w = 3, 60, 54
    h = w * slide.shape[0] / slide.shape[1]
    f.image(x0, y0, w, h, slide)
    for i, (cy, cx) in enumerate(secj["section_centres_frac"], 1):
        f.text(x0 + cx * w, y0 + cy * h, str(i), 6.0, "#ffffff", bold=True, align="center", valign="middle")
    f.text(x0, y0 + h + 3.0, f"12 sections, {sum(secj['fields_per_section'].values())} fields assigned "
           f"(7–9 per section)", 5.0, "#555555")

    # ---- c: focus per section, every tool
    f.label(62, 56, "c")
    tools = [("FathomScan", "FathomScan", BLUE), ("verify every field", "verify all", SKY),
             ("full sweep every field", "full sweep all", PURPLE), ("Launcher, one height", "Launcher, 1 height", GREY),
             ("Launcher + AF", "Launcher + AF", GREY), ("Micro-Manager + AF", "Micro-Manager + AF", GREY)]
    ax = f.axes(72, 60, 50, 34, (0, len(tools)), (0, 100), xticks=[i + 0.5 for i in range(len(tools))],
                xticklabels=[""] * len(tools), yticks=[0, 25, 50, 75, 100], ylabel="tissue fields in focus (%)",
                size=5.0)
    for i, (key, lab, col) in enumerate(tools):
        vals = [100 * v["in_dof"] for v in ps["focus"][key].values()]
        jit = np.random.default_rng(i).uniform(-0.25, 0.25, len(vals))
        for j, v in zip(jit, vals):
            f.circle(ax.X(i + 0.5 + j), ax.Y(v), 0.45, fill=col)
        m = float(np.mean(vals))
        f.line(ax.X(i + 0.2), ax.Y(m), ax.X(i + 0.8), ax.Y(m), DARK, 0.6)
        f.text(ax.X(i + 0.5), ax.y + ax.h + 1.4, lab, 5.0, DARK, align="right", valign="middle", rotate=-45)

    # ---- d: seam error per section, every method
    f.label(126, 56, "d")
    meths = [("FathomScan, online", PURPLE), ("Fiji", GREEN), ("BigStitcher", ORANGE), ("ASHLAR", SKY),
             ("MIST", YELLOW), ("recalibrated lattice", BLUE)]
    ax = f.axes(136, 60, 40, 34, (0, len(meths)), (0, 1.4), xticks=[i + 0.5 for i in range(len(meths))],
                xticklabels=[""] * len(meths), yticks=[0, 0.5, 1.0], ylabel="median seam error (µm)", size=5.0)
    secs = sorted(ps["seams"]["FathomScan, online"], key=int)
    for s_ in secs:
        ys = [ps["seams"][m][s_]["median_um"] for m, _ in meths if s_ in ps["seams"][m]]
        if len(ys) == len(meths):
            ax.plot([i + 0.5 for i in range(len(meths))], ys, "#d0d0d0", 0.25)
    for i, (m, col) in enumerate(meths):
        vals = [v["median_um"] for v in ps["seams"][m].values()]
        for v in vals:
            f.circle(ax.X(i + 0.5), ax.Y(v), 0.45, fill=col)
        f.text(ax.X(i + 0.5), ax.y + ax.h + 1.4, m.replace(", online", "").replace("recalibrated ", ""), 5.0, DARK,
               align="right", valign="middle", rotate=-45)
    t = ps["tests"]
    f.lines(126, ax.y + ax.h + 17, ["FathomScan lower in 12/12 sections against", "every method but ASHLAR (11/12);",
                                    "Wilcoxon over sections, P ≤ 0.001"], 5.0, "#555555")


# ------------------------------------------------------------------ lineup
FIGURES = {
    "1": (fig1, 180, 188),
    "2": (fig2, 180, 122),
    "3": (fig3, 180, 110),
    "4": (fig4, 180, 244),
    "5": (fig5, 180, 184),
    "6": (fig6, 180, 124),
    "ED8": (ed_flat, 180, 102),
    "ED9": (ed_ablation_sections, 180, 118),
}


def main(which):
    OUT.mkdir(parents=True, exist_ok=True)
    for key, (draw, w, h) in FIGURES.items():
        if which and key not in which:
            continue
        stem = OUT / (f"ExtDataFig{key[2:]}" if key.startswith("ED") else f"Fig{key}")
        render(draw, w, h, stem)
        print("wrote", stem)


if __name__ == "__main__":
    main(sys.argv[1:])
