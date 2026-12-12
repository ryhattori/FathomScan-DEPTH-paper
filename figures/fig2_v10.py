"""Fig. 2 of draft 10 (13 Nov 2026): the figure the legend describes, drawn for the first time as one figure (drafts
7-9 showed draft 7's Fig. 2 under it). a, the slide and its in-focus height; b, r.m.s. height difference against distance
with each objective's depth of field and the neighbour prediction's error; c, the controller; d, replay against
instrument; e, the time-accuracy frontier from the replay; f, fields in focus per section at 4x, 10x and 20x.
Data and drawing as figs_v7.fig2 / fig3 / fig6d; no notes inside the figure (they are in the legend)."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

import figs_v7 as v7
from figlib import BLUE, DARK, GREEN, GREY, SKY, colormap

mf, load = v7.mf, v7.load
OBJ_COL, OBJ_LAB = v7.OBJ_COL, v7.OBJ_LAB
LEARN, VERIFY, TRUST = "#333333", BLUE, "#9ecae1"


def surface(f, x0, y0):
    fs = load("focus_surface.json")
    fields = fs["fields"]
    nr = max(max(r["row"] for r in fields) + 1, 21)
    nc = max(max(r["col"] for r in fields) + 1, 8)
    s = mf.slide_assets(mf.WS_SCAN, "wholeslide_final", (0.388, 0.493, 0.40), hi_pct={"568": 99.95}, patch_hi_pct=99.8)
    slide = s["slide"]
    w = 55.0
    h = w * slide.shape[0] / slide.shape[1]
    f.text(x0, y0 - 1.4, "Slide", 6.0, DARK)
    f.image(x0, y0, w, h, slide)
    x1 = x0 + w + 5
    f.text(x1, y0 - 1.4, "In-focus height (µm)", 6.0, DARK)
    cw, chh = w / nr, h / nc
    tissue = {(r["row"], r["col"]) for r in fields}
    for i in range(nr):
        for j in range(nc):
            if (i, j) not in tissue:
                f.rect(x1 + i * cw, y0 + j * chh, cw, chh, fill="#e9e9e9", stroke="#ffffff", width=0.1)
    for r in fields:
        f.rect(x1 + r["row"] * cw, y0 + r["col"] * chh, cw, chh,
               fill=v7.hexrgb(colormap(np.array([r["z_um"]]), -40, 40)[0]), stroke="#ffffff", width=0.1)
    v7.colorbar(f, x1 + w + 1.0, y0, 1.5, h, -40, 40, (-40, 0, 40))
    return h


def variogram(f, x, y, w, h):
    fs = load("focus_surface.json")
    # 5 Dec 2026: no fitted power law or extrapolation. Black: VS120 slide B2 (the slide of v12 Fig. 5a, 10x whole slide,
    # measured heights of tissue fields), median |height difference| per distance bin with a 10th-90th percentile band;
    # grey: medians of B1, B3, B4 and draft 11's 4x slide (analysis/focus_variogram_slides.py)
    vs = json.loads((Path(__file__).resolve().parent / "analysis" / "focus_variogram_slides.json").read_text())["slides"]
    ax = f.axes(x, y, w, h, (0.1, 50), (0.3, 80), xticks=[0.1, 1, 10], xticklabels=["0.1", "1", "10"],
                yticks=[1, 10], yticklabels=["1", "10"], xlabel="Distance between fields (mm)",
                ylabel="Height difference between fields (µm)", xlog=True, ylog=True, size=6.0)
    for obj, tol in (("4x/0.20", 10.0), ("10x/0.45", 1.9), ("20x/0.75", 0.66)):
        ax.hline(tol, OBJ_COL[obj], 0.35, dash=(2, 1.5))
        dy = -0.9 if obj == "20x/0.75" else 2.3                # 20x above its line: the key sits below it
        f.text(ax.x + ax.w - 0.5, ax.Y(tol) + dy, OBJ_LAB[obj].split("/")[0], 5.5, OBJ_COL[obj], align="right")
    for k, v in vs.items():                                # other slides: median only
        if k == "B2":
            continue
        b = v["bins"]
        ax.plot([r["lag_mm"] for r in b], [r["median_um"] for r in b], "#b5b5b5", 0.35)
        ax.scatter([r["lag_mm"] for r in b], [r["median_um"] for r in b], "#b5b5b5", 0.35, 0.9)
    b = vs["B2"]["bins"]                                   # the slide of a: median and 10th-90th percentile band
    band = [(ax.X(r["lag_mm"]), ax.Y(r["p90_um"])) for r in b] + [(ax.X(r["lag_mm"]), ax.Y(max(r["p10_um"], 0.3)))
                                                                 for r in b[::-1]]
    f.polygon(band, fill=DARK, alpha=0.12)
    ax.plot([r["lag_mm"] for r in b], [r["median_um"] for r in b], DARK, 0.45)
    ax.scatter([r["lag_mm"] for r in b], [r["median_um"] for r in b], DARK, 0.5, 0.9)
    f.text(ax.x + 1.5, ax.y + 0.2, "Slide in a (10×)", 5.5, DARK, valign="top")
    f.text(ax.x + 1.5, ax.y + 2.65, "Four other slides", 5.5, "#9a9a9a", valign="top")
    # the neighbour prediction's error at each objective's field step, median |error| (measured at all three)
    tx, t20 = load("tenx_surface.json"), load("twentyx_surface.json")
    blk20 = t20["sections"]["9 block"]
    discs = [("4x/0.20", fs["scaling"]["4x/0.20"]["field_step_mm"], float(np.median(np.abs(fs["errors"]["neighbours"])))),
             ("10x/0.45", float(np.mean([s["field_step_mm"] for s in tx["sections"].values()])),
              tx["pooled"]["neighbours"]["median_abs_um"]),
             ("20x/0.75", blk20["field_step_mm"], blk20["neighbours"]["median_abs_um"])]
    # 9 Dec 2026: the prediction's own marker (a diamond, not a curve point), a key, the dashed
    # lines named once, and each point's outcome: a connector to its own line, filled and "within" when below it,
    # open and "outside" when above
    TOL = {"4x/0.20": 10.0, "10x/0.45": 1.9, "20x/0.75": 0.66}
    f.text(ax.x + ax.w - 0.5, ax.y + ax.h - 1.2, "Dashed: ½ depth of field", 5.5, DARK, align="right")
    r = 1.15
    for obj, xv, yv in discs:
        X, Y, Yl, col = ax.X(xv), ax.Y(yv), ax.Y(TOL[obj]), OBJ_COL[obj]
        within = yv <= TOL[obj]
        f.line(X, Y + (r if Yl > Y else -r), X, Yl, col, 0.35)
        pts = [(X, Y - r), (X + r, Y), (X, Y + r), (X - r, Y)]
        if within:
            f.polygon(pts, fill=col, stroke="#ffffff", width=0.3)
        else:
            f.polygon(pts, fill="#ffffff", stroke=col, width=0.5)
        if obj == "4x/0.20":
            f.text(X + r + 0.6, Y + 0.3, "within", 5.5, col, valign="top")
        elif obj == "10x/0.45":
            f.text(X - r - 0.6, Y, "outside", 5.5, col, align="right", valign="middle")
        else:
            f.text(X - 0.7, Y + r + 0.9, "outside", 5.5, col, align="right", valign="top")
    ky = ax.y + 5.1                                        # the key, under the two slide labels
    kx = ax.x + 1.5
    f.polygon([(kx + 0.9, ky + 0.2), (kx + 1.8, ky + 1.1), (kx + 0.9, ky + 2.0), (kx, ky + 1.1)], fill=DARK)
    f.text(kx + 2.6, ky, "Predicted from neighbors,", 5.5, DARK, valign="top")
    f.text(kx + 2.6, ky + 2.45, "at the field spacing", 5.5, DARK, valign="top")


def controller(f, x, y):
    """Learn -> verify -> trust, each with the sweep it costs; a miss sends a trusted field back to verify."""
    bw, bh, gap = 16.0, 8.0, 5.5
    tiers = [("Learn", "Full sweep", LEARN, 5), ("Verify", "Short sweep", VERIFY, 3), ("Trust", "No sweep", TRUST, 0)]
    for i, (name, sub, col, n) in enumerate(tiers):
        bx = x + i * (bw + gap)
        f.rect(bx, y, bw, bh, fill=col, radius=1.2)
        f.text(bx + bw / 2, y + bh / 2, name, 6.5, "#ffffff" if i < 2 else DARK, bold=True, align="center", valign="middle")
        f.text(bx + bw / 2, y + bh + 3.0, sub, 5.5, DARK, align="center")
        # the sweep, as focus heights tried (ticks) about the prediction (line) and the plane found (dot)
        cx, top = bx + bw / 2, y + bh + 6.0
        f.line(cx, top, cx, top + 13.0, "#bbbbbb", 0.3)
        if n == 5:
            for k in range(5):
                f.line(cx - 2.0, top + 0.8 + k * 2.85, cx + 2.0, top + 0.8 + k * 2.85, col, 0.45)
            f.circle(cx, top + 8.2, 0.7, fill=col)
        elif n == 3:
            f.line(cx - 4.0, top + 6.5, cx + 4.0, top + 6.5, "#999999", 0.3, dash=(1.5, 1.2))
            for k in range(3):
                f.line(cx - 2.0, top + 4.9 + k * 1.6, cx + 2.0, top + 4.9 + k * 1.6, col, 0.45)
            f.circle(cx, top + 7.3, 0.7, fill=col)
        else:
            f.line(cx - 4.0, top + 6.5, cx + 4.0, top + 6.5, "#999999", 0.3, dash=(1.5, 1.2))
            f.circle(cx, top + 6.5, 0.7, fill=BLUE)
        if i < 2:
            f.arrow(bx + bw + 0.6, y + bh / 2 - 1.0, bx + bw + gap - 0.6, y + bh / 2 - 1.0, DARK, 0.35, 1.1)
    f.text(x + 2 * bw + 1.5 * gap, y - 1.3, "3 hits", 5.5, DARK, align="center")
    # a miss in an audit: back to verify
    xa, xb = x + 2 * (bw + gap), x + bw + gap + bw
    f.arrow(xa - 0.6, y + bh / 2 + 1.6, xb + 0.6, y + bh / 2 + 1.6, "#d55e00", 0.35, 1.1)
    f.text(x + 2 * bw + 1.5 * gap, y + bh + 3.0, "Miss", 5.5, "#d55e00", align="center")
    f.text(x + bw / 2, y + bh + 21.6, "Focus height", 5.0, GREY, align="center")
    f.text(x + 2 * (bw + gap) + bw / 2, y + bh + 21.6, "Prediction", 5.0, GREY, align="center")
    f.text(x + bw + gap + bw / 2, y + bh + 21.6, "Prediction ± error", 5.0, GREY, align="center")


def replay(f, x, y, w, h):
    fsr = load("focus_strategies.json")
    e3 = load("stats_e3.json")["arms"]
    rep = {r["strategy"]: r for r in fsr["frontier"]}
    ax = f.axes(x, y, w, h, (0, 100), (0, 100), xticks=[0, 50, 100], yticks=[0, 50, 100], xlabel="Replay, in focus (%)",
                ylabel="Instrument, in focus (%)", size=6.0)
    ax.plot([0, 100], [0, 100], GREY, 0.3, dash=(2, 1.5))
    four = [(rep["trust, tol 4 um, audit every 4"]["within_dof"], e3["A"]["in_dof"]),
            (rep["trust, tol 4 um, audit every 1"]["within_dof"], e3["B"]["in_dof"]),
            (next(r for r in fsr["rows"] if r["strategy"].startswith("verify every"))["within_dof"], e3["C"]["in_dof"])]
    tr = load("tenx_replay.json")
    ab = load("tenx_step_ab.json")["runs"]
    hw4 = np.mean([ab["s9_step4"]["in_dof"]] * 55 + [ab["s5_step4"]["in_dof"]] * 50)
    ten = [(tr["strategies"]["4x settings"]["in_dof"], 0.20),
           (tr["validation"]["twin"]["in_dof"], tr["validation"]["hardware"]["in_dof"]),
           (load("tenx_replay_step4.json")["strategies"]["default (verify every field)"]["in_dof"], hw4)]
    for xr, yi in four:
        ax.scatter([100 * xr], [100 * yi], OBJ_COL["4x/0.20"], 0.75, 0.95)
    for xr, yi in ten:
        ax.scatter([100 * xr], [100 * yi], OBJ_COL["10x/0.45"], 0.75, 0.95)
    for k, obj in enumerate(("4x/0.20", "10x/0.45")):
        f.circle(ax.x + 2.0, ax.y + 2.0 + k * 2.8, 0.75, fill=OBJ_COL[obj])
        f.text(ax.x + 3.6, ax.y + 2.0 + k * 2.8, OBJ_LAB[obj].split("/")[0], 5.5, DARK, valign="middle")


def frontier(f, x, y, w, h):
    """Median focus error against focus time, from the replay (13 Nov 2026, user: a percentage within the depth of
    field reads as failures; the errors are small): lower left is better."""
    fsr = load("focus_strategies.json")
    rows_ = fsr["rows"]
    rep = {r["strategy"]: r for r in fsr["frontier"]}
    ax = f.axes(x, y, w, h, (0, 0.3), (0.3, 30), xticks=[0, 0.1, 0.2, 0.3], yticks=[1, 3, 10, 30],
                yticklabels=["1", "3", "10", "30"], xlabel="Focus time per field (s)", ylabel="Median focus error (µm)",
                ylog=True, size=6.0)
    ax.hline(10.0, GREY, 0.3, dash=(2, 1.5))
    f.text(ax.x + ax.w - 0.3, ax.Y(10.0) - 0.8, "Depth of field", 5.0, GREY, align="right")
    for r in fsr["frontier"]:
        ax.scatter([r["focus_s_per_field"]], [r["median_um"]], "#9ecae1", 0.5, 0.9)
    mp = sorted([r for r in rows_ if r["strategy"].startswith(("focus map", "one height"))],
                key=lambda r: r["focus_s_per_field"])
    ax.plot([r["focus_s_per_field"] for r in mp], [r["median_um"] for r in mp], GREY, 0.45)
    for r in mp:
        ax.scatter([r["focus_s_per_field"]], [r["median_um"]], GREY, 0.55, 0.95)
    f.text(ax.X(0.012), ax.Y(22), "One height", 5.5, "#777777")
    f.text(ax.X(0.10), ax.Y(6.3), "Focus maps", 5.5, "#777777")
    d = rep["trust, tol 4 um, audit every 1"]
    f.circle(ax.X(d["focus_s_per_field"]), ax.Y(d["median_um"]), 0.95, fill=BLUE, stroke="#ffffff", width=0.3)
    # 5 Dec 2026: labels moved off the points (the y axis goes down to 0.3 to make room below them)
    f.text(ax.X(d["focus_s_per_field"]), ax.Y(0.52), "FathomScan", 5.5, BLUE, bold=True, align="right", valign="middle")
    f.line(ax.X(d["focus_s_per_field"]), ax.Y(d["median_um"]) + 1.0, ax.X(d["focus_s_per_field"]), ax.Y(0.52) - 0.9, BLUE, 0.25)
    for strat, cc, lab, dy in (("verify every field (twin)", SKY, "Verify all", 2.6), ("full sweep every field", v7.PURPLE, "Full sweep", -1.6)):
        r = next(q for q in rows_ if q["strategy"] == strat)
        f.circle(ax.X(r["focus_s_per_field"]), ax.Y(r["median_um"]), 0.8, fill=cc)
        X, Y = ax.X(r["focus_s_per_field"]), ax.Y(r["median_um"])
        if lab == "Verify all":
            f.text(ax.X(0.3), ax.Y(0.38), lab, 5.5, cc, align="right", valign="middle")
            f.line(X, Y + 0.9, X, ax.Y(0.38) - 0.9, cc, 0.25)
        else:
            f.text(ax.X(0.3), ax.Y(4.2), lab, 5.5, cc, align="right", valign="middle")
            f.line(X, Y - 0.9, X, ax.Y(4.2) + 0.9, cc, 0.25)


def accuracy(f, x, y, h):
    """Focus error and sharpness retained per scan at each objective, with the final code (13 Nov 2026): the error in
    micrometres against the range of heights over which a field keeps >= 95% of its best sharpness, and the share of
    the best sharpness the images kept. 4x: five whole-slide scans; 10x and 20x: three sections, one scanned three times."""
    runs = {"4x/0.20": load("fourx_wholeslide_final.json")["runs"], "10x/0.45": load("tenx_replicates_final.json")["runs"],
            "20x/0.75": load("twentyx_replicates_final.json")["runs"]}
    labs = ["4×", "10×", "20×"]
    ax = f.axes(x, y, 13.5, h, (0, 3), (0, 9), xticks=[0.5, 1.5, 2.5], xticklabels=labs, yticks=[0, 3, 6, 9],
                ylabel="Focus error (µm)", size=6.0)
    for j, (obj, rr) in enumerate(runs.items()):
        half = float(np.median([r["plateau95_median_um"] for r in rr.values()])) / 2
        f.rect(ax.X(j + 0.12), ax.Y(half), ax.X(j + 0.88) - ax.X(j + 0.12), ax.Y(0) - ax.Y(half), fill="#e4e7ec")
        vals = [r["median_abs_um"] for r in rr.values()]
        for jj, v in zip(np.random.default_rng(j).uniform(-0.2, 0.2, len(vals)), vals):
            f.circle(ax.X(j + 0.5 + jj), ax.Y(v), 0.45, fill=OBJ_COL[obj])
    whole = load("tenx_vs120_stacks.json")["by_slide"]           # 1 Dec 2026: four whole slides at 10x (open)
    for jj, v in zip(np.random.default_rng(7).uniform(-0.2, 0.2, len(whole)), [w["median_abs_um"] for w in whole.values()]):
        f.circle(ax.X(1.5 + jj), ax.Y(v), 0.45, fill=OBJ_COL["10x/0.45"])   # filled like the rest (5 Dec)
    f.rect(ax.x + 0.6, ax.y - 3.6, 2.0, 1.6, fill="#e4e7ec")
    f.text(ax.x + 3.2, ax.y - 2.8, "≥95% sharp", 5.0, DARK, valign="middle")
    ax2 = f.axes(x + 22.5, y, 13.5, h, (0, 3), (96, 100), xticks=[0.5, 1.5, 2.5], xticklabels=labs, yticks=[96, 98, 100],
                 ylabel="Sharpness kept (%)", size=6.0)
    for j, (obj, rr) in enumerate(runs.items()):
        vals = [100 * r["sharpness_median"] for r in rr.values()]
        for jj, v in zip(np.random.default_rng(10 + j).uniform(-0.2, 0.2, len(vals)), vals):
            f.circle(ax2.X(j + 0.5 + jj), ax2.Y(v), 0.45, fill=OBJ_COL[obj])
    for jj, v in zip(np.random.default_rng(17).uniform(-0.2, 0.2, len(whole)), [100 * w["sharpness_median"] for w in whole.values()]):
        f.circle(ax2.X(1.5 + jj), ax2.Y(v), 0.45, fill=OBJ_COL["10x/0.45"])


def fig2(f):
    f.label(0, 0, "a")
    surface(f, 3, 8)
    f.label(128, 0, "b")
    variogram(f, 141, 4, 36, 34)
    y = 52
    f.line(0, y - 2.5, 180, y - 2.5, "#e3e6ea", 0.3)
    f.label(0, y, "c")
    controller(f, 2, y + 10)
    f.label(61, y, "d")
    replay(f, 71, y + 6, 22, 24)
    f.label(97, y, "e")
    frontier(f, 107, y + 6, 25, 24)
    f.label(135, y, "f")
    accuracy(f, 144, y + 6, 24)


def surface_stacked(f, x0, y0, w=40.0):
    """v12 Fig. 5a (5 Dec 2026): surface() in two rows, the slide over its in-focus height, drawn at width `w`
    with the usual type sizes (no scaling of the text)."""
    fs = load("focus_surface.json")
    fields = fs["fields"]
    nr = max(max(r["row"] for r in fields) + 1, 21)
    nc = max(max(r["col"] for r in fields) + 1, 8)
    s = mf.slide_assets(mf.WS_SCAN, "wholeslide_final", (0.388, 0.493, 0.40), hi_pct={"568": 99.95}, patch_hi_pct=99.8)
    slide = s["slide"]
    h = w * slide.shape[0] / slide.shape[1]
    f.text(x0, y0 - 1.4, "Slide", 6.0, DARK)
    f.image(x0, y0, w, h, slide)
    y1 = y0 + h + 5.0
    f.text(x0, y1 - 1.4, "In-focus height (µm)", 6.0, DARK)
    cw, chh = w / nr, h / nc
    tissue = {(r["row"], r["col"]) for r in fields}
    for i in range(nr):
        for j in range(nc):
            if (i, j) not in tissue:
                f.rect(x0 + i * cw, y1 + j * chh, cw, chh, fill="#e9e9e9", stroke="#ffffff", width=0.1)
    for r in fields:
        f.rect(x0 + r["row"] * cw, y1 + r["col"] * chh, cw, chh,
               fill=v7.hexrgb(colormap(np.array([r["z_um"]]), -40, 40)[0]), stroke="#ffffff", width=0.1)
    v7.colorbar(f, x0 + w + 1.0, y1, 1.5, h, -40, 40, (-40, 0, 40))
    return y1 + h - y0


def surface_b2(f, x0, y0, w=40.0, lim=20.0):
    """v12 Fig. 5a (5 Dec 2026): VS120 slide B2 (10x whole slide, 1 Dec) over each tissue field's measured in-focus
    height, from its median (analysis/focus_variogram_slides.json; grey: no tissue or no sweep)."""
    slide = np.load(mf.ASSETS / "b2_slide10x.npz")["slide"]
    fields = json.loads((Path(__file__).resolve().parent / "analysis" / "focus_variogram_slides.json").read_text()
                        )["slides"]["B2"]["map"]
    nr, nc = max(q["row"] for q in fields) + 1, max(q["col"] for q in fields) + 1
    h = w * slide.shape[0] / slide.shape[1]
    f.text(x0, y0 - 1.4, "Slide", 6.0, DARK)
    f.image(x0, y0, w, h, slide[::4, ::4])
    y1 = y0 + h + 5.0
    f.text(x0, y1 - 1.4, "In-focus height (µm)", 6.0, DARK)
    med = float(np.median([q["z_um"] for q in fields if q["measured"]]))
    cw, chh = w / nr, h / nc
    for q in fields:
        fill = (v7.hexrgb(colormap(np.array([q["z_um"] - med]), -lim, lim)[0]) if q["measured"] else "#e9e9e9")
        f.rect(x0 + q["row"] * cw, y1 + q["col"] * chh, cw, chh, fill=fill, stroke="#ffffff", width=0.08)
    v7.colorbar(f, x0 + w + 1.0, y1, 1.5, h, -lim, lim, (-lim, 0, lim))
    return y1 + h - y0


def hit_key(f, x, y, w=60.0):
    """v12 Fig. 5c (5 Dec 2026): what a hit is, under the tiers. Rules as in FathomScan main (adaptivefocus.AdaptiveFocus,
    acquisition.focus_profile): a hit is a verify sweep whose peak lies within the tolerance (at 4x the depth of field)
    of the prediction; 3 hits in a row -> trust; a miss -> back to verify. Trust is used at 4x only."""
    MISS = "#d55e00"
    bw, bh = 7.0, 7.0                                       # one sweep: prediction (dashed), band, peak found (dot)
    def sweep(bx, e, col):
        f.rect(bx, y + bh / 2 - 1.6, bw, 3.2, fill="#e4e7ec")
        f.line(bx, y + bh / 2, bx + bw, y + bh / 2, "#999999", 0.3, dash=(1.2, 1.0))
        f.circle(bx + bw / 2, y + bh / 2 - e, 0.65, fill=col)
    for k, e in enumerate((0.6, -0.8, 0.3)):
        sweep(x + k * (bw + 0.8), e, VERIFY)
    f.text(x + 1.5 * (bw + 0.8) - 0.4, y + bh + 1.6, "3 hits in a row: trust", 5.0, DARK, align="center")
    f.text(x + 1.5 * (bw + 0.8) - 0.4, y + bh + 4.0, "(successive fields scanned)", 4.6, GREY, align="center")
    xm = x + 3 * (bw + 0.8) + 2.5
    sweep(xm, 3.0, MISS)
    f.text(xm + bw / 2, y + bh + 1.6, "Miss: verify", 5.0, MISS, align="center")
    xl = xm + bw + 2.5
    f.text(xl, y + 0.6, "Dot: focus found", 4.6, GREY)
    f.text(xl, y + 3.2, "Dashed: prediction", 4.6, GREY)
    f.text(xl, y + 5.8, "Band: depth of field", 4.6, GREY)


def predict_key(f, x, y, w=60.0):
    """v12 Fig. 5c (5 Dec 2026): how a field's height is predicted (FathomScan main, AdaptiveFocus.predict): the
    fields measured so far; if one plane holds them all within the tolerance, its height here; otherwise the mean of
    the nearest measured fields (up to 4, within reach), closer ones weighted more; none within reach: full sweep."""
    pw = (w - 2 * 3.0) / 3
    f.text(x, y, "Prediction for the next field", 5.5, DARK, bold=True)
    y0 = y + 3.0
    # 1: the fields measured so far (top view), heights as colour; '?' the next field
    n_r, n_c, cs = 4, 5, min(pw / 5, 2.8)
    z = [[-30 + 12 * c + 4 * r for c in range(n_c)] for r in range(n_r)]
    done = {(r, c) for r in range(n_r) for c in range(n_c) if r < 2 or (r == 2 and c < 2)}
    for r in range(n_r):
        for c in range(n_c):
            fill = v7.hexrgb(colormap(np.array([z[r][c]]), -40, 40)[0]) if (r, c) in done else "#f3f4f6"
            f.rect(x + (pw - n_c * cs) / 2 + c * cs, y0 + r * cs, cs, cs, fill=fill, stroke="#ffffff", width=0.15)
    gx = x + (pw - n_c * cs) / 2
    f.rect(gx + 2 * cs, y0 + 2 * cs, cs, cs, stroke=DARK, width=0.4)
    f.text(gx + 2.5 * cs, y0 + 2.5 * cs, "?", 5.5, DARK, bold=True, align="center", valign="middle")
    f.text(x + pw / 2, y0 + n_r * cs + 2.4, "Measured so far", 5.0, DARK, align="center")
    # 2: one plane holds them (side view): measured dots on a line, the prediction where the line meets the field
    x2c = x + pw + 3.0 + pw / 2                            # panel 2 drawn at most 26 mm wide, centred
    hh = n_r * cs
    pw2 = min(pw, 26.0)
    x2 = x2c - pw2 / 2
    f.line(x2, y0 + hh, x2 + pw2, y0 + hh, "#bbbbbb", 0.3)
    f.line(x2 + 0.5, y0 + hh - 1.0, x2 + pw2 - 0.5, y0 + 1.0, "#999999", 0.35, dash=(1.5, 1.2))
    for t, e in ((0.12, 0.5), (0.3, -0.6), (0.48, 0.4), (0.62, -0.3)):
        xx = x2 + 0.5 + t * (pw2 - 1.0)
        f.circle(xx, y0 + hh - 1.0 - t * (hh - 2.0) + e, 0.6, fill=DARK)
    t = 0.86
    f.circle(x2 + 0.5 + t * (pw2 - 1.0), y0 + hh - 1.0 - t * (hh - 2.0), 0.75, fill=VERIFY)
    f.text(x2c, y0 + hh + 2.4, "Fits a plane: use it", 5.0, DARK, align="center")
    # 3: otherwise the nearest measured fields, closer ones weigh more (top view)
    x3 = x + 2 * (pw + 3.0)
    cx, cy = x3 + pw / 2, y0 + hh / 2 + 0.3
    for dx, dy, wt in ((-0.30, -0.25, 0.75), (0.22, -0.32, 0.6), (-0.42, 0.28, 0.4), (0.40, 0.30, 0.3)):
        px, py = cx + dx * min(pw, 22.0), cy + dy * hh * 1.2
        f.line(cx, cy, px, py, "#999999", wt)
        f.circle(px, py, 0.6, fill=DARK)
    f.circle(cx, cy, 0.75, fill=VERIFY)
    f.text(x3 + pw / 2, y0 + hh + 2.4, "Otherwise: nearest", 5.0, DARK, align="center")
    f.text(x3 + pw / 2, y0 + hh + 4.8, "fields, closer weigh more", 5.0, DARK, align="center")
    f.text(x + pw / 2, y0 + hh + 4.8, "None nearby: full sweep", 4.6, GREY, align="center")
    # arrows: what is measured feeds the plane; if no plane holds, the nearest fields
    gx1 = x + pw / 2 + n_c * cs / 2 + 2.0
    f.arrow(gx1, y0 + hh / 2, x2 - 2.0, y0 + hh / 2, "#999999", 0.35, 1.0)
    f.text(x + 2 * pw + 4.5 - (pw - pw2) / 4, y0 + hh / 2 - 0.2, "or", 5.0, GREY, align="center", valign="middle")
    return y0 + hh + 6.0 - y
