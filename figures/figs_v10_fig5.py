"""Draft 10 (13 Nov 2026): Figure 5 redrawn in Nature Methods style - 5-7 pt text, no sentences inside the figure,
one grid. Same data and statistics as draft 9's panels (figs_v9_ed.fig5a, figs_v9_boxes.fig5b/c,
figs_v9_slide.fig5d_bars, figs_v9_oct29.fig5e-g); only this figure is drawn here, so the shared helpers that other
figures use stay as they were."""
from __future__ import annotations

import csv

import figs_v9_boxes as B
import figs_v9_ed as E
import figs_v9_oct29 as O
import figs_v9_slide as S
from figlib import BLUE, DARK, GREY, LIGHT, VERMILLION
from schem_v9 import TURBO, cmap_img, crop_to, fit_image
from stats_marks import STATS, stacked, stars

import numpy as np

DEPTH_C, DS_C, ONE_C = B.DEPTH_C, B.DS_C, B.ONE_C
T, L, S5 = 7.0, 6.0, 5.0                 # in-panel titles, labels, smallest text (pt)
XL, XR = 0.0, 178.0                      # the page's content edges (mm)
COL2 = 60.0                              # rows 1-2: where the right-hand panels start
COL2B = 92.0                             # rows 3-4
HEIGHT = 176.0

NAMES = {"intact": ("Intact",), "midline_split": ("Hemispheres", "apart"), "four_piece": ("Four", "pieces"),
         "one_hemisphere": ("One", "hemisphere"), "fragment": ("Wedge", "missing"),
         "tears_holes": ("Tears and", "holes"), "combined": ("Apart +", "tears")}


def _key(f, x, y, color, label, size=L):
    """A colour square and its label; returns the x after it."""
    f.rect(x, y - 0.9, 1.8, 1.8, fill=color)
    f.text(x + 2.6, y, label, size, DARK, valign="middle")
    return x + 2.6 + f.text_width(label, size)


def _xnames(f, ax, i, lines):
    for j, s in enumerate(lines):
        f.text(ax.X(i), ax.y + ax.h + 1.2 + j * 2.4, s, L, DARK, align="center", valign="top")


# ---------------------------------------------------------------------------------------------------------- a
def panel_a(f, x0, y0, w=56.0):
    cw, ih, rh = w / 3, 10.5, 15.0
    names = ["Intact", "Hemispheres apart", "Four pieces", "One hemisphere", "Wedge missing", "Tears and holes",
             "Apart + tears", "Exact AP label"]
    for n, name in enumerate(names):
        cx, cy = x0 + (n % 3) * cw, y0 + (n // 3) * rh
        if n == 7:
            img, mask = E.ap_map(E.DATA / "03" / "type3_labels.npz")
            (img,) = crop_to(mask, img, pad=6)
        else:
            img = E.grey_png(E.DATA / "03" / f"type{n + 1}_image.png")
        fit_image(f, cx + 0.6, cy, cw - 1.2, ih, img)
        f.text(cx + cw / 2, cy + ih + 1.9, name, L, DARK, align="center", valign="middle")
    # the AP colour scale of the label map
    bx, by, bw, bh = x0 + 2 * cw + 2.0, y0 + 2 * rh + 4.6, cw - 4.0, 1.3
    for i in range(64):
        t = i / 63
        rgb = cmap_img(np.array([[E.AP_LO + t * (E.AP_HI - E.AP_LO)]]), np.array([[True]]), E.AP_LO, E.AP_HI,
                       TURBO)[0, 0]
        f.rect(bx + i * bw / 64, by, bw / 64 + 0.02, bh, fill="#%02x%02x%02x" % tuple(int(c) for c in rgb))
    f.text(bx, by + bh + 0.6, "0", L, DARK, align="center", valign="top")
    f.text(bx + bw, by + bh + 0.6, "13.2", L, DARK, align="center", valign="top")
    f.text(bx + bw / 2, y0 + 2 * rh + ih + 1.9, "Atlas AP (mm)", L, DARK, align="center", valign="middle")


# ---------------------------------------------------------------------------------------------------------- b
def panel_b(f, x0, y0):
    rows = B._rows("13_depth_0_5_0/item03/damage_per_image.csv")
    ax = B.log_axes(f, x0 + 14, y0 + 7, XR - x0 - 14, 34, len(B.TYPES), (30, 40000), ylabel="Error (µm)", size=L,
                    ticks=(100, 300, 1000, 3000, 10000), labels=["100", "300", "1,000", "3,000", "10,000"])
    for i, (t, _name) in enumerate(B.TYPES, 1):
        sub = [r for r in rows if r["type"] == t]
        ta = B.box(ax, i - 0.2, [float(r["err_depth_pieces"]) for r in sub], DEPTH_C, 4.2, seed=i)
        tb = B.box(ax, i + 0.2, [float(r["err_deepslice_single"]) for r in sub], DS_C, 4.2, seed=20 + i)
        stacked(f, [(ax.X(i - 0.2), ax.X(i + 0.2), min(ta, tb), stars(STATS["5b"][t]["p_holm"]))])
        _xnames(f, ax, i, NAMES[t])
    x = _key(f, ax.x + 1.5, y0 + 3.0, DEPTH_C, "DEPTH")
    _key(f, x + 4.0, y0 + 3.0, DS_C, "DeepSlice")


# ---------------------------------------------------------------------------------------------------------- c
def panel_c(f, x0, y0, w=56.0):
    rows = B._rows("13_depth_0_5_0/item03/damage_per_image.csv")
    sel = ["midline_split", "four_piece", "combined"]
    ax = B.log_axes(f, x0 + 14, y0 + 7, w - 15, 26, len(sel), (30, 40000), ylabel="Error (µm)", size=L,
                    ticks=(100, 1000, 10000), labels=["100", "1,000", "10,000"])
    for i, t in enumerate(sel, 1):
        sub = [r for r in rows if r["type"] == t]
        ta = B.box(ax, i - 0.2, [float(r["err_depth_pieces"]) for r in sub], DEPTH_C, 3.6, seed=i)
        tb = B.box(ax, i + 0.2, [float(r["err_depth_whole"]) for r in sub], ONE_C, 3.6, seed=30 + i)
        stacked(f, [(ax.X(i - 0.2), ax.X(i + 0.2), min(ta, tb), stars(STATS["5c"][t]["p_holm"]))])
        _xnames(f, ax, i, NAMES[t])
    x = _key(f, ax.x + 1.5, y0 + 3.0, DEPTH_C, "Per piece")
    _key(f, x + 4.0, y0 + 3.0, ONE_C, "Per image")


# ---------------------------------------------------------------------------------------------------------- d
def panel_d(f, x0, y0):
    # 5 Dec 2026: the grouping current main gives (item 24, FathomScan e35bd90; e0f56e4 changes faces only)
    rows = list(csv.DictReader(open(S.DATA / "24_grouping_e35bd90" / "grouping_per_section.csv", encoding="utf-8")))
    sets = [("real_held_out", "Our slides, held out"), ("allen_test_v3", "Allen test slides"),
            ("real_tuning", "Our slides, tuning")]
    bx = x0 + 25.0
    bw = XR - bx - 2.0
    # colour key, above the bars
    x = bx
    for _oc, c, lab in S.OUTCOMES:
        x = _key(f, x, y0 + 3.0, c, lab[0].upper() + lab[1:]) + 3.4
    bh, pitch, top = 5.0, 8.4, y0 + 8.0
    for si, (st, title) in enumerate(sets):
        yb = top + si * pitch
        f.text(bx - 1.6, yb + bh / 2, title, L, DARK, align="right", valign="middle")
        sub = [r for r in rows if r["set"] == st and r["method"] == "fathomscan_model_stray_joins"]
        n, xx = len(sub), bx
        for oc, c, _ in S.OUTCOMES:
            k = sum(r["outcome"] == oc for r in sub)
            if k:
                ww = bw * k / n
                f.rect(xx, yb, ww, bh, fill=c)
                xx += ww
    ya = top + 2 * pitch + bh + 1.8
    f.line(bx, ya, bx + bw, ya, DARK, 0.3)
    for t in (0, 25, 50, 75, 100):
        X = bx + bw * t / 100
        f.line(X, ya, X, ya + 0.9, DARK, 0.3)
        f.text(X, ya + 1.4, str(t), L, DARK, align="center", valign="top")
    f.text(bx + bw / 2, ya + 1.5 + L * 0.3528 * 1.3, "True sections (%)", L, DARK, align="center", valign="top")


# ---------------------------------------------------------------------------------------------------------- e
def panel_e(f, x0, y0, w=88.0):
    s = O.NUM["series"]
    n = len(O.SERIES)
    ax = f.axes(x0 + 11, y0 + 7, 50, 25, (0, n + 1), (-0.5, 11), xticks=(1, 16, 32, 48, 64),
                yticks=(0, 2, 4, 6, 8, 10), xlabel="Section number", ylabel="AP position (mm)", size=L)
    first = {}
    for r in O.SERIES:
        first.setdefault(r["slide"], r["n"])
    ends = sorted(first.items())
    for k, (_sl, a) in enumerate(ends):
        b = ends[k + 1][1] - 1 if k + 1 < len(ends) else n
        if k % 2 == 0:
            ax.vband(a - 0.5, b + 0.5, "#9aa5b4", alpha=0.12)
        f.text(ax.X((a + b) / 2), ax.y - 0.9, f"Slide {k + 1}" if k == 0 else str(k + 1), S5, GREY, align="center")
    ax.plot([r["n"] for r in O.SERIES], [r["line"] / 1000 for r in O.SERIES], DARK, 0.45)
    on = [r for r in O.SERIES if not r["off"]]
    ax.scatter([r["n"] for r in on], [r["own"] / 1000 for r in on], DEPTH_C, r=0.42, alpha=0.9)
    for r in O.SERIES:
        if r["off"]:
            f.circle(ax.X(r["n"]), ax.Y(r["own"] / 1000), 0.55, fill="#ffffff", stroke=DARK, width=0.35)
        if r["face_down"]:
            O._cross(f, ax.X(r["n"]), ax.Y(r["line"] / 1000) + 1.6, 0.55, DARK)
    lx, ly, dy = ax.x + ax.w + 3.5, ax.y + 2.0, 3.4
    f.line(lx, ly, lx + 3, ly, DARK, 0.45)
    f.text(lx + 4.2, ly, "Series line", L, DARK, valign="middle")
    f.circle(lx + 1.5, ly + dy, 0.42, fill=DEPTH_C)
    f.text(lx + 4.2, ly + dy, "DEPTH reading", L, DARK, valign="middle")
    f.circle(lx + 1.5, ly + 2 * dy, 0.55, fill="#ffffff", stroke=DARK, width=0.35)
    f.text(lx + 4.2, ly + 2 * dy, "Off the line", L, DARK, valign="middle")
    O._cross(f, lx + 1.5, ly + 3 * dy, 0.55, DARK)
    f.text(lx + 4.2, ly + 3 * dy, "Face down", L, DARK, valign="middle")


# ---------------------------------------------------------------------------------------------------------- f
def panel_f(f, x0, y0):
    o = O.NUM["outline_fit"]
    iw, gap = 25.0, 2.0
    for k, (name, title, d) in enumerate((("f5f_before.png", "Before", o["dice_before"]),
                                          ("f5f_after.png", "After", o["dice_after"]))):
        x = x0 + 2 + k * (iw + gap)
        O._img(f, x, y0 + 7, iw, name, h=31.0)
        f.text(x, y0 + 5.6, title, T, DARK)
    px = x0 + 2 + 2 * iw + gap + 12.5
    ax = f.axes(px, y0 + 7, XR - px - 2.5, 25, (0, 1), (0.8, 1.0), xticks=(0.15, 0.85),
                xticklabels=["Before", "After"], yticks=(0.8, 0.9, 1.0), ylabel="Dice", size=L)
    for _n, a, b in o["pairs"]:
        ax.plot([0.15, 0.85], [max(a, 0.8), max(b, 0.8)], "#9aa5b4", 0.15)
    ax.plot([0.15, 0.85], [o["median_before"], o["median_after"]], DARK, 0.6)


# ---------------------------------------------------------------------------------------------------------- g
def panel_g(f, x0, y0):
    t = O.NUM["torn_piece"]
    top = y0 + 5
    ih, iw = O._img(f, x0 + 2, top, 50.0, "f5g_both.png")
    zr0, zc0, zr1, zc1 = t["zoom_box"]
    _H, W = t["image_px"]
    s = iw / (2 * W)                                            # the PNGs are drawn 2x
    bx0, bx1 = x0 + 2 + 2 * zc0 * s, x0 + 2 + 2 * zc1 * s
    by0, by1 = top + 2 * zr0 * s, top + 2 * zr1 * s
    zx = x0 + 2 + iw + 5
    zh, zw = O._img(f, zx, top, 40.0, "f5g_zoom.png", h=34.0)
    f.line(bx1, by0, zx, top, GREY, 0.2)
    f.line(bx1, by1, zx, top + zh, GREY, 0.2)
    f.rect(bx0, by0, bx1 - bx0, by1 - by0, stroke=DARK, width=0.3)
    f.rect(zx, top, zw, zh, stroke=DARK, width=0.3)
    ky = top + ih + 3.2
    for j, (c, lab, d) in enumerate(((ONE_C, "Fitted as one piece", t["dice_plain"]),
                                     (O.RED_OUT, "Torn piece fitted alone", t["dice_with_piece"]))):
        y = ky + j * 3.4
        f.line(x0 + 2, y, x0 + 6, y, c, 0.6, dash=(1.6, 1.1) if j == 0 else None)   # the one-piece fit dashed, as drawn
        f.text(x0 + 7.4, y, lab, L, DARK, valign="middle")


# ---------------------------------------------------------------------------------------------------------- h
def panel_h(f, x0, y0):
    """Pending (E8): a ghost of the chart to come."""
    x, y, w, h = x0 + 2, y0 + 5, XR - x0 - 2, 34.0
    f.rect(x, y, w, h, fill="#fafafa", stroke="#b0b0b0", width=0.25, dash=(4, 3), radius=1.0)
    ax_x, ax_y, ax_w, ax_h = x + 16, y + 5, w - 24, h - 14
    f.line(ax_x, ax_y, ax_x, ax_y + ax_h, "#c4c4c4", 0.3)
    f.line(ax_x, ax_y + ax_h, ax_x + ax_w, ax_y + ax_h, "#c4c4c4", 0.3)
    f.text(ax_x - 3.0, ax_y + ax_h / 2, "Error (µm)", L, GREY, align="center", valign="bottom", rotate=-90)
    for i, lab in enumerate(("DeepSlice", "DEPTH", "DEPTH + outline fit")):
        f.text(ax_x + ax_w * (i + 0.5) / 3, ax_y + ax_h + 1.4, lab, L, GREY, align="center", valign="top")
    f.text(ax_x + ax_w / 2, ax_y + ax_h / 2, "⟦E8: data pending⟧", T, GREY, align="center", valign="middle")


def fig5(f):
    y1, y2, y3, y4 = 0.0, 50.0, 93.0, 135.0
    f.label(XL, y1, "a")
    panel_a(f, XL + 2, y1 + 6)
    f.label(COL2, y1, "b")
    panel_b(f, COL2, y1)
    f.label(XL, y2, "c")
    panel_c(f, XL, y2)
    f.label(COL2, y2, "d")
    panel_d(f, COL2, y2)
    f.label(XL, y3, "e")
    panel_e(f, XL, y3)
    f.label(COL2B, y3, "f")
    panel_f(f, COL2B, y3)
    f.label(XL, y4, "g")
    panel_g(f, XL, y4)
    f.label(COL2B, y4, "h")
    panel_h(f, COL2B, y4)
