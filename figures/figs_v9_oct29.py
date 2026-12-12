"""Draft 9 panels from the 29 Oct 2026 whole-brain scan (4 slides, 64 sections; FathomScan d0ba4c8, DEPTH 0.5.0),
made by make_oct29_panels.py and make_oct29_shots.py into figures/v9/assets/oct29 (5-6 Nov 2026). A stand-in
until other scans replace them (user): Fig. 5e-g, Fig. 6b,c, Extended Data Fig. 14b,c."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from PySide6.QtGui import QImage

from figlib import BLUE, DARK, GREY, ORANGE, VERMILLION

A29 = Path(__file__).resolve().parent / "figures" / "v9" / "assets" / "oct29"
NUM = json.load(open(A29 / "numbers.json", encoding="utf-8"))
SERIES = json.load(open(A29 / "series.json", encoding="utf-8"))
SHOTS = json.load(open(A29 / "shots.json", encoding="utf-8"))
RED_OUT = "#d55e00"


def _img(f, x, y, w, name, h=None):
    """An asset image w mm wide (or fitted into w x h), its top left at x, y; returns its height."""
    im = QImage(str(A29 / name))
    ih = w * im.height() / im.width()
    if h is not None and ih > h:
        w, ih = h * im.width() / im.height(), h
    f.image(x, y, w, ih, im)
    return ih, w


def _cross(f, cx, cy, r, color, width=0.35):
    f.line(cx - r, cy - r, cx + r, cy + r, color, width)
    f.line(cx - r, cy + r, cx + r, cy - r, color, width)


def series_axes(f, x, y, w, h, size=5.0, gaps=False):
    """AP (mm) against the section's number in the series: the series line, DEPTH's own readings, the sections
    flagged off the line (open) and those found face down (crosses); slides shaded alternately."""
    n = len(SERIES)
    ax = f.axes(x, y, w, h, (0, n + 1), (-0.5, 11), xticks=(1, 16, 32, 48, 64), yticks=(0, 2, 4, 6, 8, 10),
                xlabel="section in the series", ylabel="AP (mm)", size=size)
    first = {}
    for s in SERIES:
        first.setdefault(s["slide"], s["n"])
    ends = sorted(first.items())
    for k, (sl, a) in enumerate(ends):
        b = ends[k + 1][1] - 1 if k + 1 < len(ends) else n
        if k % 2 == 0:
            ax.vband(a - 0.5, b + 0.5, "#9aa5b4", alpha=0.12)
    ax.plot([s["n"] for s in SERIES], [s["line"] / 1000 for s in SERIES], DARK, 0.45)
    on = [s for s in SERIES if not s["off"]]
    ax.scatter([s["n"] for s in on], [s["own"] / 1000 for s in on], VERMILLION, r=0.42, alpha=0.9)
    for s in SERIES:
        if s["off"]:
            f.circle(ax.X(s["n"]), ax.Y(s["own"] / 1000), 0.55, fill="#ffffff", stroke=DARK, width=0.35)
        if s["face_down"]:
            _cross(f, ax.X(s["n"]), ax.Y(s["line"] / 1000) + 1.6, 0.55, DARK)
    if gaps:
        for g in NUM["series"]["gaps"]:
            a = g["after"]
            X = ax.X(a + 0.5)
            f.line(X, ax.Y(10.6), X, ax.Y(-0.4), ORANGE, 0.35, dash=(2, 1.5))
    return ax


def fig5e(f, x, y, w=86.0, h=32.0):
    s = NUM["series"]
    ax = series_axes(f, x + 8, y + 1, w - 30, h - 9)
    lx, ly = x + w - 20, y + 3
    f.line(lx, ly, lx + 3, ly, DARK, 0.45)
    f.text(lx + 4, ly, "series line", 4.6, DARK, valign="middle")
    f.circle(lx + 1.5, ly + 3.2, 0.42, fill=VERMILLION)
    f.text(lx + 4, ly + 3.2, "DEPTH's own reading", 4.6, DARK, valign="middle")
    f.circle(lx + 1.5, ly + 6.4, 0.55, fill="#ffffff", stroke=DARK, width=0.35)
    f.text(lx + 4, ly + 6.4, f"off the line ({len(s['flagged'])})", 4.6, DARK, valign="middle")
    _cross(f, lx + 1.5, ly + 9.6, 0.55, DARK)
    f.text(lx + 4, ly + 9.6, f"face down ({len(s['face_down'])})", 4.6, DARK, valign="middle")
    f.text(lx, ly + 13.6, f"{s['sections']} sections, 4 slides (shaded);", 4.4, GREY)
    f.text(lx, ly + 16.0, f"steps {s['step_um_median']:.0f} µm (median)", 4.4, GREY)
    return ax


def fig5f(f, x, y, w=84.0, h=32.0):
    o = NUM["outline_fit"]
    iw = 26.0
    ih, _w = _img(f, x, y + 3, iw, "f5f_before.png")
    _img(f, x + iw + 1.5, y + 3, iw, "f5f_after.png")
    f.text(x, y + 0.2, f"before   Dice {o['dice_before']:.3f}", 4.6, DARK)
    f.text(x + iw + 1.5, y + 0.2, f"after   Dice {o['dice_after']:.3f}", 4.6, DARK)
    f.text(x, y + 5.4 + ih, f"AP {o['ap_mm']:.1f} mm: the largest gain among sections fitted to Dice ≥ 0.98; red, the "
                            "atlas's outline", 4.2, GREY)
    # every section: Dice before -> after
    px = x + 2 * iw + 10
    ax = f.axes(px, y + 3, w - (px - x) - 1, h - 14, (0, 1), (0.8, 1.0), xticks=(0, 1),
                xticklabels=["before", "after"], yticks=(0.8, 0.9, 1.0), ylabel="Dice", size=4.8)
    for _n, a, b in o["pairs"]:
        ax.plot([0.15, 0.85], [max(a, 0.8), max(b, 0.8)], "#9aa5b4", 0.15)
    ax.plot([0.15, 0.85], [o["median_before"], o["median_after"]], RED_OUT, 0.6)
    f.text(px, y + h - 2.6, f"{o['snapped']} of {o['of']} snapped; median", 4.4, GREY)
    f.text(px, y + h - 0.4, f"{o['median_before']:.3f} → {o['median_after']:.3f}", 4.4, GREY)


def fig5g(f, x, y, w=86.0, h=32.0):
    t = NUM["torn_piece"]
    ih, iw = _img(f, x, y + 3, 50.0, "f5g_both.png", h=h - 7)
    zh, zw = _img(f, x + iw + 2, y + 3, w - iw - 3, "f5g_zoom.png", h=h - 7)
    zr0, zc0, zr1, zc1 = t["zoom_box"]
    H, W = t["image_px"]
    s = iw / (2 * W)                                            # the PNGs are drawn 2x
    f.rect(x + 2 * zc0 * s, y + 3 + 2 * zr0 * s, 2 * (zc1 - zc0) * s, 2 * (zr1 - zr0) * s, stroke=DARK, width=0.3)
    f.text(x, y + 0.2, f"blue, the atlas fitted to the section as one piece (Dice {t['dice_plain']:.3f}); red, its torn "
                       f"piece fitted by itself ({t['dice_with_piece']:.3f})", 4.4, DARK)
    f.text(x, y + 5.4 + max(ih, zh), f"AP {t['ap_mm']:.1f} mm: the best fitted of the {t['torn_sections']} torn sections, "
                                     "among those where fitting the piece adds ≥ 0.02 Dice", 4.2, GREY)


def fig6bc(f, x, y, wb=88.0, wc=84.0):
    hb, _ = _img(f, x, y, wb, "f6b_window.png")
    hc, _ = _img(f, x + wb + 4, y, wc, "f6c_explorer.png")
    return max(hb, hc)


def ed14b(f, x, y, w=86.0, h=34.0):
    c = NUM["cut_apart"]
    ih, iw = _img(f, x, y + 3, 40.0, "ed14b_cut.png", h=h - 7)
    _img(f, x + iw + 2, y + 3, w - iw - 3, "ed14b_placed.png", h=h - 7)
    f.text(x, y + 0.2, "two pieces of one section touching on the slide, cut apart (left) and each placed (right)", 4.4, DARK)
    f.text(x, y + 5.4 + ih, f"AP {c['ap_mm']:.1f} mm: the best fitted (Dice {c['dice_after']:.3f}) of the {c['sections_cut']} sections "
                            f"cut apart, among the {c['sections_as_lying']} placed as they lie", 4.2, GREY)


def ed14c(f, x, y, w=84.0, h=34.0):
    hv = NUM["halves"]
    ih, iw = _img(f, x, y + 3, 30.0, "ed14c_halves.png", h=h - 7)
    f.text(x, y + 0.2, f"two boxes recognized as the halves of one section (AP {hv['ap_mm']:.1f} mm)", 4.4, DARK)
    ax = series_axes(f, x + iw + 9, y + 3, w - iw - 10, h - 11, size=4.4, gaps=True)
    f.text(x + iw + 9, y + h - 1.6, "dashed: a section estimated missing (the line steps twice the spacing)", 4.2, ORANGE)
