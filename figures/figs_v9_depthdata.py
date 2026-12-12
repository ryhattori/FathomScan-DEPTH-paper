"""Draft 9, 28 Oct 2026: panels drawn from the DEPTH training PC's paper data (Z:\\People\\Ryoma\\DEPTH-paper-data, copied
to figures/v9/assets/depth_paper_data): Fig. 4b (training data), Fig. 4d (error by region and series, DEPTH 0.3.0 against
DeepSlice 1.2.8's ensemble) and Extended Data Fig. 11 (how DEPTH places a section and a series; redrawn from the training
PC's draft 09_schematics/depth_placement.svg, on its real example images)."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from PIL import Image

from figlib import BLUE, DARK, GREY, VERMILLION
from schem_v9 import fit_image
from stats_marks import STATS, bracket, errbar, p_text, stars

DATA = Path(__file__).resolve().parent / "figures" / "v9" / "assets" / "depth_paper_data"
REAL_C, SYN_C, DEPTH_C, DS_C, FS_C = "#2a7f62", "#6b4fa0", VERMILLION, BLUE, "#3a6db5"   # colour rule 4 Dec 2026
REGIONS = [("olfactory_frontal", "olfactory,\nfrontal"), ("forebrain", "forebrain"), ("posterior", "posterior")]


def png(name):
    """An RGBA asset composited on white, as RGB uint8."""
    im = Image.open(DATA / name).convert("RGBA")
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    return np.asarray(Image.alpha_composite(bg, im).convert("RGB")).copy()


def paired(rows, key_a="err_depth_0_5_0", key_b="err_ds_ensemble_ai", seed=0):
    a = np.array([float(r[key_a]) for r in rows])
    b = np.array([float(r[key_b]) for r in rows])
    d = a - b
    rng = np.random.default_rng(seed)
    bs = [np.median(rng.choice(d, len(d))) for _ in range(5000)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return np.median(a), np.median(b), int((d < 0).sum()), len(d), np.median(d), lo, hi


def tile_arrow(f, x, y):
    f.arrow(x, y, x + 2.2, y, GREY, 0.25, 0.7)


# ------------------------------------------------------------------------------------------------ Fig. 4b
def fig4b(f, x0, y0):
    """Two rows in a 66 x 40 mm box: real Allen sections and their target; a synthetic section from cut to label."""
    f.text(x0 + 1, y0 + 1.6, "real: Allen sections · 14,845 · 25% of each batch", 4.8, REAL_C, bold=True,
           valign="middle")
    tw, th, ty = 14.0, 11.0, y0 + 3.4
    fit_image(f, x0 + 1, ty, tw, th, png("t_allen_ish.png"))
    fit_image(f, x0 + 16, ty, tw, th, png("t_allen_conn.png"))
    tile_arrow(f, x0 + 31.4, ty + th / 2)
    fit_image(f, x0 + 34.6, ty, tw, th, png("t_allen_target_rgb.png"))
    for cx, s in ((x0 + 8, "in situ"), (x0 + 23, "connectivity"), (x0 + 41.6, "target: Allen's")):
        f.text(cx, ty + th + 1.5, s, 4.2, GREY, align="center", valign="middle")
    f.text(x0 + 41.6, ty + th + 3.3, "registration", 4.2, GREY, align="center", valign="middle")
    f.lines(x0 + 50.6, ty + 2.2, ["colour:", "ML · DV · AP", "of each", "100-µm cell"], 4.2, GREY)
    y1 = y0 + 21.2
    f.text(x0 + 1, y1, "synthetic: exact labels · 42,000 · 75%", 4.8, SYN_C, bold=True, valign="middle")
    ty = y1 + 1.8
    fit_image(f, x0 + 0.5, ty + 1.0, 17.5, th - 2.0, png("t_atlas_sagittal.png"))
    tile_arrow(f, x0 + 18.2, ty + th / 2)
    fit_image(f, x0 + 21.0, ty, 12.0, th, png("t_synth_render.png"))
    tile_arrow(f, x0 + 33.2, ty + th / 2)
    fit_image(f, x0 + 36.0, ty, 12.0, th, png("t_synth_damaged.png"))
    tile_arrow(f, x0 + 48.2, ty + th / 2)
    fit_image(f, x0 + 51.0, ty, 12.0, th, png("t_synth_lab_ap.png"))
    for cx, s in ((x0 + 9.2, "a plane cut"), (x0 + 27.0, "imaged at 4×"), (x0 + 42.0, "damaged"),
                  (x0 + 57.0, "label (AP)")):
        f.text(cx, ty + th + 1.5, s, 4.2, GREY, align="center", valign="middle")


# ------------------------------------------------------------------------------------------------ Fig. 4d
def fig4d(f, x0, y0):
    """Medians with bootstrap 95% CIs by brain region and per series, DEPTH 0.3.0 against DeepSlice 1.2.8 (ensemble);
    brackets, Wilcoxon signed-rank paired by section (Holm); k/n, sections DEPTH placed better."""
    bw = 2.4

    def pair(ax, i, st):
        for x, v, c, ci in ((i - 0.17, st["median_a"], DEPTH_C, st["ci_a"]), (i + 0.17, st["median_b"], DS_C, st["ci_b"])):
            f.rect(ax.X(x) - bw / 2, ax.Y(v), bw, ax.Y(0) - ax.Y(v), fill=c, alpha=0.85)
            errbar(f, ax.X(x), ax.Y(ci[0]), ax.Y(ci[1]))
        bracket(f, ax.X(i - 0.17), ax.X(i + 0.17), ax.Y(max(st["ci_a"][1], st["ci_b"][1])) - 1.0, stars(st["p_holm"]),
                size=4.2)

    # by region
    ax = f.axes(x0 + 9, y0 + 4, 34, 22, (0.4, 3.6), (0, 520), yticks=(0, 200, 400), xticks=(1, 2, 3),
                xticklabels=["", "", ""], ylabel="median error (µm)", size=5.2, grid=True)
    for i, (g, name) in enumerate(REGIONS, 1):
        st = STATS["4d_region"][g]
        pair(ax, i, st)
        for j, s_ in enumerate(name.split("\n")):
            f.text(ax.X(i), ax.Y(0) + 1.8 + j * 1.8, s_, 4.4, DARK, align="center", valign="middle")
        f.text(ax.X(i), ax.y - 1.0, f"{st['a_better']}/{st['n']}", 4.4, DARK, bold=True, align="center",
               valign="middle")
    # per series
    series = sorted(STATS["4d_series"])
    ax = f.axes(x0 + 53, y0 + 4, 54, 22, (0.4, len(series) + 0.6), (0, 520), yticks=(0, 200, 400),
                xticks=list(range(1, len(series) + 1)), xticklabels=[""] * len(series), size=5.2, grid=True)
    for i, s_ in enumerate(series, 1):
        st = STATS["4d_series"][s_]
        pair(ax, i, st)
        f.text(ax.X(i), ax.Y(0) + 1.8, s_, 4.4, DARK, align="center", valign="middle")
        f.text(ax.X(i), ax.y - 1.0, f"{st['a_better']}/{st['n']}", 4.2, DARK, align="center", valign="middle")
    f.rect(x0 + 9, y0 + 31.4, 2.0, 1.6, fill=DEPTH_C)
    f.text(x0 + 11.8, y0 + 32.2, "DEPTH", 4.6, DARK, valign="middle")
    f.rect(x0 + 27, y0 + 31.4, 2.0, 1.6, fill=DS_C)
    f.text(x0 + 29.8, y0 + 32.2, "DeepSlice 1.2.8, ensemble", 4.6, DARK, valign="middle")
    sg = STATS["4d_series_sign_test"]
    f.text(x0 + 107, y0 + 32.2, "bars, median with 95% CI; k/n, sections DEPTH placed better; *** P < 0.001", 4.2, GREY,
           align="right", valign="middle")
    f.text(x0 + 107, y0 + 34.4, f"DEPTH lower in {sg['series_depth_better']} of {sg['n_series']} series: sign test "
           f"{p_text(sg['p'])}", 4.2, GREY, align="right", valign="middle")


# ------------------------------------------------------------------------------------------ Extended Data Fig. 11
def step(f, x, y, n, title, color):
    f.circle(x + 1.6, y + 1.6, 1.5, fill=color)
    f.text(x + 1.6, y + 1.65, str(n), 4.6, "#ffffff", bold=True, align="center", valign="middle")
    f.text(x + 4.0, y + 1.65, title, 5.4, DARK, bold=True, valign="middle")


def twin_lobes(f, cx, cy, r, fill="#cfd3da", stroke=None, width=0.35):
    """A coronal brain as two joined lobes: one outline, no inner arcs."""
    from PySide6.QtCore import QPointF, Qt
    from PySide6.QtGui import QBrush, QColor, QPainterPath
    k = 100.0                                       # Qt flattens curves coarsely at mm scale: build at 100x
    path = QPainterPath()
    for dx in (-r * 0.45, r * 0.45):
        e = QPainterPath()
        e.addEllipse(QPointF(dx * k, 0), r * 0.62 * k, r * 0.78 * k)
        path = path.united(e)
    f.p.save()
    f.p.translate(cx, cy)
    f.p.scale(1 / k, 1 / k)
    f.p.setBrush(QBrush(QColor(fill)) if fill else Qt.NoBrush)
    f.p.setPen(f.pen(stroke, width * k) if stroke else Qt.NoPen)
    f.p.drawPath(path)
    f.p.restore()


def ed11(f):
    PUR = SYN_C
    # ---------------------------------------------------------------- per section
    f.text(0.5, 1.5, "DEPTH · each section", 5.6, PUR, bold=True, valign="middle")
    y = 4.0
    step(f, 0, y, 1, "read", PUR)
    fit_image(f, 0.5, y + 4.0, 26, 15, png("p_input.png"))
    f.arrow(13.5, y + 19.4, 13.5, y + 21.0, GREY, 0.25, 0.7)
    fit_image(f, 0.5, y + 21.4, 26, 15, png("p_canvas.png"))
    f.lines(0.5, y + 39.6, ["512 × 512 canvas, 25 µm/px;", "unknown pixel size read", "from the fit's scale"], 4.4, GREY)
    tile_arrow(f, 27.6, y + 20)
    step(f, 31, y, 2, "per 100-µm cell", PUR)
    maps = [("p_ap.png", "AP"), ("p_dv.png", "DV"), ("p_ml.png", "ML"), ("p_b.png", "error scale b"),
            ("p_side.png", "side of midline")]
    for k, (name, lab) in enumerate(maps):
        cx, cy = 31.5 + (k % 3) * 15.2, y + 4.0 + (k // 3) * 17.0
        fit_image(f, cx, cy, 14.6, 12.4, png(name))
        f.text(cx + 7.3, cy + 13.6, lab, 4.4, GREY, align="center", valign="middle")
    tile_arrow(f, 77.6, y + 20)
    step(f, 81, y, 3, "pieces", PUR)
    fit_image(f, 81.5, y + 4.0, 26, 22, png("p_pieces.png"))
    f.lines(81.5, y + 30.0, ["apart, or touching where", "neighbouring cells' atlas", "points jump > 350 µm;",
                             "here 4: cortical halves", "and bulbs"], 4.4, GREY)
    tile_arrow(f, 108.6, y + 20)
    step(f, 112, y, 4, "a plane per piece", PUR)
    fit_image(f, 112.5, y + 4.0, 40, 24, png("p_place_pieces.png"))
    f.text(132.5, y + 30.0, "per piece · 198 µm", 5.0, PUR, bold=True, align="center", valign="middle")
    fit_image(f, 154.5, y + 8.0, 25, 15, png("p_place_whole.png"))
    f.text(167.0, y + 25.0, "one plane for", 4.4, GREY, align="center", valign="middle")
    f.text(167.0, y + 26.9, "the image · 2,035 µm", 4.4, GREY, align="center", valign="middle")
    f.lines(112.5, y + 34.0, ["robust, shear-free plane (Huber; weights tissue / b);",
                              "a piece read unsure keeps the section's plane, placed",
                              "by its outline on atlas area the others leave free"], 4.4, GREY)
    # ---------------------------------------------------------------- the series
    y = 50.0
    f.text(0.5, y + 1.5, "DEPTH · the series", 5.6, PUR, bold=True, valign="middle")
    f.text(112.5, y + 1.5, "FathomScan · after DEPTH", 5.6, FS_C, bold=True, valign="middle")
    y += 4.0
    step(f, 0, y, 5, "series step", PUR)
    d = json.load(open(DATA / "series.json", encoding="utf-8"))
    pts = sorted((v["nr"], v["own_ap"] / 1000, v["series_ap"] / 1000, v["outlier"]) for k, v in d.items()
                 if k.startswith("CamKII"))
    ax = f.axes(9, y + 4.5, 36, 26, (100, 600), (14, 1), xticks=(123, 348, 573), yticks=(2, 6, 10, 13),
                xlabel="section number", ylabel="AP (mm)", size=5.0)
    ax.plot([p[0] for p in pts], [p[2] for p in pts], PUR, 0.5)
    for nr, own, ser, out in pts:
        if out:
            f.circle(ax.X(nr), ax.Y(own), 0.7, stroke=VERMILLION, width=0.35)
            f.text(ax.X(nr) - 1.2, ax.Y(own) + 0.4, "flagged", 4.4, VERMILLION, align="right", valign="middle")
        else:
            f.circle(ax.X(nr), ax.Y(own), 0.45, fill="#ffffff", stroke=DARK, width=0.2)
    f.lines(48, y + 8, ["○ own reading", "— after the step", "", "DeepSlice's CamKII", "test series,", "47 sections"],
            4.4, GREY)
    f.lines(0.5, y + 39.5, ["one cutting angle; AP on a robust smooth curve (10-section kernel); > 500 µm off: flagged,",
                            "its own reading kept as the alternative"], 4.4, GREY)
    tile_arrow(f, 66.0, y + 18)
    step(f, 69.5, y, 6, "outline fit (linear)", PUR)
    twin_lobes(f, 78.5, y + 17, 5.2)
    twin_lobes(f, 80.3, y + 15.6, 5.2, fill=None, stroke=PUR)
    f.arrow(89.8, y + 17, 92.0, y + 17, GREY, 0.25, 0.7)
    twin_lobes(f, 99.0, y + 17, 5.2)
    twin_lobes(f, 99.0, y + 17, 5.2, fill=None, stroke=PUR)
    f.text(79, y + 26.5, "before", 4.4, GREY, align="center", valign="middle")
    f.text(99, y + 26.5, "after", 4.4, GREY, align="center", valign="middle")
    f.lines(69.5, y + 32.0, ["shift, turn, scale, depth until the", "atlas outline (line) meets the tissue",
                             "(grey); placements stay linear"], 4.4, GREY)
    tile_arrow(f, 108.6, y + 18)
    step(f, 112, y, 7, "face-down check", FS_C)
    for k, (lab, mark) in enumerate((("s11", GREY), ("s12", VERMILLION), ("s13", GREY))):
        cx = 117.5 + k * 11.5
        twin_lobes(f, cx, y + 16, 2.9, stroke="#8a8f98", width=0.25)
        f.circle(cx + (1.4 if k == 1 else -1.4), y + 15.4, 0.6, fill=mark)
        f.text(cx, y + 22.0, lab, 4.4, GREY, align="center", valign="middle")
    f.text(129, y + 8.8, "mirrored", 4.4, VERMILLION, bold=True, align="center", valign="middle")
    f.lines(112, y + 27.0, ["left–right differences about the", "midline, against 2 sections either",
                            "side; turned at 5 z beyond chance"], 4.4, GREY)
    tile_arrow(f, 145.6, y + 18)
    step(f, 149, y, 8, "outline fit (bent)", FS_C)
    twin_lobes(f, 163.5, y + 16, 5.0)
    f.p.save()
    f.p.translate(163.5, y + 16)
    f.p.scale(1.04, 0.96)
    twin_lobes(f, 0, 0, 5.0, fill=None, stroke=FS_C)
    f.p.restore()
    f.lines(149, y + 27.0, ["atlas outline bent onto the tissue's", "edge, each hemisphere on its own", "where they lie apart",
                            "", "→ the 3D brain in the atlas's space"], 4.4, GREY)
