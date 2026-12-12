"""Draft 9 figures for DEPTH (19 Oct 2026; user: "update manuscript with placeholders ... 2-3 main figures for DEPTH"):
Fig. 4 (the network and its accuracy), Fig. 5 (damage, series, outline fit) and Fig. 6 (one click to the 3D brain). Charts
use the numbers in DEPTH's README (Z:\\People\\Ryoma\\GitHub\\DEPTH) and FathomScan's run E (16 Oct 2026); everything not yet
measured or drawn is a dashed placeholder. Figs. 1-3 still show draft-8 images until their redraw.
    python figs_v9.py [4 5 6]   -> figures/v9/Fig4.png ... and figures/v9/small/*.jpg"""
from __future__ import annotations

import sys
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtGui import QImage

import figs_v7 as v7
import figs_v9_boxes
import figs_v9_depthdata
import figs_v9_ed
import figs_v9_oct29
import figs_v9_slide
from stats_marks import STATS, bracket, errbar, p_text, stars
from figlib import BLUE, DARK, GREY, ORANGE, VERMILLION, render

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures" / __import__("os").environ.get("FIG_OUT", "v10")       # draft 10 redraws; FIG_OUT=v9 for the old folder
RUN_E = Path(r"E:\Ryoma\FathomScan-data\tmp_from_C_20261021\round2_runs\speed_E")
# Fig. 6b,c: the whole-brain run of 19 Oct 2026 (one click, 89 sections, olfactory bulb to cerebellum), its own
# registration opened and rebuilt with 91da0a6 (scratchpad wholebrain_show.py; assets/wholebrain_1019_show.json)
WHOLE = HERE / "figures" / "v9" / "assets"
placeholder = v7.placeholder
DEPTH_C, DS_C, EXP_C = VERMILLION, BLUE, "#000000"   # colour rule 4 Dec 2026
DY4 = 31.0                     # Fig. 4: panels b-e moved down below the architecture

# DeepSlice's released ground truth, 315 sections (median / mean / p90 over sections, um). Since 28 Oct from the DEPTH
# training PC's paper data (DEPTH-paper-data 02, deepslice_versions/summary_by_region.csv, rows "all"): DeepSlice 1.2.8 as
# released, run with its published settings; DEPTH 0.3.0 in FathomScan's environment. DeepSlice's published ensemble run
# (186.8 um) is drawn apart (DS_PUBLISHED): the released networks don't reproduce it.
GT = [("expert vs experts' mean", (112, 131, 202), EXP_C),
      ("intermediate operator", (189, 235, 399), GREY),
      ("DeepSlice 1.2.8, single", (281, 347, 557), DS_C),
      ("DeepSlice 1.2.8, ensemble", (229, 309, 494), DS_C),
      ("DEPTH 0.1", (169, 203, 336), DEPTH_C),
      ("DEPTH 0.3", (156, 195, 324), DEPTH_C)]
DS_PUBLISHED = 187
# damage benchmark (median / mean / p90 over 314 images): DEPTH 0.3.0 per piece, DeepSlice 1.2.8 single network
# (DEPTH-paper-data 03, benchmark/damage_summary_by_type.csv)
DAMAGE = [("intact", (167, 228, 320), (274, 311, 507)),
          ("hemispheres apart", (184, 296, 337), (2771, 2940, 5588)),
          ("four pieces", (192, 279, 313), (2648, 3107, 6324)),
          ("one hemisphere", (179, 242, 348), (1993, 2949, 6664)),
          ("wedge missing", (208, 388, 483), (2329, 2833, 5055)),
          ("tears and holes", (167, 231, 322), (300, 387, 770)),
          ("apart + tears", (190, 322, 360), (2618, 3125, 5691))]
ONE_PLANE = [("hemispheres apart", 184, 405), ("four pieces", 192, 455), ("apart + tears", 190, 488)]


def stat_bar(ax, x, m, mean, p90, color, w=2.2):
    """A bar to the median, a tick at the mean and a whisker to the 90th percentile."""
    f = ax.f
    X, Y0, Ym = ax.X(x), ax.Y(ax.ylim[0]), ax.Y(m)
    f.rect(X - w / 2, Ym, w, Y0 - Ym, fill=color, alpha=0.85)
    f.line(X, Ym, X, ax.Y(p90), color, 0.35)
    f.line(X - w * 0.3, ax.Y(p90), X + w * 0.3, ax.Y(p90), color, 0.35)
    f.circle(X, ax.Y(mean), 0.45, fill="#ffffff", stroke=color, width=0.3)


def fig1(f):
    # draft 10 (13 Nov 2026): redrawn in the journal's style by fig1_v10.py - the same panels and data (a pipeline,
    # b run E's timeline, c time per field, d the whole slide, e time against area, f three objectives)
    import fig1_v10
    fig1_v10.fig1(f)


def ed1(f):
    # a FathomScan's three threads (draft 7's Fig. 1a), b the window
    import figs_v8
    figs_v8.embed(f, v7.fig1, (0, 0, 180, 84), (0, 0), "a")
    f.label(0, 86, "b")
    img = QImage(str(HERE / "figures" / "v6" / "small" / "ExtDataFig1.jpg"))
    h = 62.0
    w = h * img.width() / img.height()
    f.image((180 - w) / 2, 89, w, h, img)


def ed6(f):
    # a each field's offset from the stage lattice (draft-8 Fig. 4b); b one typical seam as each method places it (4e)
    import figs_v8
    figs_v8.embed(f, figs_v8.fig4, (50, 0, 72, 48), (0, 0), "a")
    figs_v8.embed(f, figs_v8.fig4, (0, 109, 180, 52), (0, 54), "b", (0, 3))


def fig4(f):
    # 13 Nov 2026 (draft 10 restyle): drawn by fig4_v10.py - the same panels and data (a DEPTH-slide, b DEPTH-section,
    # c training data, d distance to each expert, e by region and series), 5-7 pt labels only
    import fig4_v10
    fig4_v10.draw(f)


def fig5(f):
    # draft 10 (13 Nov 2026): redrawn in Nature Methods style in figs_v10_fig5.py (same data; draft 9's panel
    # functions fig5a/fig5b/fig5c/fig5d_bars/fig5e-g stay in their modules for the other figures)
    import figs_v10_fig5
    figs_v10_fig5.fig5(f)


def fig6(f):
    # Draft 10 restyle (13 Nov 2026): 5-7 pt labels only; dates, run names and notes are the legend's.
    import figs_v9_acc                                  # 12 Nov 2026 (user): the AAV-tdTomato brain for b, c and e
    import figs_v9_time
    f.label(0, 0, "a")
    # timeline of a released-code run (1 Dec 2026, draft 11): fast_3b, the median of the three repeat runs of the
    # 80-section brain (30 Nov 2026, main 7b84819) - fig_assets_v11_timeline.py; was run E (16 Oct 2026 code, 5:01)
    import json as _json
    from schem_v9 import AS as _AS
    ev = _json.load(open(_AS / "timeline_fast3b.json"))
    sv, se, bt = ev["survey_end"], ev["scan_end"], ev["built"]
    n_min = int(bt // 60) + 1
    ax = f.axes(12, 6.5, 142, 4.5, (0, 60 * n_min), (0, 1), xticks=tuple(60 * m for m in range(n_min + 1)),
                xticklabels=[str(m) for m in range(n_min + 1)], xlabel="Time from click (min)", frame="", size=6.0)
    mmss = lambda t: f"{int(t // 60)} min {t % 60:02.0f} s"    # noqa: E731
    segs = [(0, sv, "#9aa5b4", "Survey", "#ffffff", f"{sv:.0f} s"),
            (sv, se, BLUE, "Scan; DEPTH reads each slide", "#ffffff", f"{mmss(se - sv)}, {ev['fields']} fields"),
            (se, bt, ORANGE, "DEPTH places", DARK, f"{bt - se:.0f} s")]
    for a, b, c, t, tc, dur in segs:
        f.rect(ax.X(a), 6.5, ax.X(b) - ax.X(a), 4.5, fill=c)
        f.text((ax.X(a) + ax.X(b)) / 2, 8.75, t, 6.0, tc, align="center", valign="middle", bold=True)
        f.text((ax.X(a) + ax.X(b)) / 2, 5.3, dur, 6.0, DARK, align="center")
    f.text(ax.X(bt) + 1.5, 8.75, f"3D brain, {mmss(bt)}", 6.0, DARK, valign="middle", bold=True)
    yb = 19.0
    hbc, xc, wc = figs_v9_acc.fig6bc(f, 2, yb + 4.2)
    f.label(0, yb, "b")
    f.text(5, yb + 2.9, "Atlas window", 7.0, DARK)
    f.label(xc - 2, yb, "c")
    f.text(xc + 3, yb + 2.9, "3D explorer", 7.0, DARK)
    figs_v9_acc.pick_key(f, xc + wc, yb + 2.9)
    # 6 Nov 2026 (user): d-f placeholders dropped; d, time with its spread (Fig. 4's old speed panel moved here);
    # e, the per-region readout of the same brain
    yd = yb + 4.2 + hbc + 3.5
    f.label(0, yd, "d")
    hd = figs_v9_time.fig6d(f, 0, yd)
    ye = yd + hd + 2.5
    f.label(0, ye, "e")
    figs_v9_acc.fig6e(f, 0, ye)


FIGURES = {"2": (__import__("fig2_v10").fig2, 180, 92), "1": (fig1, 180, 166), "3": (__import__("fig3_v9").fig3, 180, 208), "ED1": (__import__("ed_v10_seams").ed1, *__import__("ed_v10_seams").ED1_SIZE), "ED6": (__import__("ed_v10_seams").ed6, *__import__("ed_v10_seams").ED6_SIZE), "ED7": (__import__("ed_v10_seams").ed7, *__import__("ed_v10_seams").ED7_SIZE), "ED10": (__import__("ed_v10_pieces").ed10, 180, 49), "ED11": (__import__("ed_v10_depth").ed11, 180, __import__("ed_v10_depth").ED11_H), "ED12": (__import__("ed_v10_pieces").ed12, 180, 207), "ED13": (__import__("ed_v10_pieces").ed13, 180, 174), "ED14": (__import__("ed_v10_pieces").ed14, 180, 88), "ED15": (__import__("ed_v10_depth").ed15, 180, __import__("ed_v10_depth").ED15_H), "4": (fig4, 180, 229), "5": (fig5, 180, 176), "6": (fig6, 180, 217), "ED2": (__import__("ed_v10_laser").ed2, 180, 92), "ED3": (__import__("ed_v10_laser").ed3, 180, 98), "ED5": (__import__("ed_v10_score").ed5, 180, 115), "ED4": (__import__("ed_v10_routes").ed4, *__import__("ed_v10_routes").ED4_SIZE), "ED8": (__import__("ed_v10_routes").ed8, *__import__("ed_v10_routes").ED8_SIZE), "ED9": (__import__("ed_v10_routes").ed9, *__import__("ed_v10_routes").ED9_SIZE)}


def _merged(first, second, shift, gap=5.0, letter_first=None):
    """Two Extended Data figures as one (draft 10: fifteen merged into ten): `second` under `first`, its panel letters
    moved on by `shift`; `letter_first` gives a figure without letters one (and room for it)."""
    from PySide6.QtCore import QRectF, Qt
    d1, w, h1 = FIGURES[first]
    d2, _w, h2 = FIGURES[second]
    top = 4.0 if letter_first else 0.0

    def draw(f):
        old = f.label
        for d, y0, hh, k in ((d1, top, h1, 0), (d2, top + h1 + gap, h2, shift)):
            f.label = (lambda x, y, s, k=k: old(x, y, chr(ord(s) + k) if len(s) == 1 else s)) if not (letter_first and k == 0) \
                else (lambda x, y, s: None)
            f.p.save()
            f.p.setClipRect(QRectF(0, y0, w, hh), Qt.IntersectClip)
            f.p.translate(0, y0)
            try:
                d(f)
            finally:
                f.p.restore()
                f.label = old
        if letter_first:
            f.label(0, 0, letter_first)
        f.line(0, top + h1 + gap / 2, w, top + h1 + gap / 2, "#e3e6ea", 0.3)
    return draw, w, top + h1 + gap + h2


# draft 10's Extended Data Figs. 2, 3, 4, 6 and 7 (the others are single draft-9 figures: 1 = ED1, 5 = ED8, 8 = ED12,
# 9 = ED13, 10 = ED15)
FIGURES.update({"EDM2": _merged("ED2", "ED3", 6), "EDM3": _merged("ED4", "ED5", 4), "EDM4": _merged("ED6", "ED7", 2),
                "EDM6": _merged("ED9", "ED10", 2), "EDM7": _merged("ED11", "ED14", 1, letter_first="a")})


def main(which):
    (OUT / "small").mkdir(parents=True, exist_ok=True)
    for key, (draw, w, h) in FIGURES.items():
        if which and key not in which:
            continue
        stem = OUT / (f"ExtDataFig{key[2:]}" if key.startswith("ED") else f"Fig{key}")
        render(draw, w, h, stem)
        QImage(str(stem) + ".png").scaledToWidth(1800, Qt.SmoothTransformation).save(
            str(OUT / "small" / (stem.name + ".jpg")), "JPG", 88)
        print("wrote", stem)


if __name__ == "__main__":
    main(sys.argv[1:])
