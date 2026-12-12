"""Draft 9, 4 Nov 2026 (user: "those bar graphs. Perhaps box plots with data points overlaid look better?"): Figs. 4c,
4d, 5b and 5c as box plots over every section or image, on log axes (errors run from tens of µm to millimetres), with
brackets (stats_marks) for the paired tests of analysis/fig_stats.py. Boxes: quartiles and median; whiskers to the
furthest point within 1.5 x IQR of the box (Tukey, on the log values); points jittered. DEPTH 0.1 has no per-section
data and is no longer drawn in 4c."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from figlib import BLUE, DARK, GREY, VERMILLION
from stats_marks import STATS, bracket, p_text, stacked, stars

DATA = Path(__file__).resolve().parent / "figures" / "v9" / "assets" / "depth_paper_data"
DEPTH_C, DS_C, EXP_C, ONE_C = VERMILLION, BLUE, "#000000", "#000000"   # colour rule 4 Dec 2026; one per image amber -> black 5 Dec (too close to vermilion)
NONEXP_C, DS1_C = GREY, "#7fb8d8"        # non-expert raters; DeepSlice single (a lighter shade of DS_C)
LOG_TICKS = (30, 100, 300, 1000, 3000, 10000)
LOG_LABELS = ["30", "100", "300", "1,000", "3,000", "10,000"]


def _rows(name):
    return list(csv.DictReader(open(DATA / name, encoding="utf-8")))


def box(ax, x, values, color, w, seed=0, r=0.14, alpha=0.6, front=False):
    """Jittered points under a box (quartiles, median) with Tukey whiskers on log10 values; returns the page y of the
    highest point drawn (for the bracket above)."""
    f = ax.f
    v = np.asarray(values, float)
    v = v[np.isfinite(v) & (v > 0)]
    lv = np.log10(v)
    rng = np.random.default_rng(seed)
    X = ax.X(x)
    pale = _pale(color, alpha)
    pts = [(xx, ax.Y(yy)) for xx, yy in zip(X + rng.uniform(-0.36 * w, 0.36 * w, len(v)), v)]
    if not front:                                  # front=True (Fig. 6c, 5 Dec): points drawn over the box
        for xx, yy in pts:
            f.circle(xx, yy, r, fill=pale)
    q1, med, q3 = np.percentile(lv, [25, 50, 75])
    lo = 10 ** lv[lv >= q1 - 1.5 * (q3 - q1)].min()
    hi = 10 ** lv[lv <= q3 + 1.5 * (q3 - q1)].max()
    top, bot = ax.Y(10 ** q3), ax.Y(10 ** q1)
    lw, mw = (0.12, 0.25) if front else (0.25, 0.55)  # Fig. 6c (5 Dec): much thinner box lines
    f.rect(X - w / 2, top, w, bot - top, fill="#ffffff", alpha=0.55, stroke=DARK, width=lw)
    f.line(X - w / 2, ax.Y(10 ** med), X + w / 2, ax.Y(10 ** med), DARK, mw)
    f.line(X, top, X, ax.Y(hi), DARK, lw)
    f.line(X, bot, X, ax.Y(lo), DARK, lw)
    if front:
        for xx, yy in pts:
            f.circle(xx, yy, r, fill=pale)
    return ax.Y(v.max())


def _pale(hexc, k):
    """hexc mixed with white: k of the colour (points under a box; Fig.circle has no alpha)."""
    c = [int(hexc[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(255 - (255 - v) * k):02x}" for v in c)


def log_axes(f, x, y, w, h, n, ylim, ylabel="error (µm)", size=5.2, ticks=LOG_TICKS, labels=LOG_LABELS):
    keep = [(t, l) for t, l in zip(ticks, labels) if ylim[0] <= t <= ylim[1]]
    return f.axes(x, y, w, h, (0.4, n + 0.6), ylim, ylog=True, yticks=[t for t, _ in keep],
                  yticklabels=[l for _, l in keep], xticks=list(range(1, n + 1)), xticklabels=[""] * n,
                  ylabel=ylabel, size=size, grid=True)


# ------------------------------------------------------------------------------------------------ Fig. 4c
def fig4c(f, x0, y0):
    """Each route's distance to expert 1 and to expert 2 (user, 4 Nov 2026), so that no route is scored against a
    reference it is part of; the other expert is the experts' disagreement (dashed: its median). Levels of several
    operators are the mean of their distances; DEPTH between the humans and DeepSlice; brackets DEPTH vs each."""
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent / "analysis"))
    from fig_stats import TO_EXPERT, distance_to_experts
    te = distance_to_experts()
    order = [("other expert", EXP_C), ("intermediates", NONEXP_C), ("novices", NONEXP_C), ("DEPTH", DEPTH_C),
             ("DeepSlice single", DS_C), ("DeepSlice ensemble", DS_C)]
    labels = {"other expert": "other expert", "intermediates": "intermediates (2)", "novices": "novices (3)",
              "DEPTH": "DEPTH", "DeepSlice single": "DeepSlice, single", "DeepSlice ensemble": "DeepSlice, ensemble"}
    iD = [n for n, _ in order].index("DEPTH") + 1
    for j, e in enumerate(("expert1", "expert2")):
        ax = log_axes(f, x0 + 12 + j * 46, y0 + 5, 36, 31, len(order), (20, 400000), size=5.2,
                      ylabel="distance (µm)" if j == 0 else "")   # headroom: the brackets stay inside
        f.text(ax.x + ax.w / 2, y0 + 1.6, f"distance to expert {e[-1]}", 5.2, DARK, bold=True, align="center",
               valign="middle")
        ax.hline(float(np.median(te[e]["other expert"])), GREY, 0.25, dash=(3, 2))   # under the boxes
        tops = {}
        for i, (name, col) in enumerate(order, 1):
            tops[i] = box(ax, i, te[e][name], col, 3.6, seed=10 * j + i, r=0.11)
            f.text(ax.X(i) + 0.4, ax.Y(20) + 2.6, labels[name], 4.4, DARK, align="right", valign="middle", rotate=-40)
        st = lambda name: stars(STATS["4c"][f"to expert {e[-1]}, {name}"]["p_holm"])
        g = 0.35
        n = lambda i: [n_ for n_, _ in order][i - 1]
        # levels: DEPTH's neighbours, then the next pair out, then the other expert
        l1 = min(tops[iD - 1], tops[iD], tops[iD + 1])
        bracket(f, ax.X(iD - 1), ax.X(iD) - g, l1, st(n(iD - 1)))
        bracket(f, ax.X(iD) + g, ax.X(iD + 1), l1, st(n(iD + 1)))
        l2 = min(min(tops[i] for i in range(iD - 2, iD + 3)), l1 - 1.4 - 2.3)
        bracket(f, ax.X(iD - 2), ax.X(iD) - g, l2, st(n(iD - 2)))
        bracket(f, ax.X(iD) + g, ax.X(iD + 2), l2, st(n(iD + 2)))
        l3 = min(min(tops.values()), l2 - 1.4 - 2.3)
        bracket(f, ax.X(iD - 3), ax.X(iD) - g, l3, st(n(iD - 3)))


# ------------------------------------------------------------------------------------------------ Fig. 4d
def fig4d(f, x0, y0):
    rows = _rows("per_section_errors_v050.csv")
    regions = [("olfactory_frontal", "olfactory,\nfrontal"), ("forebrain", "forebrain"), ("posterior", "posterior")]
    w = 3.0

    def group(ax, i, sub, st, seed):
        ta = box(ax, i - 0.2, [float(r["err_depth_0_5_0"]) for r in sub], DEPTH_C, w, seed=seed)
        tb = box(ax, i + 0.2, [float(r["err_ds_ensemble_ai"]) for r in sub], DS_C, w, seed=seed + 50)
        stacked(f, [(ax.X(i - 0.2), ax.X(i + 0.2), min(ta, tb), stars(st["p_holm"]))])

    ax = log_axes(f, x0 + 9, y0 + 7, 34, 20, 3, (20, 40000))
    for i, (g, name) in enumerate(regions, 1):
        group(ax, i, [r for r in rows if r["region_group"] == g], STATS["4d_region"][g], i)
        for j, s_ in enumerate(name.split("\n")):
            f.text(ax.X(i), ax.Y(20) + 1.8 + j * 1.8, s_, 4.4, DARK, align="center", valign="middle")
        st = STATS["4d_region"][g]
        f.text(ax.X(i), ax.y - 1.6, f"{st['a_better']}/{st['n']}", 4.4, DARK, bold=True, align="center",
               valign="middle")
    series = sorted(STATS["4d_series"])
    ax = log_axes(f, x0 + 51, y0 + 7, 56, 20, len(series), (20, 40000), ylabel="")
    for i, s_ in enumerate(series, 1):
        group(ax, i, [r for r in rows if r["series_id"] == s_], STATS["4d_series"][s_], 10 + i)
        f.text(ax.X(i), ax.Y(20) + 1.8, s_, 4.4, DARK, align="center", valign="middle")
        st = STATS["4d_series"][s_]
        f.text(ax.X(i), ax.y - 1.6, f"{st['a_better']}/{st['n']}", 4.2, DARK, align="center", valign="middle")
    f.rect(x0 + 9, y0 + 33.4, 2.0, 1.6, fill=DEPTH_C)
    f.text(x0 + 11.8, y0 + 34.2, "DEPTH", 4.6, DARK, valign="middle")
    f.rect(x0 + 27, y0 + 33.4, 2.0, 1.6, fill=DS_C)
    f.text(x0 + 29.8, y0 + 34.2, "DeepSlice 1.2.8, ensemble", 4.6, DARK, valign="middle")
    sg = STATS["4d_series_sign_test"]
    f.text(x0 + 107, y0 + 34.2, "k/n, sections DEPTH placed better; **** P < 0.0001, *** P < 0.001", 4.2, GREY, align="right",
           valign="middle")
    f.text(x0 + 107, y0 + 36.4, f"DEPTH's median lower in {sg['series_depth_better']} of {sg['n_series']} series: "
           f"sign test {p_text(sg['p'])}", 4.2, GREY, align="right", valign="middle")


# ------------------------------------------------------------------------------------------------ Fig. 5b, 5c
TYPES = [("intact", "intact"), ("midline_split", "hemispheres apart"), ("four_piece", "four pieces"),
         ("one_hemisphere", "one hemisphere"), ("fragment", "wedge missing"), ("tears_holes", "tears and holes"),
         ("combined", "apart + tears")]


def fig5b(f, x0, y0):
    rows = _rows("13_depth_0_5_0/item03/damage_per_image.csv")
    ax = log_axes(f, x0 + 14, y0 + 6, 106, 33, len(TYPES), (30, 40000), size=5.5,
                  ticks=(100, 300, 1000, 3000, 10000), labels=["100", "300", "1,000", "3,000", "10,000"])
    for i, (t, name) in enumerate(TYPES, 1):
        sub = [r for r in rows if r["type"] == t]
        ta = box(ax, i - 0.2, [float(r["err_depth_pieces"]) for r in sub], DEPTH_C, 4.2, seed=i)
        tb = box(ax, i + 0.2, [float(r["err_deepslice_single"]) for r in sub], DS_C, 4.2, seed=20 + i)
        stacked(f, [(ax.X(i - 0.2), ax.X(i + 0.2), min(ta, tb), stars(STATS["5b"][t]["p_holm"]))])
        f.text(ax.X(i), ax.Y(30) + 1.0, name, 4.8, DARK, align="right", valign="middle", rotate=-30)
    f.rect(x0 + 82, y0 + 53.1, 2.2, 1.8, fill=DEPTH_C)
    f.text(x0 + 85, y0 + 54.0, "DEPTH (per piece)", 4.8, DARK, valign="middle")
    f.rect(x0 + 104, y0 + 53.1, 2.2, 1.8, fill=DS_C)
    f.text(x0 + 107, y0 + 54.0, "DeepSlice 1.2.8", 4.8, DARK, valign="middle")


def fig5c(f, x0, y0):
    rows = _rows("13_depth_0_5_0/item03/damage_per_image.csv")
    sel = [("midline_split", "apart"), ("four_piece", "four"), ("combined", "apart+tears")]
    ax = log_axes(f, x0 + 12, y0 + 6, 42, 26, len(sel), (30, 40000), ylabel="error (µm)",
                  ticks=(100, 1000, 10000), labels=["100", "1,000", "10,000"])
    for i, (t, name) in enumerate(sel, 1):
        sub = [r for r in rows if r["type"] == t]
        ta = box(ax, i - 0.2, [float(r["err_depth_pieces"]) for r in sub], DEPTH_C, 3.6, seed=i)
        tb = box(ax, i + 0.2, [float(r["err_depth_whole"]) for r in sub], ONE_C, 3.6, seed=30 + i)
        stacked(f, [(ax.X(i - 0.2), ax.X(i + 0.2), min(ta, tb), stars(STATS["5c"][t]["p_holm"]))])
        f.text(ax.X(i), ax.Y(30) + 1.8, name, 4.8, DARK, align="center", valign="middle")
    f.text(x0 + 33, y0 + 40, "vermilion, each piece its own placement; orange, one per image", 4.6, GREY, align="center")
