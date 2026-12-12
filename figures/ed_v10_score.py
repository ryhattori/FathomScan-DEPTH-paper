"""Draft 10 restyle (13 Nov 2026) of "How the focus score decides where a sweep lands" (draft-9 Extended Data
Fig. 5, panels a-d), drawn for Nature Methods. Data and drawing as fig_focus_score.fig_focus_score (left untouched):
figures/assets/focus_examples.npz/.json, analysis/focus_blocks.json, ab_focus_errors.json,
focus_score_eval_release.json / focus_score_eval_dev.json. 6-pt labels, no notes inside the figure.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from figlib import BLUE, DARK, VERMILLION

HERE = Path(__file__).resolve().parent
A = HERE / "analysis"
ASSETS = HERE / "figures" / "assets"
UM_PER_PX = 1.69
OLD, NEW = VERMILLION, BLUE
S = 6.0


def _rgb(a):
    return np.stack([a] * 3, -1)


def ed5(f):
    # ---- a: three tissue-edge fields at the two planes
    f.label(0, 0, "a")
    crops = np.load(ASSETS / "focus_examples.npz")
    info = json.loads((ASSETS / "focus_examples.json").read_text())
    s, gap, x0, y0 = 26.0, 1.5, 6.0, 7.0
    for j, e in enumerate(info):
        x = x0 + j * (s + gap)
        for i, key in enumerate(("old", "cons")):
            f.image(x, y0 + i * (s + gap), s, s, _rgb(crops[f"{e['field']}_{key}"]))
        f.text(x + s / 2, y0 - 1.3, f"{e['old_minus_consensus_um']:+.0f} µm apart", S, DARK, align="center")
    for i, (name, col) in enumerate((("Earlier score", OLD), ("Consensus", NEW))):
        f.text(x0 - 1.2, y0 + i * (s + gap) + s / 2, name, S, col, bold=True, align="center", valign="bottom",
               rotate=-90)
    f.scalebar(x0 + s - 1.2, y0 + s - 1.6, 200 / UM_PER_PX * s / 400, "200 µm", size=S)
    a_bot = y0 + 2 * s + gap

    # ---- b: which blocks the median followed
    f.label(96, 0, "b")
    bl = json.loads((A / "focus_blocks.json").read_text())
    ex = bl["example"]
    top = max(17000, max(ex["brightness"]) * 1.06)
    xt = [t for t in (4000, 8000, 12000, 16000, 20000, 24000) if t <= top]
    ax = f.axes(112, y0, 64, a_bot - y0 - 7.0, (2500, top), (-45, 50), xticks=xt,
                xticklabels=[f"{t:,}" for t in xt], yticks=[-40, -20, 0, 20, 40],
                xlabel="Block brightness (counts)", ylabel="Block's best plane (µm)", size=S)
    f.rect(ax.x, ax.Y(10), ax.w, ax.Y(-10) - ax.Y(10), fill=NEW, alpha=0.10)
    ax.scatter(ex["brightness"], ex["own_best_um"], DARK, 0.5, 0.7)
    ax.hline(0, NEW, 0.3)
    old = next(e for e in info if e["field"] == ex["field"])["old_minus_consensus_um"]
    ax.hline(old, OLD, 0.35)
    f.text(ax.x + ax.w - 0.5, ax.Y(old) - 1.0, f"Earlier score, {old:+.0f} µm", S, OLD, align="right")
    f.text(ax.x + ax.w - 0.5, ax.Y(-10) + 2.9, "Consensus ± depth of field", S, NEW, align="right")

    # ---- c: the saved stacks
    y2 = a_bot + 14.0
    f.label(0, y2 - 8, "c")
    rel = json.loads((A / "focus_score_eval_release.json").read_text())["summary"]["current"]
    dev = json.loads((A / "focus_score_eval_dev.json").read_text())["summary"]["current"]
    cats = [("Whole stack", "stack_within_dof", None), ("Verify sweep", "verify", "within_dof"),
            ("Full sweep", "full", "within_dof"), ("Verify from\nearlier plane", "verify_at_imaged", "within_dof")]
    h2 = 32.0
    ax = f.axes(14, y2, 76, h2, (0, 4), (0, 100), xticks=[], yticks=[0, 25, 50, 75, 100],
                ylabel="Fields within depth of field (%)", size=S)
    bw = ax.X(0.3) - ax.X(0)
    for i, (name, k1, k2) in enumerate(cats):
        for j, (src, col) in enumerate(((rel, OLD), (dev, NEW))):
            v = 100 * (src[k1] if k2 is None else src[k1][k2])
            x = ax.X(i + 0.19 + j * 0.32)
            f.rect(x, ax.Y(v), bw, ax.Y(0) - ax.Y(v), fill=col, alpha=0.85)
            f.text(x + bw / 2, ax.Y(v) - 0.7, f"{v:.0f}", S, DARK, align="center", valign="bottom")
        for k, line in enumerate(name.split("\n")):
            f.text(ax.X(i + 0.5), ax.y + ax.h + 1.2 + 2.6 * k, line, S, DARK, align="center", valign="top")
    kx = ax.x + 2
    for name, col in (("Earlier score (median block)", OLD), ("Current score (pooled)", NEW)):
        f.rect(kx, ax.y - 6.6, 2.4, 1.8, fill=col, alpha=0.85)
        f.text(kx + 3.4, ax.y - 5.7, name, S, DARK, valign="middle")
        kx += 3.4 + f.text_width(name, S) + 5

    # ---- d: on the microscope
    f.label(96, y2 - 8, "d")
    ab = json.loads((A / "ab_focus_errors.json").read_text())
    ax = f.axes(112, y2, 64, h2, (0, 60), (0, 1), xticks=[0, 10, 20, 30, 40, 50, 60],
                yticks=[0, 0.5, 1], yticklabels=["0", "0.5", "1"],
                xlabel="|Imaging height − ground truth| (µm)", ylabel="Fraction of fields", size=S)
    ax.vband(0, 10, NEW, 0.10)
    tx, ty = ax.X(26), ax.Y(0.52)
    f.text(tx + 21, ty - 3.0, "Median", S, DARK, align="right")
    f.text(tx + 34, ty - 3.0, "In focus", S, DARK, align="right")
    for k, (arm, col, name) in enumerate((("release", OLD, "Earlier"), ("pooled", NEW, "Current"))):
        e = [x["err"] for x in ab[arm]]
        ax.step_cdf(e, col, 0.6, xmax=60)
        inside = 100 * np.mean(np.array(e) <= 10)
        y = ty + 3.0 * k
        f.text(tx, y, name, S, col, bold=True)
        f.text(tx + 21, y, f"{np.median(e):.1f} µm", S, col, align="right")
        f.text(tx + 34, y, f"{inside:.0f}%", S, col, align="right")
