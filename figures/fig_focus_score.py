"""Extended Data Fig. 5: how the focus score decides where a sweep lands.

Imported by make_figures.py. Reads figures/assets/focus_examples.npz/.json,
analysis/focus_blocks.json and analysis/ab_focus_errors.json
(analysis/focus_score_figure.py), and analysis/focus_score_eval_release.json /
focus_score_eval_dev.json (analysis/focus_score_eval.py).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from figlib import BLUE, DARK, GREY, VERMILLION

HERE = Path(__file__).resolve().parent
A = HERE / "analysis"
ASSETS = HERE / "figures" / "assets"
UM_PER_PX = 1.69
OLD, NEW = VERMILLION, BLUE


def _rgb(a):
    return np.stack([a] * 3, -1)


def fig_focus_score(f):
    # ---- a: three tissue-edge fields at the two planes
    f.label(0, 0, "a")
    crops = np.load(ASSETS / "focus_examples.npz")
    info = json.loads((ASSETS / "focus_examples.json").read_text())
    s, gap, x0, y0 = 27.0, 2.0, 14.0, 4.0
    for j, e in enumerate(info):
        x = x0 + j * (s + gap)
        for i, (key, name) in enumerate((("old", "earlier score"), ("cons", "consensus"))):
            y = y0 + i * (s + 4.0)
            f.image(x, y, s, s, _rgb(crops[f"{e['field']}_{key}"]))
            if j == 0:
                f.text(x0 - 1.5, y + s / 2, name, 5.2, OLD if key == "old" else NEW, align="right",
                       valign="middle", bold=True)
        f.text(x + s / 2, y0 + 2 * s + 4.0 + 3.0, f"{e['field']}: {e['old_minus_consensus_um']:+.0f} µm apart",
               5.0, DARK, align="center")
    f.scalebar(x0 + s - 1.2, y0 + s - 1.6, 200 / UM_PER_PX * s / 400, "200 µm")

    # ---- b: which blocks the median followed
    f.label(104, 0, "b")
    bl = json.loads((A / "focus_blocks.json").read_text())
    ex = bl["example"]
    top = max(ex["brightness"]) * 1.06
    ax = f.axes(118, 4, 58, 44, (2500, max(17000, top)), (-45, 50), xticks=[t for t in (4000, 8000, 12000, 16000, 20000) if t <= max(17000, top)],
                xticklabels=[f"{t:,}" for t in (4000, 8000, 12000, 16000, 20000) if t <= max(17000, top)], yticks=[-40, -20, 0, 20, 40],
                xlabel="block brightness (counts)", ylabel="block's own best plane (µm)", size=5.2)
    f.rect(ax.x, ax.Y(10), ax.w, ax.Y(-10) - ax.Y(10), fill=NEW, alpha=0.10)
    ax.scatter(ex["brightness"], ex["own_best_um"], DARK, 0.45, 0.7)
    ax.hline(0, NEW, 0.3)
    old = next(e for e in info if e["field"] == ex["field"])["old_minus_consensus_um"]
    ax.hline(old, OLD, 0.35)
    f.text(ax.x + ax.w - 0.5, ax.Y(old) - 1.0, f"earlier score's peak, {old:+.0f} µm", 5.0, OLD, align="right")
    f.text(ax.X(7000), ax.Y(-10) + 2.6, "consensus plane ± depth of field", 5.0, NEW)
    t = bl["tercile_own_best_um"]
    f.text(ax.x + 1, ax.y + 2.5, f"{ex['field']}, {len(ex['brightness'])} specimen blocks", 5.0, DARK)
    med = {k: float(np.median(v)) for k, v in t.items()}
    f.text(ax.x - 14, ax.y + ax.h + 9.5,
           f"All {bl['missed_fields']} fields the earlier score missed: the dim, middle and bright third",
           5.0, "#444444")
    f.text(ax.x - 14, ax.y + ax.h + 11.8,
           f"of their blocks peak {med['dim']:+.0f}, {med['middle']:+.0f} and {med['bright']:+.0f} µm from "
           f"the consensus (medians over fields).", 5.0, "#444444")

    # ---- c: the saved stacks
    f.label(0, 72, "c")
    rel = json.loads((A / "focus_score_eval_release.json").read_text())["summary"]["current"]
    dev = json.loads((A / "focus_score_eval_dev.json").read_text())["summary"]["current"]
    cats = [("whole stack", "stack_within_dof", None), ("verify sweep", "verify", "within_dof"),
            ("full sweep", "full", "within_dof"), ("verify from the\nearlier plane", "verify_at_imaged", "within_dof")]
    ax = f.axes(16, 78, 80, 34, (0, 4), (0, 100), xticks=[], yticks=[0, 25, 50, 75, 100],
                ylabel="% within depth of field", size=5.2)
    for i, (name, k1, k2) in enumerate(cats):
        for j, (src, col) in enumerate(((rel, OLD), (dev, NEW))):
            v = 100 * (src[k1] if k2 is None else src[k1][k2])
            x = ax.X(i + 0.18 + j * 0.32)
            f.rect(x, ax.Y(v), ax.X(0.3) - ax.X(0), ax.Y(0) - ax.Y(v), fill=col, alpha=0.85)
            f.text(x + (ax.X(0.3) - ax.X(0)) / 2, ax.Y(v) - 0.8, f"{v:.0f}", 5.0, DARK, align="center",
                   valign="bottom")
        for k, line in enumerate(name.split("\n")):
            f.text(ax.X(i + 0.5), ax.y + ax.h + 2.6 + 2.2 * k, line, 5.0, DARK, align="center")
    f.rect(ax.x + 2, ax.y - 6.5, 3, 2, fill=OLD)
    f.text(ax.x + 6, ax.y - 5.0, "median block (earlier)", 5.0)
    f.rect(ax.x + 36, ax.y - 6.5, 3, 2, fill=NEW)
    f.text(ax.x + 40, ax.y - 5.0, "pooled (current)", 5.0)

    # ---- d: on the microscope
    f.label(104, 72, "d")
    ab = json.loads((A / "ab_focus_errors.json").read_text())
    ax = f.axes(118, 78, 58, 34, (0, 60), (0, 1), xticks=[0, 10, 20, 30, 40, 50, 60],
                yticks=[0, 0.5, 1], yticklabels=["0", "0.5", "1"],
                xlabel="|imaging height − ground truth| (µm)", ylabel="fraction of fields", size=5.2)
    ax.vband(0, 10, NEW, 0.10)
    for arm, col, name in (("release", OLD, "earlier"), ("pooled", NEW, "current")):
        e = [x["err"] for x in ab[arm]]
        ax.step_cdf(e, col, 0.6, xmax=60)
        inside = 100 * np.mean(np.array(e) <= 10)
        f.text(ax.X(27), ax.Y(0.35 if arm == "release" else 0.2),
               f"{name}: median {np.median(e):.1f} µm, {inside:.0f}% in focus", 5.0, col)
    f.text(ax.X(27), ax.Y(0.05), "3 + 3 runs interleaved, 324 fields each", 5.0, "#444444")
