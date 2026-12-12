"""Fig. 6d (6 Nov 2026; user: "more time panels like CPU time per section with errors info"): time on the mini PC
(AMD Ryzen 5 5500U, 6 cores / 12 threads), every value drawn with its spread -
  DEPTH-slide per slide and DEPTH-section per section, one at a time at full speed (all threads), over the three
  brains' slides (29 Oct, 22 Oct run F, 19 Oct whole brain): C:/FathomScan-tmp/round22/depthtime.py -> timing_depth.json;
  each step after the scan, the 29 Oct brain placed -> 3D by the app (FathomScan a8e3cfa), six replays
  (C:/FathomScan-tmp/round14/run.sh fig6t1..6) -> timing_steps.json.
Copies of both in figures/v9/assets/timing_20261106."""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np

from figlib import DARK, GREY, VERMILLION
BLUE = ORANGE = VERMILLION                 # colour rule 4 Dec 2026: every step here is DEPTH (vermilion)
from figs_v9_boxes import box

ASSETS = Path(__file__).resolve().parent / "figures" / "v9" / "assets" / "timing_20261106"
# the app's progress steps after the scan (its popup's words) and the names drawn
STEPS = [("Reading the sections with DEPTH", "readings loaded"),
         ("Lining the sections up as a series", "series line"),
         ("Fitting each section's pieces to the atlas", "pieces fitted"),
         ("Placing the sections DEPTH w", "placed"),
         ("Checking which sections lie", "face-down check"),
         ("Snapping the atlas outlines", "outline fit"),
         ("Rebuilding the brain in 3D", "3D rebuild")]


def step_times(popup: list) -> dict:
    """{step: seconds} from one replay's popup states (as round14/stages.py)."""
    seq = []
    for t, s in popup:
        s = re.sub(r"[:.]+\s*\d+ of \d+.*|\.\.\..*|\s*\[.*", "", s)
        if not seq or seq[-1][1] != s:
            seq.append((t, s))
    out = {}
    for (t, s), (t2, _) in zip(seq, seq[1:]):
        for key, name in STEPS:
            if s.startswith(key[:28]):
                out[name] = out.get(name, 0.0) + (t2 - t)
    return out


def data():
    d = json.load(open(ASSETS / "timing_depth.json", encoding="utf-8"))
    runs = json.load(open(ASSETS / "timing_steps.json", encoding="utf-8"))
    steps = [step_times(r["popup"]) for r in runs]
    total = [r["done_s"] - next(t for t, s in r["popup"] if s.startswith("Placing the sections in the")) for r in runs]
    return d, steps, total


NONUM = True     # draft 12 (5 Dec 2026): no printed medians above the boxes (legend)


def fig6d(f, x0, y0, w=176.0, h=28.0):
    """Boxes on a log axis; in the figure only the groups, the steps' names and the medians (the PC, the sample
    sizes and the box convention are the legend's)."""
    d, steps, total = data()
    groups = [(("DEPTH-slide",), [r["wall"] for r in d["slides"]], BLUE),
              (("DEPTH-section",), [r["wall"] for r in d["sections"]], BLUE)]
    two = {"readings loaded": ("Readings", "loaded"), "series line": ("Series", "line"),
           "pieces fitted": ("Pieces", "fitted"), "placed": ("Placed",), "face-down check": ("Face-down", "check"),
           "outline fit": ("Outline", "fit"), "3D rebuild": ("3D", "rebuild")}
    groups += [(two[name], [s.get(name, np.nan) for s in steps], ORANGE) for _, name in STEPS]
    groups += [(("Placing", "to 3D"), total, DARK)]
    n = len(groups)
    ticks = (0.1, 0.3, 1, 3, 10, 30, 100)
    labels = ("0.1", "0.3", "1", "3", "10", "30", "100")
    xa, ya = x0 + 12, y0 + 9.5
    ax = f.axes(xa, ya, x0 + w + 2 - xa, h, (0.4, n + 0.6), (0.05, 100), ylog=True, yticks=ticks, yticklabels=labels,
                xticks=list(range(1, n + 1)), xticklabels=[""] * n, ylabel="Time (s)", size=6.0, grid=True)
    for i, (name, vals, c) in enumerate(groups, 1):
        v = np.asarray(vals, float)
        v = v[np.isfinite(v)]
        box(ax, i, v, c, 7.0, seed=i, r=0.22 if len(v) > 20 else 0.35, alpha=0.6, front=True)
        for k, part in enumerate(name):
            f.text(ax.X(i), ya + h + 1.6 + k * 2.6, part, 6.0, DARK, align="center", valign="top")
        if not NONUM:
            f.text(ax.X(i), ya - 1.2, f"{np.median(v):.2g} s" if np.median(v) < 10 else f"{np.median(v):.0f} s",
                   6.0, DARK, align="center", bold=True)
    for a, b, title, c in ((1, 2, "DEPTH during scan", BLUE), (3, n - 1, "DEPTH places, after the scan", ORANGE),
                           (n, n, "Total", DARK)):
        xa_, xb_ = ax.X(a - 0.42), ax.X(b + 0.42)
        f.text((xa_ + xb_) / 2, y0 + 2.6, title, 6.0, DARK, align="center")
        f.line(xa_, y0 + 3.8, xb_, y0 + 3.8, c, 0.5)
    for i in (2, n - 1):
        xs = (ax.X(i) + ax.X(i + 1)) / 2
        f.line(xs, ya, xs, ya + h, GREY, 0.2, dash=(2, 2))
    return 9.5 + h + 7.5
