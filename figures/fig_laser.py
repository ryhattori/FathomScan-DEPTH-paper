"""Figure 2 of the Article: why a reflection autofocus does not follow tissue.

Imported by make_figures.py. Every number is read from benchmark/hl04/*
(experiments/hl04_signal_map.py, hl04_basin_map.py, set_laser_surface_reference.py,
laser_offset_check.py) and analysis/laser_survey.json, against the z-stack
ground truth. Heights are shown relative to the central field's tissue plane
(its ground-truth best plane, 24,264.5 um).
"""
from __future__ import annotations

import csv
import json
import statistics as st
from pathlib import Path

import numpy as np

from figlib import BLUE, DARK, GREEN, GREY, ORANGE, SKY, VERMILLION, colormap

HERE = Path(__file__).resolve().parent
H4 = HERE / "benchmark" / "hl04"
TISSUE = 24264.5            # central field (r09c02) ground-truth best plane, um
SETTLE_V = 0.040            # the focus axis's motion.tracking.settle.tolerance
DOF = 10.0


def _csv(name):
    return list(csv.DictReader(open(H4 / name)))


def _hexrgb(rgb):
    return "#%02x%02x%02x" % tuple(int(v) for v in rgb)


def fig_laser(f):
    ref = json.loads((H4 / "surface_reference.json").read_text())
    # ---- a: the heights that matter, on the focus axis at the central field
    f.label(0, 0, "a")
    ax_x, top, bot, span = 17.0, 6.0, 38.0, 560.0

    def Ya(v):
        return (top + bot) / 2 - v * (bot - top) / (2 * span)
    band = (ref["band_um"][0] - TISSUE, 24010.0 - TISSUE)       # observed limits once referenced on A
    f.rect(ax_x + 0.8, Ya(band[1]), 19, Ya(band[0]) - Ya(band[1]), fill=VERMILLION, alpha=0.08)
    f.text(ax_x + 1.3, Ya(band[0]) - 0.7, "tracking band, referenced on A", 5.0, VERMILLION)
    f.line(ax_x, top, ax_x, bot, DARK, 0.3)
    for t in (-400, -200, 0, 200, 400):
        f.line(ax_x - 0.9, Ya(t), ax_x, Ya(t), DARK, 0.3)
        f.text(ax_x - 1.5, Ya(t), f"{t:g}".replace("-", "−"), 5.2, DARK, align="right", valign="middle")
    f.text(4.5, (top + bot) / 2, "focus height − tissue (µm)", 5.2, DARK, align="center",
           valign="bottom", rotate=-90)
    peak_a, peak_b = -394.5, 460.5          # laser spot sharpest on the camera (map_center_*.csv)
    for v, lab, col, w in ((peak_b, "reflection B", ORANGE, 0.6), (0.0, "tissue", "#2e7d5b", 1.2),
                           (peak_a, "reflection A", VERMILLION, 0.6)):
        f.line(ax_x + 0.8, Ya(v), ax_x + 20, Ya(v), col, w)
        f.text(ax_x + 21.5, Ya(v), lab, 5.0, col, valign="middle", bold=True)
    lock = ref["lock_um"] - TISSUE
    f.arrow(ax_x + 12, Ya(lock), ax_x + 12, Ya(0) + 0.9, DARK, 0.3, 0.8)
    f.circle(ax_x + 12, Ya(lock), 0.5, fill=DARK)
    f.text(ax_x + 13.2, Ya(lock / 2), f"+{ref['offset_um']:.0f} µm", 5.0, DARK, valign="middle")
    f.text(ax_x + 21.5, Ya(peak_a) + 2.4, "laser spot sharp;", 5.0, "#555555", valign="middle")
    f.text(ax_x + 21.5, Ya(peak_a) + 4.2, "lock (dot) + offset", 5.0, "#555555", valign="middle")
    f.text(ax_x + 21.5, Ya(peak_b) + 2.4, "laser spot sharp", 5.0, "#555555", valign="middle")

    # ---- b: the error signal, referenced on the tissue
    f.label(62, 0, "b")
    m = _csv("map_center_r09c02.csv")
    z = np.array([float(r["z_um"]) for r in m]) - TISSUE
    ai = np.array([float(r["ai_V"]) for r in m])
    spot = np.array([float(r["spot_peak"]) for r in m])
    ax = f.axes(72, 5, 46, 30, (-500, 500), (-0.2, 1.1), xticks=[-400, -200, 0, 200, 400],
                yticks=[0, 0.5, 1.0], xlabel="focus height − tissue (µm)",
                ylabel="Laser error signal (V)", size=5.2)
    f.rect(ax.x, ax.Y(SETTLE_V), ax.w, ax.Y(-SETTLE_V) - ax.Y(SETTLE_V), fill=GREEN, alpha=0.18)
    ax.hline(0.0, GREY, 0.25)
    ax.vline(0.0, "#2e7d5b", 0.4)
    ax.plot(z, ai, DARK, 0.45)
    sp = (spot - spot.min()) / (spot.max() - spot.min())
    ax.plot(z, -0.2 + 0.25 * sp, ORANGE, 0.35)
    f.text(ax.X(peak_a), ax.Y(0.09), "A", 5.0, VERMILLION, bold=True, align="center")
    f.text(ax.X(peak_b), ax.Y(0.09), "B", 5.0, ORANGE, bold=True, align="center")
    f.text(ax.X(25), ax.Y(-0.125), "laser spot on camera", 5.0, ORANGE)
    f.text(ax.X(-480), ax.Y(1.03), "referenced on the tissue", 5.0, DARK, bold=True)
    f.text(ax.X(-480), ax.Y(0.93), "±0.04 V: read as in focus", 5.0, "#2e7d5b")

    # ---- c: where one 'focus once' settles, from each start
    f.label(124, 0, "c")
    b = _csv("basin_center_r09c02.csv")
    s0 = np.array([float(r["start_um"]) for r in b]) - TISSUE
    s1 = np.array([float(r["end_um"]) for r in b]) - TISSUE
    fail = np.array([bool(r["error"]) for r in b])
    ax = f.axes(134, 5, 40, 30, (-500, 500), (-550, 150), xticks=[-400, 0, 400],
                yticks=[-500, -250, 0], xlabel="start − tissue (µm)", ylabel="settled − tissue (µm)",
                size=5.2)
    f.rect(ax.x, ax.Y(DOF), ax.w, ax.Y(-DOF) - ax.Y(DOF), fill=GREEN, alpha=0.18)
    for a0, a1, fl in zip(s0, s1, fail):
        if fl:
            X, Y = ax.X(a0), ax.Y(a1)
            f.line(X - 0.7, Y - 0.7, X + 0.7, Y + 0.7, VERMILLION, 0.4)
            f.line(X - 0.7, Y + 0.7, X + 0.7, Y - 0.7, VERMILLION, 0.4)
        else:
            f.circle(ax.X(a0), ax.Y(a1), 0.55, fill=BLUE)
    f.text(ax.X(-480), ax.Y(-405), "× limit fault", 5.0, VERMILLION)

    # ---- d: referenced on reflection A
    f.label(0, 46, "d")
    m2 = _csv("map_center_after_ref.csv")
    z2 = np.array([float(r["z_um"]) for r in m2]) - TISSUE
    ai2 = np.array([float(r["ai_V"]) for r in m2])
    ax = f.axes(10, 51, 46, 30, (-500, -200), (-0.7, 0.3), xticks=[-500, -400, -300, -200],
                yticks=[-0.5, 0, 0.3], xlabel="focus height − tissue (µm)",
                ylabel="Laser error signal (V)", size=5.2)
    f.rect(ax.x, ax.Y(SETTLE_V), ax.w, ax.Y(-SETTLE_V) - ax.Y(SETTLE_V), fill=GREEN, alpha=0.18)
    ax.hline(0.0, GREY, 0.25)
    ax.plot(z2, ai2, DARK, 0.45)
    ax.vline(lock, VERMILLION, 0.4)
    f.arrow(ax.X(lock - 70), ax.Y(-0.55), ax.X(lock - 8), ax.Y(-0.55), VERMILLION, 0.35, 0.8)
    f.text(ax.X(lock - 72), ax.Y(-0.62), "approach from below", 5.0, VERMILLION)
    f.text(ax.X(lock + 4), ax.Y(0.22), f"lock {lock:+.0f} µm".replace("-", "−"), 5.0, VERMILLION, bold=True)
    f.text(ax.X(-490), ax.Y(0.22), "referenced on A", 5.0, DARK, bold=True)

    # ---- e: the lock across the slide
    f.label(62, 46, "e")
    sv = json.loads((HERE / "analysis" / "laser_survey.json").read_text())
    fl = sv["fields"]
    nr = 1 + max(q["row"] for q in fl)
    nc = 1 + max(q["col"] for q in fl)
    x0, y0, cell = 72, 51, 2.05
    lo, hi = -60, 60
    for q in fl:
        x, y = x0 + q["row"] * cell, y0 + q["col"] * cell * 1.35
        if not q["locked"]:
            f.rect(x, y, cell, cell * 1.35, fill="#ffffff", stroke=VERMILLION, width=0.25)
            f.line(x + 0.4, y + 0.4, x + cell - 0.4, y + cell * 1.35 - 0.4, VERMILLION, 0.3)
            f.line(x + 0.4, y + cell * 1.35 - 0.4, x + cell - 0.4, y + 0.4, VERMILLION, 0.3)
            continue
        e = q["error_um"]
        col = "#dddddd" if e is None else _hexrgb(colormap(np.array([e]), lo, hi)[0])
        f.rect(x, y, cell, cell * 1.35, fill=col, stroke="#ffffff", width=0.1)
    hgt = nc * cell * 1.35
    for i in range(40):
        v = lo + (hi - lo) * i / 39
        f.rect(x0 + nr * cell + 1.5, y0 + hgt - (i + 1) * hgt / 40, 1.4, hgt / 40 + 0.02,
               fill=_hexrgb(colormap(np.array([v]), lo, hi)[0]))
    f.text(x0 + nr * cell + 3.3, y0 + 0.6, f"+{hi}", 5.0, DARK, valign="top")
    f.text(x0 + nr * cell + 3.3, y0 + hgt / 2, "0", 5.0, DARK, valign="middle")
    f.text(x0 + nr * cell + 3.3, y0 + hgt, f"{lo} µm".replace("-", "−"), 5.0, DARK)
    s = sv["summary"]
    f.text(x0, y0 + hgt + 3.2, "lock + fixed offset − tissue, per field", 5.0, DARK, bold=True)
    f.text(x0, y0 + hgt + 5.4, f"{s['locked']} of {s['fields']} fields locked (× none); "
           f"lock-to-tissue {s['lock_to_tissue_range_um'][0]:.0f}–{s['lock_to_tissue_range_um'][1]:.0f} µm",
           5.0, "#555555")

    # ---- f: how far from focus, against the image
    f.label(124, 46, "f")
    bench = {r["label"]: r for r in json.loads((HERE / "analysis" / "benchmark_summary.json").read_text())}
    laser_err = [abs(q["error_um"]) for q in fl if q["locked"] and q["error_um"] is not None]
    fs_err = bench["FathomScan"]["brenner"]["abs_err"]
    ax = f.axes(134, 51, 40, 30, (0.3, 300), (0, 1), xticks=[1, 10, 100], yticks=[0, 0.5, 1],
                xlabel="|focus error| (µm)", ylabel="fraction of fields", xlog=True, size=5.2)
    ax.vband(0.3, DOF, GREEN, 0.14)
    ax.step_cdf([max(v, 0.31) for v in fs_err], BLUE, 0.6)
    ax.step_cdf([max(v, 0.31) for v in laser_err], VERMILLION, 0.6)
    f.text(ax.X(0.35), ax.Y(0.93), "FathomScan", 5.0, BLUE, bold=True)
    f.text(ax.X(0.35), ax.Y(0.83), f"median {st.median(fs_err):.1f} µm", 5.0, BLUE)
    f.text(ax.X(32), ax.Y(0.30), "laser lock", 5.0, VERMILLION, bold=True)
    f.text(ax.X(32), ax.Y(0.20), "+ offset", 5.0, VERMILLION, bold=True)
    f.text(ax.X(32), ax.Y(0.10), f"median {st.median(laser_err):.0f} µm", 5.0, VERMILLION)
