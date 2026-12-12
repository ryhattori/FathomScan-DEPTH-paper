"""Draft 10 restyle (13 Nov 2026) of the two reflection-autofocus figures, drawn for Nature Methods.

ed2: "A reflection autofocus does not follow tissue on a slide" (draft-9 Extended Data Fig. 2, panels a-f);
     data and drawing as fig_laser.fig_laser.
ed3: "Where the reflection-referenced autofocus fails, and how its lock drifts" (draft-9 Extended Data Fig. 3,
     panels a-e); data and drawing as fig_laser_ed.fig_laser_ed.
Same data, numbers and panels as the old functions (which are left untouched); 6-pt labels, no notes in the figure.
"""
from __future__ import annotations

import csv
import json
import math
import statistics as st
from pathlib import Path

import numpy as np

from figlib import BLUE, DARK, GREEN, GREY, PURPLE, VERMILLION, colormap

ORANGE = PURPLE   # 5 Dec 2026: amber read too close to vermilion; reflection B, the laser spot and field 2 in purple

HERE = Path(__file__).resolve().parent
H4 = HERE / "benchmark" / "hl04"
TISSUE = 24264.5            # central field ground-truth best plane, um
SETTLE_V = 0.040            # the focus axis's motion.tracking.settle.tolerance
DOF = 10.0
BAND_TOP = 24010.0          # upper limit of the focus axis's tracking band, um
TGREEN = "#2e7d5b"
S = 6.0                     # label size, pt
AW, AH = 42.0, 30.0         # axes size, mm
COLS = (0.0, 60.0, 121.0)   # panel-letter x of the three columns
AXO = 14.0                  # axes left edge, from the panel letter


def _csv(name):
    return list(csv.DictReader(open(H4 / name)))


def _hexrgb(rgb):
    return "#%02x%02x%02x" % tuple(int(v) for v in rgb)


def _cross(f, x, y, col, r=0.7, w=0.4):
    f.line(x - r, y - r, x + r, y + r, col, w)
    f.line(x - r, y + r, x + r, y - r, col, w)


def _settle(f, ax):
    f.rect(ax.x, ax.Y(SETTLE_V), ax.w, ax.Y(-SETTLE_V) - ax.Y(SETTLE_V), fill=GREEN, alpha=0.18)
    ax.hline(0.0, GREY, 0.25)


# ====================================================================== ED2
def ed2(f):
    ref = json.loads((H4 / "surface_reference.json").read_text())
    y1, y2 = 7.0, 55.0          # top of the axes of the two rows
    lock = ref["lock_um"] - TISSUE

    # ---- a: the heights that matter, on the focus axis at the central field
    f.label(COLS[0], 0, "a")
    ax_x, top, bot, span = COLS[0] + AXO, y1, y1 + AH + 3, 560.0

    def Ya(v):
        return (top + bot) / 2 - v * (bot - top) / (2 * span)
    band = (ref["band_um"][0] - TISSUE, BAND_TOP - TISSUE)       # observed limits once referenced on A
    f.rect(ax_x + 0.8, Ya(band[1]), 20, Ya(band[0]) - Ya(band[1]), fill=VERMILLION, alpha=0.10)
    f.line(ax_x, top, ax_x, bot, DARK, 0.3)
    for t in (-400, -200, 0, 200, 400):
        f.line(ax_x - 0.9, Ya(t), ax_x, Ya(t), DARK, 0.3)
        f.text(ax_x - 1.5, Ya(t), f"{t:g}".replace("-", "−"), S, DARK, align="right", valign="middle")
    f.text(ax_x - 9.5, (top + bot) / 2, "Focus height − tissue (µm)", S, DARK, align="center",
           valign="bottom", rotate=-90)
    peak_a, peak_b = -394.5, 460.5          # laser spot sharpest on the camera (map_center_*.csv)
    for v, lab, col, w in ((peak_b, "Reflection B", ORANGE, 0.6), (0.0, "Tissue", TGREEN, 1.2),
                           (peak_a, "Reflection A", VERMILLION, 0.6)):
        f.line(ax_x + 0.8, Ya(v), ax_x + 20.8, Ya(v), col, w)
        f.text(ax_x + 22.3, Ya(v), lab, S, col, valign="middle", bold=True)
    f.arrow(ax_x + 8, Ya(lock), ax_x + 8, Ya(0) + 0.9, DARK, 0.3, 0.8)
    f.circle(ax_x + 8, Ya(lock), 0.5, fill=DARK)
    f.text(ax_x + 9.2, Ya(lock / 2), "Offset", S, DARK, valign="middle")
    f.text(ax_x + 1.8, (Ya(peak_a) + Ya(band[0])) / 2 + 0.25, "Tracking band", S, VERMILLION, valign="middle")

    # ---- b: the error signal, referenced on the tissue
    f.label(COLS[1], 0, "b")
    m = _csv("map_center_r09c02.csv")
    z = np.array([float(r["z_um"]) for r in m]) - TISSUE
    ai = np.array([float(r["ai_V"]) for r in m])
    spot = np.array([float(r["spot_peak"]) for r in m])
    ax = f.axes(COLS[1] + AXO, y1, AW, AH, (-500, 500), (-0.2, 1.1), xticks=[-400, -200, 0, 200, 400],
                yticks=[0, 0.5, 1.0], xlabel="Focus height − tissue (µm)", ylabel="Error signal (V)", size=S)
    _settle(f, ax)
    ax.vline(0.0, TGREEN, 0.4)
    ax.plot(z, ai, DARK, 0.45)
    sp = (spot - spot.min()) / (spot.max() - spot.min())
    ax.plot(z, -0.2 + 0.25 * sp, ORANGE, 0.35)
    f.text(ax.X(peak_a), ax.Y(-0.115), "A", S, VERMILLION, bold=True, align="center", valign="middle")
    f.text(ax.X(peak_b), ax.Y(-0.115), "B", S, ORANGE, bold=True, align="center", valign="middle")
    f.text(ax.X(-135), ax.Y(0.27), "Laser spot", S, ORANGE, align="center", valign="middle")
    f.text(ax.x + 1.2, ax.y - 1.2, "Referenced on tissue", S, DARK)

    # ---- c: where one 'focus once' settles, from each start
    f.label(COLS[2], 0, "c")
    b = _csv("basin_center_r09c02.csv")
    s0 = np.array([float(r["start_um"]) for r in b]) - TISSUE
    s1 = np.array([float(r["end_um"]) for r in b]) - TISSUE
    fail = np.array([bool(r["error"]) for r in b])
    ax = f.axes(COLS[2] + AXO, y1, AW, AH, (-500, 500), (-550, 150), xticks=[-400, -200, 0, 200, 400],
                yticks=[-500, -250, 0], xlabel="Start − tissue (µm)", ylabel="Settled − tissue (µm)", size=S)
    f.rect(ax.x, ax.Y(DOF), ax.w, ax.Y(-DOF) - ax.Y(DOF), fill=GREEN, alpha=0.18)
    for a0, a1, fl in zip(s0, s1, fail):
        if fl:
            _cross(f, ax.X(a0), ax.Y(a1), VERMILLION)
        else:
            f.circle(ax.X(a0), ax.Y(a1), 0.55, fill=BLUE)
    kx, ky = ax.X(120), ax.Y(-330)
    f.circle(kx, ky, 0.55, fill=BLUE)
    f.text(kx + 1.8, ky, "Settled", S, DARK, valign="middle")
    _cross(f, kx, ky + 3.2, VERMILLION)
    f.text(kx + 1.8, ky + 3.2, "Limit fault", S, DARK, valign="middle")

    # ---- d: referenced on reflection A
    f.label(COLS[0], y2 - 7, "d")
    m2 = _csv("map_center_after_ref.csv")
    z2 = np.array([float(r["z_um"]) for r in m2]) - TISSUE
    ai2 = np.array([float(r["ai_V"]) for r in m2])
    ax = f.axes(COLS[0] + AXO, y2, AW, AH, (-500, -200), (-0.7, 0.3), xticks=[-500, -400, -300, -200],
                yticks=[-0.5, 0, 0.3], xlabel="Focus height − tissue (µm)", ylabel="Error signal (V)", size=S)
    _settle(f, ax)
    ax.plot(z2, ai2, DARK, 0.45)
    ax.vline(lock, VERMILLION, 0.4)
    f.text(ax.X(lock) - 1.0, ax.Y(-0.62), "Lock", S, VERMILLION, bold=True,
           align="right", valign="middle")
    f.text(ax.x + 1.2, ax.y - 1.2, "Referenced on reflection A", S, DARK)

    # ---- e: the lock across the slide
    f.label(COLS[1], y2 - 7, "e")
    sv = json.loads((HERE / "analysis" / "laser_survey.json").read_text())
    fl = sv["fields"]
    nr = 1 + max(q["row"] for q in fl)
    nc = 1 + max(q["col"] for q in fl)
    x0 = COLS[1] + 7.0
    cw = 42.0 / nr
    chh = cw * 1.35
    y0 = y2 + (AH - nc * chh) / 2
    lo, hi = -60, 60
    for q in fl:
        x, y = x0 + q["row"] * cw, y0 + q["col"] * chh
        if not q["locked"]:
            f.rect(x, y, cw, chh, fill="#ffffff", stroke=VERMILLION, width=0.25)
            f.line(x + 0.45, y + 0.45, x + cw - 0.45, y + chh - 0.45, VERMILLION, 0.3)
            f.line(x + 0.45, y + chh - 0.45, x + cw - 0.45, y + 0.45, VERMILLION, 0.3)
            continue
        e = q["error_um"]
        col = "#dddddd" if e is None else _hexrgb(colormap(np.array([e]), lo, hi)[0])
        f.rect(x, y, cw, chh, fill=col, stroke="#ffffff", width=0.1)
    hgt = nc * chh
    cx = x0 + nr * cw + 1.5
    for i in range(40):
        v = lo + (hi - lo) * i / 39
        f.rect(cx, y0 + hgt - (i + 1) * hgt / 40, 1.5, hgt / 40 + 0.02,
               fill=_hexrgb(colormap(np.array([v]), lo, hi)[0]))
    f.text(cx + 2.1, y0, f"+{hi}", S, DARK, valign="top")
    f.text(cx + 2.1, y0 + hgt / 2, "0", S, DARK, valign="middle")
    f.text(cx + 2.1, y0 + hgt, f"{lo}".replace("-", "−"), S, DARK, valign="bottom")
    f.text(x0, y0 - 1.4, "Lock + offset − tissue (µm)", S, DARK)

    # ---- f: how far from focus, against the image
    f.label(COLS[2], y2 - 7, "f")
    bench = {r["label"]: r for r in json.loads((HERE / "analysis" / "benchmark_summary.json").read_text())}
    laser_err = [abs(q["error_um"]) for q in fl if q["locked"] and q["error_um"] is not None]
    fs_err = bench["FathomScan"]["brenner"]["abs_err"]
    ax = f.axes(COLS[2] + AXO, y2, AW, AH, (0.3, 300), (0, 1), xticks=[1, 10, 100], yticks=[0, 0.5, 1],
                xlabel="|Focus error| (µm)", ylabel="Fraction of fields", xlog=True, size=S)
    ax.vband(0.3, DOF, GREEN, 0.14)
    ax.step_cdf([max(v, 0.31) for v in fs_err], BLUE, 0.6)
    ax.step_cdf([max(v, 0.31) for v in laser_err], VERMILLION, 0.6)
    f.text(ax.X(0.35), ax.Y(0.92), "FathomScan", S, BLUE, bold=True)
    f.text(ax.x + ax.w - 0.3, ax.Y(0.19), "Lock + offset", S, VERMILLION, bold=True, align="right")


# ====================================================================== ED3
def ed3(f):
    truth = {(q["row"], q["col"]): q
             for q in json.loads((HERE / "benchmark" / "truth_385.json").read_text())["fields"]}
    y1, h1 = 6.0, 32.0
    # ---- a: the corner field has no zero crossing near the tissue
    f.label(COLS[0], 0, "a")
    rows = _csv("map_r18c05.csv") + _csv("map_r18c05_high.csv")
    t = truth[(18, 5)]["best"]["brenner"]
    z = np.array([float(r["z_um"]) for r in rows]) - t
    ai = np.array([float(r["ai_V"]) for r in rows])
    o = np.argsort(z)
    ax = f.axes(COLS[0] + AXO, y1, AW, h1, (-560, 460), (-1.0, 0.6), xticks=[-400, 0, 400],
                yticks=[-1.0, -0.5, 0, 0.5], xlabel="Focus height − tissue (µm)", ylabel="Error signal (V)",
                size=S)
    _settle(f, ax)
    ax.vline(0.0, TGREEN, 0.4)
    band = (23764.5 - t, BAND_TOP - t)
    ax.vband(band[0], band[1], VERMILLION, 0.10)
    ax.plot(z[o], ai[o], DARK, 0.45)
    f.text(ax.X(band[0]) + 0.7, ax.y + 0.3, "Tracking", S, VERMILLION, valign="top")
    f.text(ax.X(band[0]) + 0.7, ax.y + 2.9, "band", S, VERMILLION, valign="top")
    f.text(ax.X(0) + 0.9, ax.y + 0.3, "Tissue", S, TGREEN, valign="top")

    # ---- b: retries from other starting heights
    f.label(COLS[1], 0, "b")
    ax = f.axes(COLS[1] + AXO + 2, y1, AW - 2, h1, (23760, 24020), (23760, 24020), xticks=[23800, 23900, 24000],
                yticks=[23800, 23900, 24000], xlabel="Start height (µm)", ylabel="Settled height (µm)", size=S)
    ax.plot([23760, 24020], [23760, 24020], GREY, 0.3, dash=(2, 1.5))
    for name, col in (("retry_r08c03.csv", BLUE), ("retry_r18c02.csv", ORANGE)):
        for r in _csv(name):
            s0, s1 = float(r["start_um"]), float(r["end_um"])
            if r["error"]:
                _cross(f, ax.X(s0), ax.Y(s1), col, 0.8)
            else:
                f.circle(ax.X(s0), ax.Y(s1), 0.6, fill=col)
    kx = ax.X(23925)
    for k, (lab, col) in enumerate((("Field 1", BLUE), ("Field 2", ORANGE))):
        ky = ax.Y(23850) + 3.0 * k
        f.rect(kx, ky - 0.8, 1.6, 1.6, fill=col)
        f.text(kx + 2.6, ky, lab, S, DARK, valign="middle")

    # ---- c: lock height against tissue height
    f.label(COLS[2], 0, "c")
    sv = json.loads((H4 / "lock_survey_all.json").read_text())
    locks, tis, bad = [], [], []
    for q in sv["fields"]:
        tq = truth[tuple(q["field"])]
        if q["error"]:
            bad.append(tq["best"]["brenner"])
            continue
        locks.append(q["lock_um"])
        tis.append(tq["best"]["brenner"])
    xlo = 10 * math.floor(min(tis + bad) / 10) - 10
    xhi = 10 * math.ceil(max(tis + bad) / 10) + 10
    ylo = 50 * math.floor((min(locks) - 10) / 50)
    ax = f.axes(COLS[2] + AXO, y1, AW, h1, (xlo, xhi), (ylo, BAND_TOP + 25),
                xticks=[v for v in range(24200, 24400, 50) if xlo <= v <= xhi],
                yticks=[v for v in range(23700, 24100, 100) if ylo <= v <= BAND_TOP],
                xlabel="Tissue best plane (µm)", ylabel="Laser lock (µm)", size=S)
    ax.scatter(tis, locks, BLUE, 0.45, 0.85)
    off = sv["offset_um"]
    ax.plot([xlo, xhi], [xlo - off, xhi - off], GREY, 0.3, dash=(2, 1.5))
    for b in bad:
        _cross(f, ax.X(b), ax.Y(BAND_TOP), VERMILLION, 0.8)
    r = np.corrcoef(tis, locks)[0, 1]
    # no printed r (5 Dec 2026: no numbers in the figures)

    # ---- d: the central field's lock through the day;  e: its error signal, morning and afternoon
    y2 = y1 + h1 + 16.0
    _lock_history(f, COLS[0], y2)
    _signal_am_pm(f, COLS[2], y2)


def _lock_history(f, x0, y2):
    f.label(x0, y2 - 6, "d")
    hist = json.loads((HERE / "analysis" / "lock_history.json").read_text())["points"]
    lo, hi = 23850.0, 23905.0
    spans = [((11.65, 12.30), "Morning"), ((14.98, 15.92), "Afternoon")]
    widths = [38.0, 57.0]
    colours = {"reference": GREY, "check": DARK, "survey": DARK,
               "Micro-Manager, laser on": BLUE, "Micro-Manager, laser off": VERMILLION}
    ticks = (11.75, 12.0, 12.25, 15.0, 15.25, 15.5, 15.75)
    xs = x0 + AXO
    for k, ((a, b), name) in enumerate(spans):
        ax = f.axes(xs, y2, widths[k], 30, (a, b), (lo, hi + 8),
                    xticks=[t for t in ticks if a <= t <= b],
                    xticklabels=[f"{int(t):d}:{int(round(60 * (t % 1))):02d}" for t in ticks if a <= t <= b],
                    yticks=[23850, 23875, 23900] if k == 0 else [],
                    ylabel="Lock height (µm)" if k == 0 else "", size=S, frame="L" if k == 0 else "")
        if k == 1:
            f.line(ax.x, ax.y + ax.h, ax.x + ax.w, ax.y + ax.h, DARK, 0.3)
        for p in hist:
            if not a <= p["hour"] <= b:
                continue
            col = colours.get(p["source"], DARK)
            if p["lock_um"] is None:
                _cross(f, ax.X(p["hour"]), ax.Y(hi + 5), VERMILLION, 0.7, 0.4)
            else:
                f.circle(ax.X(p["hour"]), ax.Y(p["lock_um"]), 0.6, fill=col)
        f.text(ax.x + ax.w / 2, y2 - 1.2, name, S, DARK, align="center")
        xs += widths[k] + 4
    right = x0 + AXO + sum(widths) + 4
    f.text((x0 + AXO + right) / 2, y2 + 30 + 4.8, "Time of day", S, DARK, align="center", valign="top")
    # colour key, one row under the axis
    lx, ly = x0 + AXO, y2 + 30 + 11.5
    for name, col in (("Reference", GREY), ("Check or survey", DARK), ("Micro-Manager, laser on", BLUE),
                      ("Micro-Manager, laser off", VERMILLION)):
        f.circle(lx + 0.7, ly, 0.6, fill=col)
        f.text(lx + 2.2, ly, name, S, DARK, valign="middle")
        lx += 2.2 + f.text_width(name, S) + 3.5
    _cross(f, lx + 0.7, ly, VERMILLION, 0.7, 0.4)
    f.text(lx + 2.2, ly, "No lock", S, DARK, valign="middle")


def _signal_am_pm(f, x0, y2):
    f.label(x0, y2 - 6, "e")
    ax = f.axes(x0 + AXO, y2, AW - 2, 30, (23770, 24010), (-0.8, 0.2), xticks=[23800, 23900, 24000],
                yticks=[-0.8, -0.4, 0, 0.2], xlabel="Focus height (µm)", ylabel="Error signal (V)", size=S)
    _settle(f, ax)
    for name, col, lab, yl in (("map_center_after_ref.csv", DARK, "Morning", 0.115),
                               ("map_center_afternoon.csv", VERMILLION, "Afternoon", -0.66)):
        rows = _csv(name)
        z = np.array([float(r["z_um"]) for r in rows])
        v = np.array([float(r["ai_V"]) for r in rows])
        o = np.argsort(z)
        keep = (z[o] >= 23770) & (z[o] <= 24010)
        ax.plot(z[o][keep], v[o][keep], col, 0.45)
        f.text(ax.X(23925), ax.Y(yl), lab, S, col, bold=True, align="center")
