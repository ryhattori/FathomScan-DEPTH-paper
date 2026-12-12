"""Extended Data figure: where the reflection-referenced laser autofocus fails, and why.

Imported by make_figures.py. Reads benchmark/hl04/map_r18c05*.csv, retry_*.csv,
lock_survey_all.json and the ground truth.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

from figlib import BLUE, DARK, GREEN, GREY, ORANGE, VERMILLION

HERE = Path(__file__).resolve().parent
H4 = HERE / "benchmark" / "hl04"
SETTLE_V = 0.040
BAND_TOP = 24010.0          # upper limit of the focus axis's tracking band, um


def _csv(name):
    return list(csv.DictReader(open(H4 / name)))


def _cross(f, x, y, col, r=0.8, w=0.4):
    f.line(x - r, y - r, x + r, y + r, col, w)
    f.line(x - r, y + r, x + r, y - r, col, w)


def fig_laser_ed(f):
    truth = {(q["row"], q["col"]): q for q in json.loads((HERE / "benchmark" / "truth_385.json").read_text())["fields"]}
    # ---- a: the corner field has no zero crossing near the tissue
    f.label(0, 0, "a")
    rows = _csv("map_r18c05.csv") + _csv("map_r18c05_high.csv")
    t = truth[(18, 5)]["best"]["brenner"]
    z = np.array([float(r["z_um"]) for r in rows]) - t
    ai = np.array([float(r["ai_V"]) for r in rows])
    o = np.argsort(z)
    ax = f.axes(11, 5, 46, 34, (-560, 460), (-1.0, 0.6), xticks=[-400, 0, 400],
                yticks=[-1.0, -0.5, 0, 0.5], xlabel="focus height − tissue (µm)",
                ylabel="Laser error signal (V)", size=5.2)
    f.rect(ax.x, ax.Y(SETTLE_V), ax.w, ax.Y(-SETTLE_V) - ax.Y(SETTLE_V), fill=GREEN, alpha=0.18)
    ax.hline(0.0, GREY, 0.25)
    ax.vline(0.0, "#2e7d5b", 0.4)
    ax.plot(z[o], ai[o], DARK, 0.45)
    band = (23764.5 - t, BAND_TOP - t)
    ax.vband(band[0], band[1], VERMILLION, 0.08)
    f.text(ax.X(band[0]) + 0.6, ax.Y(0.52), "tracking", 5.0, VERMILLION)
    f.text(ax.X(band[0]) + 0.6, ax.Y(0.42), "band", 5.0, VERMILLION)
    f.text(ax.X(10), ax.Y(0.52), "tissue", 5.0, "#2e7d5b")

    # ---- b: retries from other starting heights
    f.label(62, 0, "b")
    ax = f.axes(73, 5, 40, 34, (23760, 24020), (23760, 24020), xticks=[23800, 23900, 24000],
                yticks=[23800, 23900, 24000], xlabel="start (µm)", ylabel="settled (µm)", size=5.2)
    ax.plot([23760, 24020], [23760, 24020], GREY, 0.3, dash=(2, 1.5))
    for name, col in (("retry_r08c03.csv", BLUE), ("retry_r18c02.csv", ORANGE)):
        for r in _csv(name):
            s0, s1 = float(r["start_um"]), float(r["end_um"])
            if r["error"]:
                _cross(f, ax.X(s0), ax.Y(s1), col)
            else:
                f.circle(ax.X(s0), ax.Y(s1), 0.6, fill=col)
    f.text(ax.X(23920), ax.Y(23830), "r08c03", 5.0, BLUE, bold=True)
    f.text(ax.X(23920), ax.Y(23795), "r18c02", 5.0, ORANGE, bold=True)

    # ---- c: lock height against tissue height
    f.label(122, 0, "c")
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
    ax = f.axes(134, 5, 44, 34, (xlo, xhi), (ylo, BAND_TOP + 25),
                xticks=[v for v in range(24200, 24400, 50) if xlo <= v <= xhi],
                yticks=[v for v in range(23700, 24100, 100) if ylo <= v <= BAND_TOP],
                xlabel="tissue best plane (µm)", ylabel="laser lock (µm)", size=5.2)
    ax.scatter(tis, locks, BLUE, 0.45, 0.85)
    off = sv["offset_um"]
    ax.plot([xlo, xhi], [xlo - off, xhi - off], GREY, 0.3, dash=(2, 1.5))
    for b in bad:
        _cross(f, ax.X(b), ax.Y(BAND_TOP), VERMILLION)
    r = np.corrcoef(tis, locks)[0, 1]
    f.text(ax.X(xhi) - 1, ax.Y(ylo) - 1.5, f"n = {len(locks)} locked; r = {r:.2f}", 5.0, DARK, align="right")

    # ---- d: the central field's lock through the day
    _lock_history(f, 0, 55)
    # ---- e: its error signal in the morning and the afternoon
    _signal_am_pm(f, 122, 55)



def _lock_history(f, x0, y0):
    f.label(x0, y0, "d")
    hist = json.loads((HERE / "analysis" / "lock_history.json").read_text())["points"]
    lo, hi = 23850.0, 23905.0
    spans = [((11.65, 12.30), "morning", 11.66), ((14.98, 15.92), "afternoon", 15.0)]
    widths = [40.0, 58.0]
    colours = {"reference": GREY, "check": DARK, "survey": DARK,
               "Micro-Manager, laser on": BLUE, "Micro-Manager, laser off": VERMILLION}
    xs = x0 + 12
    for k, ((a, b), name, t0) in enumerate(spans):
        ax = f.axes(xs, y0 + 6, widths[k], 30, (a, b), (lo, hi + 8),
                    xticks=[t for t in (11.75, 12.0, 12.25, 15.0, 15.25, 15.5, 15.75) if a <= t <= b],
                    xticklabels=[f"{int(t):d}:{int(round(60 * (t % 1))):02d}"
                                 for t in (11.75, 12.0, 12.25, 15.0, 15.25, 15.5, 15.75) if a <= t <= b],
                    yticks=[23850, 23875, 23900] if k == 0 else [],
                    ylabel="lock at r09c02 (µm)" if k == 0 else "", size=5.0,
                    frame="L" if k == 0 else "")
        if k == 1:
            f.line(ax.x, ax.y + ax.h, ax.x + ax.w, ax.y + ax.h, DARK, 0.3)
        for p in hist:
            if not a <= p["hour"] <= b:
                continue
            col = colours.get(p["source"], DARK)
            if p["lock_um"] is None:
                _cross(f, ax.X(p["hour"]), ax.Y(hi + 5), VERMILLION, 0.6, 0.35)
            else:
                f.circle(ax.X(p["hour"]), ax.Y(p["lock_um"]), 0.55, fill=col)
        f.text(ax.x + ax.w / 2, y0 + 3.6, name, 5.0, "#555555", align="center")
        xs += widths[k] + 4
    f.text(x0 + 12 + 40 + 4 + 58, y0 + 6 + 30 * 3 / 63 + 1.0, "× no lock", 5.0, VERMILLION, align="right")
    lx, ly = x0 + 12, y0 + 45
    for name, col in (("reference", GREY), ("check / survey", DARK), ("Micro-Manager, laser on", BLUE),
                      ("Micro-Manager, laser off", VERMILLION)):
        f.circle(lx + 0.8, ly - 0.6, 0.55, fill=col)
        f.text(lx + 2.2, ly, name, 5.0)
        lx += 4 + f.text_width(name, 4.6) + 3


def _signal_am_pm(f, x0, y0):
    f.label(x0, y0, "e")
    ax = f.axes(x0 + 12, y0 + 6, 44, 30, (23770, 24010), (-0.8, 0.2), xticks=[23800, 23900, 24000],
                yticks=[-0.8, -0.4, 0, 0.2], xlabel="focus height (µm)", ylabel="Laser error signal (V)",
                size=5.0)
    f.rect(ax.x, ax.Y(SETTLE_V), ax.w, ax.Y(-SETTLE_V) - ax.Y(SETTLE_V), fill=GREEN, alpha=0.18)
    ax.hline(0.0, GREY, 0.25)
    for name, col, lab, yl in (("map_center_after_ref.csv", DARK, "11:45", 0.13),
                               ("map_center_afternoon.csv", VERMILLION, "15:19", -0.62)):
        rows = _csv(name)
        z = np.array([float(r["z_um"]) for r in rows])
        v = np.array([float(r["ai_V"]) for r in rows])
        o = np.argsort(z)
        keep = (z[o] >= 23770) & (z[o] <= 24010)
        ax.plot(z[o][keep], v[o][keep], col, 0.45)
        f.text(ax.X(23905), ax.Y(yl), lab, 5.0, col, bold=True)
