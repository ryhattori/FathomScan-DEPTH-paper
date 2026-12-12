"""Figure 5 of the Article: the same 114 fields with the tools supplied for the microscope.

Imported by make_figures.py. Reads analysis/benchmark_summary.json (built by
analysis/benchmark_summary.py from benchmark/focus_benchmark.json and each
run's records), analysis/benchmark_errors.json (per-field errors) and
figures/assets/benchmark_examples.npz (analysis/benchmark_examples.py).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from figlib import BLUE, DARK, GREEN, GREY, ORANGE, PURPLE, VERMILLION, colormap

HERE = Path(__file__).resolve().parent
DOF = 10.0
ROWS = [("FathomScan", "FathomScan"), ("Micro-Manager", "Micro-Manager"),
        ("Micro-Manager (pm)", "Micro-Manager, laser on (afternoon pair)"),
        ("Micro-Manager (pm), laser off", "Micro-Manager, laser off"),
        ("Zaber Launcher", "Zaber Launcher"), ("Launcher, no AF", "Zaber Launcher, no autofocus"),
        ("laser at every field", "Laser lock + offset, every field")]
# c maps the morning runs and the afternoon pair; Fig. 2e already maps the lock survey.
MAPS = ("FathomScan", "Micro-Manager", "Micro-Manager (pm)", "Micro-Manager (pm), laser off")
# rows whose Fiji time is the morning Micro-Manager run's (same tiles; not re-measured)
FIJI_STAND_IN = "†"


def _hexrgb(rgb):
    return "#%02x%02x%02x" % tuple(int(v) for v in rgb)


def fig_benchmark(f):
    bench = {r["label"]: r for r in json.loads((HERE / "analysis" / "benchmark_summary.json").read_text())}
    rows_all = [(short, bench[key]) for short, key in ROWS if key in bench]
    rows = [(n, r) for n, r in rows_all if r.get("scan_s")]            # scans: timed

    # ---- a: time
    f.label(0, 0, "a")
    f.text(4, 3.4, "Same 114 fields, 3 channels (342 images)", 5.0, "#555555")
    xmax = max(max(r["scan_s"] + (r.get("fiji_s") or 0), r.get("stitched_s") or 0) for _, r in rows)
    xmax = 100 * int(xmax / 100 + 1.2)
    ax = f.axes(29, 7, 49, 5.2 * len(rows), (0, xmax), (0, len(rows)),
                xticks=list(range(0, xmax + 1, 200 if xmax > 600 else 100)),
                xlabel="time from Start (s)", size=5.2)
    for i, (name, r) in enumerate(rows):
        yc = ax.Y(len(rows) - 0.5 - i)
        ax.hbar(yc, 0, r["scan_s"], 5.0, BLUE if name == "FathomScan" else "#8f9fb3")
        end = r["scan_s"]
        if r.get("stitched_s"):
            ax.hbar(yc, r["scan_s"], r["stitched_s"], 5.0, ORANGE)
            end = r["stitched_s"]
        elif r.get("fiji_s"):
            ax.hbar(yc, r["scan_s"], r["scan_s"] + r["fiji_s"], 5.0, "#f3c77a")
            end = r["scan_s"] + r["fiji_s"]
        f.text(28, yc, name, 5.0, DARK, align="right", valign="middle")
        tot = f"{int(end // 60)}:{int(round(end % 60)):02d}"
        if r["completed"]:
            mark = FIJI_STAND_IN if r.get("fiji_from") else ""
            f.text(ax.X(end) + 1, yc, tot + mark, 5.2, DARK, valign="middle", bold=True)
        else:
            x = ax.X(r["scan_s"])
            f.line(x - 1.0, yc - 1.0, x + 1.0, yc + 1.0, VERMILLION, 0.45)
            f.line(x - 1.0, yc + 1.0, x + 1.0, yc - 1.0, VERMILLION, 0.45)
            f.text(ax.X(end) + 2, yc, f"stopped at field {r['fields']}", 5.0, VERMILLION, valign="middle")
    ly = ax.y + ax.h + 9.0
    for lx, col, lab in ((29, BLUE, "scanning"), (47, ORANGE, "to stitched files"),
                         (69, "#f3c77a", "Fiji stitching")):
        f.rect(lx, ly - 1.6, 3, 2, fill=col)
        f.text(lx + 4, ly, lab, 5.0)

    # ---- b: focus error per field
    f.label(92, 0, "b")
    rows = rows_all
    ax = f.axes(118, 7, 46, 5.2 * len(rows), (0.3, 1000), (0, len(rows)), xticks=[1, 10, 100, 1000],
                xlog=True, xticklabels=["1", "10", "100", "1,000"],
                xlabel="focus error vs z-stack truth (µm)", size=5.2)
    ax.vband(0.3, DOF, GREEN, 0.14)
    rng = np.random.default_rng(5)
    f.text(179, 5.2, "in focus", 5.0, "#555555", align="right")
    for i, (name, r) in enumerate(rows):
        yc = ax.Y(len(rows) - 0.5 - i)
        v = np.clip(np.asarray(r["brenner"]["abs_err"], float), 0.31, 999)
        for val, j in zip(v, rng.uniform(-1.3, 1.3, len(v))):
            f.circle(ax.X(val), yc + j, 0.28, fill=BLUE if name == "FathomScan" else "#8a96a6")
        med = max(r["brenner"]["median"], 0.31)
        f.line(ax.X(med), yc - 1.9, ax.X(med), yc + 1.9, DARK, 0.45)
        f.text(117, yc, name, 5.0, DARK, align="right", valign="middle")
        f.text(179, yc, f"{100 * r['brenner']['within_dof']:.0f}%", 5.2, DARK, valign="middle", bold=True,
               align="right")

    # ---- c: where on the slide
    top = 7 + 5.2 * len(rows_all) + 16
    f.label(0, top - 3, "c")
    errs = json.loads((HERE / "analysis" / "benchmark_errors.json").read_text())
    show = [(n, k) for n, k in ROWS if k in errs and n in MAPS]
    cell = 1.9
    lo, hi = -60, 60
    for m, (name, key) in enumerate(show):
        x0 = 4 + m * 42
        fl = errs[key]
        f.text(x0, top + 1.2, name, 5.2, DARK, bold=True)
        for q in fl:
            x, y = x0 + q["row"] * cell, top + 3 + q["col"] * cell * 1.35
            if q.get("imaged") is False:
                f.rect(x, y, cell, cell * 1.35, fill="#f4f4f4", stroke="#dddddd", width=0.1)
                continue
            e = q.get("error_um")
            col = "#dddddd" if e is None else _hexrgb(colormap(np.array([e]), lo, hi)[0])
            f.rect(x, y, cell, cell * 1.35, fill=col, stroke="#ffffff", width=0.1)
            if q.get("failed"):
                f.line(x + 0.3, y + 0.3, x + cell - 0.3, y + cell * 1.35 - 0.3, VERMILLION, 0.3)
    hgt = 6 * cell * 1.35
    bx = 4 + len(show) * 42 - 3.5
    for i in range(40):
        v = lo + (hi - lo) * i / 39
        f.rect(bx, top + 3 + hgt - (i + 1) * hgt / 40, 1.4, hgt / 40 + 0.02,
               fill=_hexrgb(colormap(np.array([v]), lo, hi)[0]))
    f.text(bx + 2.2, top + 3.6, f"+{hi}", 5.0, DARK, valign="top")
    f.text(bx + 2.2, top + 3 + hgt, f"{lo} µm".replace("-", "−"), 5.0, DARK)

    # ---- d: the same fields as each tool saved them
    dtop = top + 3 + hgt + 7
    f.label(0, dtop - 3, "d")
    ex = np.load(HERE / "figures" / "assets" / "benchmark_examples.npz")
    meta = json.loads((HERE / "figures" / "assets" / "benchmark_examples.json").read_text())
    # Micro-Manager's tiles of 30 Sep were taken with all three LEDs lit (its script's channel key was
    # ignored by Pycro-Manager; found 3 Oct), so its crops are withdrawn; its time and focus stand.
    tools = [t for t in meta["tools"] if not t.startswith("Micro-Manager")]
    size = 36                                    # one row per field, one column per tool
    err = {(tuple(i["field"]), i["tool"]): i["err_um"] for i in meta["items"]}
    for k, rc in enumerate(meta["fields"][:2]):
        y = dtop + 1 + k * (size + 2)
        for j, name in enumerate(tools):
            x = 4 + j * (size + 2)
            if k == 0:
                f.text(x + size / 2, dtop - 0.6, name, 5.0, DARK, bold=True, align="center")
            img = (np.stack([ex[f"f{k}_{name}"]] * 3, -1) * 255).astype(np.uint8)
            f.image(x, y, size, size, img)
            e = err[(tuple(rc), name)]
            f.rect(x + 0.6, y + 0.6, 13.5, 3.8, fill="#000000", alpha=0.6)
            f.text(x + 1.2, y + 2.5, f"{e:+.0f} µm".replace("-", "−"), 5.0,
                   "#ffffff" if abs(e) <= DOF else "#ffb3a1", bold=True, valign="middle")
