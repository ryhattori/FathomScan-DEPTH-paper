"""Fig. 3 of draft 9 (19 Oct 2026; user: "all can fit fig3 if we adjust panel sizes and cut some data categories"): seam
placement (a-c), illumination at the seams (d-f, was Extended Data Fig. 6) and the comparison with other acquisition
routes (g-j). Categories cut against drafts 7/8: the nominal scale and the stored calibration (b, c); the uniform slide
without the in-focus correction (an intermediate of FathomScan's own method) and BaSiC's autotuned and dark-field variants
(e, no better than its defaults: Supplementary Table); verify-every-field and full-sweep rows (j, FathomScan's own modes).
The panels reuse the data and drawing code of figs_v7 / make_figures / fig_h2h."""
from __future__ import annotations

import json

import numpy as np

import figs_v7 as v7
from stats_marks import STATS, stacked, stars, vbracket
import figs_v8
import fig_h2h as h2h_mod
from fig_h2h import fig_h2h
from figlib import BLUE, DARK, GREEN, GREY, ORANGE, PURPLE, SKY, VERMILLION, YELLOW

mf = v7.mf
load = v7.load
placeholder = v7.placeholder


I_TOOLS = ("Micro-Manager + AF", "Zaber Launcher + AF", "Zaber Launcher, no AF")   # 3i brackets, in row order


def tint(hexc, k=0.55):
    c = [int(hexc[q:q + 2], 16) for q in (1, 3, 5)]
    return "#" + "".join(f"{int(v + (255 - v) * k):02x}" for v in c)


def seam_truth(f, x0, y0):
    fw, fh = 19.0, 13.0
    f.rect(x0, y0 + 2, fw, fh, fill="#dbe8f6", stroke=BLUE, width=0.4)
    f.rect(x0 + fw - 4.0, y0 + 3.4, fw, fh, fill="#d9f0e6", stroke=GREEN, width=0.4, alpha=0.85)
    f.rect(x0 + fw - 4.0 - fw / 2 + 2.0, y0 + 0.4, fw, fh + 4.0, stroke=VERMILLION, width=0.45, dash=(3, 2))
    f.text(x0 + fw - 2.0, y0 + fh + 8.0, "Seam frame", 6.0, VERMILLION, align="center")
    f.text(x0 + 1.0, y0 + fh + 0.6, "Field i", 5.5, BLUE)
    f.text(x0 + 2 * fw - 5.0, y0 + 6.4, "Field j", 5.5, GREEN, align="right")


def placement(f, y0):
    sm = load("seam_methods_same_scan.json")["methods"]
    groups = [("None (stage grid)", "lattice", BLUE), ("Fiji", "fiji", GREEN), ("BigStitcher", "bigstitcher", ORANGE),
              ("ASHLAR", "ashlar", SKY), ("MIST", "mist", YELLOW), ("FathomScan", "seams", PURPLE)]
    n = len(groups)
    ax = f.axes(70, y0 + 4, 47, 34, (0.05, 30), (0, n), xticks=[0.1, 1, 10], xticklabels=["0.1", "1", "10"], yticks=[],
                xlabel="Seam placement error (µm)", xlog=True, size=4.8)
    rng = np.random.default_rng(1)
    px = mf.MEASURED["um_per_px"]
    ax.vline(px, GREY, 0.3)
    f.text(ax.X(px) + 0.5, ax.y + 1.6, "1 px", 4.6, "#777777")
    for i, (name, key, col) in enumerate(groups):
        yc = n - 0.5 - i
        f.text(69, ax.Y(yc), name, 4.8, DARK, align="right", valign="middle")
        vals = sm[key]["errors_um"]
        ax.scatter([min(max(v, 0.055), 28) for v in vals], [yc + j for j in rng.uniform(-0.3, 0.3, len(vals))], col,
                   0.22, 0.5)
        med = sm[key]["summary"]["median_um"]
        f.line(ax.X(med), ax.Y(yc + 0.42), ax.X(med), ax.Y(yc - 0.42), DARK, 0.55)
    # each stitcher against FathomScan (bottom row), paired by seam: nested brackets right of the medians
    y_fs = ax.Y(0.5)
    for k, (name, key, col) in enumerate(reversed(groups[:-1])):
        yc = n - 0.5 - groups.index((name, key, col))
        vbracket(f, ax.x + ax.w + 1.5 + k * 1.9, ax.Y(yc), y_fs, stars(STATS["3b"][key]["p_holm"]))
    return sm


def wait(f, y0, sm):
    h2h = {r["tag"]: r for r in load("headtohead_summary.json")["runs"]}
    fiji_s = h2h["launcher_noaf"]["time"]["fiji_s"]
    ax = f.axes(138, y0 + 4, 39, 31, (1, 1000), (0.1, 3), xticks=[1, 10, 100, 1000], xticklabels=["1", "10", "100", "1,000"],
                yticks=[0.1, 0.3, 1, 3], yticklabels=["0.1", "0.3", "1", "3"], xlabel="Wait for stitched image (s)",
                ylabel="Median seam error (µm)", xlog=True, ylog=True, size=4.8)
    REG1 = next((v7.H2H / "fathomscan_runs" / "reg_1" / "scans").glob("scan_*/area1"))
    ash = json.loads((REG1 / "ashlar_positions.json").read_text())
    mist = json.loads((REG1 / "mist" / "mist_timing.json").read_text())
    bst = json.loads((REG1 / "bigstitcher" / "bigstitcher_timing.json").read_text())
    pts = [("None (stage grid)", 3, sm["lattice"]["summary"]["median_um"], BLUE, 1),
           ("FathomScan", 5, sm["seams"]["summary"]["median_um"], PURPLE, 1),
           ("Fiji", fiji_s, sm["fiji"]["summary"]["median_um"], GREEN, -1),
           ("ASHLAR", ash["register_s"] + ash["mosaic_s"], sm["ashlar"]["summary"]["median_um"], SKY, -1),
           ("MIST", mist["three_channel_wall_s"], sm["mist"]["summary"]["median_um"], YELLOW, -1)]
    bx_ = float(bst["inside_ms"][0]) / 1000
    by_ = sm["bigstitcher"]["summary"]["median_um"]
    f.circle(ax.X(bx_), ax.Y(by_), 0.8, fill=ORANGE)             # filled like the rest (5 Dec)
    f.text(ax.X(bx_) - 1.3, ax.Y(by_) - 1.5, "BigStitcher", 4.6, ORANGE, align="right")
    for lab, t, e, col, side in pts:
        f.circle(ax.X(t), ax.Y(e), 0.8, fill=col)
        f.text(ax.X(t) + 1.3 * side, ax.Y(e) - 1.5, lab, 4.6, "#9a8600" if col == YELLOW else col,
               align="left" if side > 0 else "right")


def seam_steps(f, y0):
    """Brightness step per seam, grouped by channel so that each correction sits beside FathomScan's (4 Nov 2026:
    regrouped for brackets; the 2 Oct shift-walk profile dropped)."""
    bf = load("basic_flat.json")["scans"]
    cf = load("cidre_flat.json")["scans"]             # CIDRE on the same seams (13 Nov 2026, analysis/cidre_flat.py)
    cats = [("none", "None"), ("basic_flat", "BaSiC"), ("cidre", "CIDRE"), ("current", "FathomScan")]
    YLO, YHI = -40, 78
    chans = ("385", "473", "568")
    ax = f.axes(86, y0 + 3, 90, 27, (0, len(chans)), (YLO, YHI), xticks=[i + 0.5 for i in range(len(chans))],
                xticklabels=[""] * len(chans), yticks=[-40, -20, 0, 20, 40], ylabel="Brightness step (%)", size=4.8)
    ax.hline(0, GREY, 0.3, dash=None)
    rng = np.random.default_rng(3)
    bw = 0.16 * ax.w / len(chans)
    off = {"none": -0.36, "basic_flat": -0.12, "cidre": 0.12, "current": 0.36}
    for i, ch in enumerate(chans):
        maxv = {}
        f.text(ax.X(i + 0.5), ax.y + ax.h + 5.4, f"{ch} nm", 4.8, mf.CH[ch], bold=True, align="center",
               valign="middle")
        for key, lab in cats:
            src = cf if key == "cidre" else bf
            cols = np.concatenate([src[t][ch][key]["col_pct"] for t in bf])
            rows = np.concatenate([src[t][ch][key]["row_pct"] for t in bf])
            X = ax.X(i + 0.5 + off[key])
            over = 0
            for vals, colr in ((rows, tint(mf.CH[ch])), (cols, mf.CH[ch])):
                for jj, v in zip(rng.uniform(-0.42 * bw, 0.42 * bw, len(vals)), vals):
                    if v > YHI:
                        over += 1
                    else:
                        f.circle(X + jj, ax.Y(max(v, YLO)), 0.14, fill=colr)
            allv = np.concatenate([cols, rows])
            maxv[key] = min(float(allv.max()), YHI)
            q1, med, q3 = np.percentile(allv, [25, 50, 75])
            lo = allv[allv >= q1 - 1.5 * (q3 - q1)].min()
            hi = allv[allv <= q3 + 1.5 * (q3 - q1)].max()
            top = ax.Y(min(q3, YHI))
            f.rect(X - bw / 2, top, bw, max(ax.Y(q1) - top, 0.05), stroke=DARK, width=0.3)
            if med <= YHI:
                f.line(X - bw / 2, ax.Y(med), X + bw / 2, ax.Y(med), DARK, 0.6)
            f.line(X, ax.Y(min(q3, YHI)), X, ax.Y(min(hi, YHI)), DARK, 0.3)
            f.line(X, ax.Y(q1), X, ax.Y(max(lo, YLO)), DARK, 0.3)
            if over:
                f.text(X, ax.Y(YHI) - 1.2, "▲", 4.4, mf.CH[ch], align="center")   # off-scale points, no count (5 Dec)
            f.text(X, ax.y + ax.h + 2.2, "FS" if key == "current" else lab, 4.2, DARK, align="center",
                   valign="middle")
        # each correction against FathomScan's references, paired by seam
        xf = ax.X(i + 0.5 + off["current"])
        stacked(f, [(ax.X(i + 0.5 + off["cidre"]), xf, ax.Y(max(maxv["cidre"], maxv["current"])),
                     stars(STATS["3e"][f"cidre|{ch}"]["p_holm"])),
                    (ax.X(i + 0.5 + off["basic_flat"]), xf, ax.Y(max(maxv["basic_flat"], maxv["cidre"], maxv["current"])),
                     stars(STATS["3e"][f"basic_flat|{ch}"]["p_holm"])),
                    (ax.X(i + 0.5 + off["none"]), xf, ax.Y(max(maxv.values())),
                     stars(STATS["3e"][f"none|{ch}"]["p_holm"]))])


def crops(f, y0):
    cz = dict(np.load(mf.ASSETS / "fig4_crops.npz"))
    cz.update(np.load(mf.ASSETS / "fig3_cidre_crop.npz"))            # analysis/cidre_crop.py (13 Nov 2026)
    cm = json.loads((mf.ASSETS / "fig4_crops.json").read_text())
    lo, hi = cm["flat_range"]
    fw, fg = 22.6, 1.0
    for i, (name, lab) in enumerate((("none", "None"), ("BaSiC", "BaSiC"), ("CIDRE", "CIDRE"), ("FathomScan", "FathomScan"))):
        x = 2 + i * (fw + fg)
        im = np.clip((cz[f"flat|{name}"] - lo) / (hi - lo), 0, 1)
        f.image(x, y0, fw, fw, (np.repeat(im[..., None], 3, -1) * 255).astype(np.uint8))
        f.text(x + fw / 2, y0 + fw + 2.4, lab, 6.0, DARK, align="center", valign="middle")
    f.scalebar(2 + fw - 1.0, y0 + fw - 1.6, 500 / (cm["flat_px"] * 1.69) * fw, "500 µm", size=5.0)


def nuclei(f, y0, dx=0.0):
    DETS = [("cells_defocus_spots.json", BLUE), ("cells_defocus_cp_tuned.json", VERMILLION),
            ("cells_defocus_cp_default.json", GREY)]
    dets = [(load(n), col) for n, col in DETS if (v7.A / n).exists()]
    order = [("FathomScan", "FathomScan"), ("Launcher, one height", "Launcher, one height"),
             ("Launcher + AF", "Launcher + AF"), ("Micro-Manager + AF", "Micro-Manager + AF")]
    rows = len(order) + 1              # + the VS120, counted directly (E1; the defocus curve is this objective's)
    ax = f.axes(124 + dx, y0 + 3, 60, 22, (0, 100), (0, rows), xticks=[0, 50, 100], yticks=[],
                xlabel="In-focus nuclei recovered (%)", size=4.8)
    for i, (key, lab) in enumerate(order):
        yc = rows - 0.5 - i
        vals = [100 * d["tools"][key]["expected_recall"] for d, _ in dets]
        f.rect(ax.X(min(vals)), ax.Y(yc + 0.3), max(ax.X(max(vals)) - ax.X(min(vals)), 0.3),
               ax.Y(yc - 0.3) - ax.Y(yc + 0.3), fill=BLUE if key == "FathomScan" else "#cfcfcf", alpha=0.6)
        for (d, col), v in zip(dets, vals):
            f.circle(ax.X(v), ax.Y(yc), 0.5, fill=col)
        f.text(123 + dx, ax.Y(yc), lab, 4.8, DARK, align="right", valign="middle")
        f.text(ax.X(max(vals)) + 1.0, ax.Y(yc), f"{min(vals):.0f}–{max(vals):.0f}", 4.4, DARK, valign="middle")
    yc = 0.5
    f.text(123 + dx, ax.Y(yc), "VS120", 4.8, GREY, align="right", valign="middle")
    f.text(ax.X(50), ax.Y(yc), "⟦E1⟧", 5.0, GREY, align="center", valign="middle")


def fig3(f):
    # row 1: where the fields go
    f.label(0, 0, "a")
    seam_truth(f, 2, 3)
    f.label(46, 0, "b")
    sm = placement(f, 0)
    f.label(124, 0, "c")                         # right of 3b's brackets
    wait(f, 0, sm)
    # row 2: how bright the seams are
    y = 52
    f.line(0, y - 2.5, 180, y - 2.5, "#e3e6ea", 0.3)
    f.label(0, y, "d")
    figs_v8.embed(f, mf.fig3, (62, 46, 70, 28), (0, y + 1))
    f.label(74, y, "e")
    seam_steps(f, y)
    y = 92
    f.label(0, y, "f")
    crops(f, y + 3)
    # VS120 placeholders beside f
    f.label(100, y, "g")
    # E1 as redesigned on 4 Nov 2026: the same exposure per channel on both instruments
    for k, (title, line) in enumerate([("time by phase", "and per cm² ⟦E1⟧"),
                                       ("focus vs own z-stacks", "µm; % within DOF ⟦E1⟧"),
                                       ("seams: shift, brightness", "delivered images ⟦E1⟧"),
                                       ("field flatness", "uniform slide ⟦E1⟧")]):
        placeholder(f, 103 + (k % 2) * 38, y + 3 + (k // 2) * 11.5, 36, 10.5, f"VS120 vs FathomScan: {title}"
                    if k == 0 else title, [line], size=4.4)
    # row 3: the supplied acquisition routes on one whole slide
    y = 124
    f.line(0, y - 2.5, 180, y - 2.5, "#e3e6ea", 0.3)
    f.label(0, y, "h")
    h2h_mod.NOTES = False
    figs_v8.embed(f, fig_h2h, (0, 0, 92, 52), (0, y))
    f.label(92, y, "i")
    h2h_mod.HIST_W, h2h_mod.NUM_X = 30.0, 172.0  # numbers moved left: the brackets go right of them
    figs_v8.embed(f, fig_h2h, (92, 0, 88, 46), (92, y))
    h2h_mod.HIST_W, h2h_mod.NUM_X = 44.0, 179.0
    # each route against FathomScan (top row), paired by field: nested brackets right of the median numbers
    # (rows of fig_h2h panel b: centre y = 7 + i * 7.2 + 2.8)
    for i, tool in enumerate(I_TOOLS, 1):
        vbracket(f, 173.4 + (i - 1) * 1.9, y + 7 + 2.8, y + 7 + i * 7.2 + 2.8, stars(STATS["3i"][tool]["p_holm"]))
    # the VS120 row of i (E1): its fields against its own z-stacks
    f.text(126, y + 45.2, "VS120", 5.0, GREY, align="right", valign="middle")
    placeholder(f, 128, y + 42.2, 50, 6, "focus error vs its own z-stacks ⟦E1⟧", [], size=4.4)
    y = 176
    f.label(0, y, "j")
    nuclei(f, y, -96)
