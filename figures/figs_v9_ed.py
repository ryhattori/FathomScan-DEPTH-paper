"""Draft 9, 5 Nov 2026: panels drawn from the DEPTH training PC's delivered paper data (DEPTH-paper-data items 03-06 and
08, copied to figures/v9/assets/depth_paper_data/03..08): Fig. 5a (the damage benchmark's seven types on one test
image), Extended Data Fig. 12 (synthetic training sections and the validation curve), Extended Data Fig. 13 (DEPTH on
DeepSlice's ground truth in detail) and Extended Data Fig. 14a (what DEPTH reports per piece, against truth)."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from PIL import Image

from figlib import BLUE, DARK, GREY, VERMILLION
from schem_v9 import TURBO, cmap_img, crop_to, fit_image

DATA = Path(__file__).resolve().parent / "figures" / "v9" / "assets" / "depth_paper_data"
DEPTH_C, DS_C, EXP_C = VERMILLION, BLUE, "#000000"   # colour rule 4 Dec 2026
AP_LO, AP_HI = 0.0, 13200.0          # one AP colour scale for every label map (µm)


def grey_png(path):
    a = np.asarray(Image.open(path).convert("L"))
    return np.repeat(a[..., None], 3, -1).copy()


def rgb_png(path):
    im = Image.open(path).convert("RGBA")
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    return np.asarray(Image.alpha_composite(bg, im).convert("RGB")).copy()


def ap_map(npz):
    d = np.load(npz)
    mask = d["mask"] if "mask" in d else np.isfinite(d["ap"])
    return cmap_img(np.nan_to_num(d["ap"]), mask, AP_LO, AP_HI, TURBO), mask


def ap_bar(f, x, y, w, h=1.2, size=4.2):
    """The AP colour scale shared by the label maps."""
    n = 64
    for i in range(n):
        t = i / (n - 1)
        rgb = cmap_img(np.array([[AP_LO + t * (AP_HI - AP_LO)]]), np.array([[True]]), AP_LO, AP_HI, TURBO)[0, 0]
        f.rect(x + i * w / n, y, w / n + 0.02, h, fill="#%02x%02x%02x" % tuple(int(c) for c in rgb))
    f.text(x, y + h + 1.6, "0", size, GREY, align="center", valign="middle")
    f.text(x + w, y + h + 1.6, "13.2 mm", size, GREY, align="center", valign="middle")
    f.text(x + w / 2, y - 1.0, "atlas AP", size, GREY, align="center", valign="middle")


# ------------------------------------------------------------------------------------------------ Fig. 5a
TYPES = ["intact", "hemispheres apart", "four pieces", "one hemisphere", "wedge missing", "tears and holes",
         "apart + tears"]


def fig5a(f, x0, y0, w=52.0):
    """The seven damage types on one DeepSlice test image (GLT1a s024), and the exact AP label of one of them."""
    cw, ih, rh = w / 3, 10.0, 13.6
    slots = [(k, TYPES[k - 1]) for k in range(1, 8)] + [("label", "its exact AP label")]
    for n, (k, name) in enumerate(slots):
        cx, cy = x0 + (n % 3) * cw, y0 + (n // 3) * rh
        if k == "label":
            img, mask = ap_map(DATA / "03" / "type3_labels.npz")
            (img,) = crop_to(mask, img, pad=6)
        else:
            img = grey_png(DATA / "03" / f"type{k}_image.png")             # as released
        fit_image(f, cx + 0.4, cy, cw - 0.8, ih, img)
        f.text(cx + cw / 2, cy + ih + 1.6, name, 4.2, DARK, align="center", valign="middle")
    ap_bar(f, x0 + 2 * cw + 2.0, y0 + 2 * rh + 12.6, cw - 4.0, size=3.8)


# ------------------------------------------------------------------------------------------ Extended Data Fig. 12
def _tiles():
    return list(csv.DictReader(open(DATA / "04" / "tiles.csv", encoding="utf-8")))


SHOWN = {"bulbs_apart": "bulbs apart", "bulb_detached": "bulb detached", "hemispheres_apart": "hemispheres apart",
         "pieces_turned_moved": "pieces turned, moved", "isolated_piece": "one piece alone", "face_down": "face down",
         "warp": "mounting warp", "tears": "tears", "holes": "holes", "fold": "fold", "ventricles_open":
         "ventricles open", "edge_loss": "frayed edge", "fragment": "fragment"}


def ed12(f):
    f.label(0, 0, "a")
    tiles = _tiles()
    cols, tw, gap = 8, 21.6, 0.9
    for n, t in enumerate(tiles):
        col, row = (n % 4) * 2, n // 4
        x, y = 2 + col * (tw + gap) + (n % 4) * 0.8, 4 + row * (tw + 4.6)
        img = grey_png(DATA / "04" / f"{t['tile']}_image.png")
        lab, mask = ap_map(DATA / "04" / f"{t['tile']}_coords.npz")
        f.image(x, y, tw, tw, img)
        f.image(x + tw + gap, y, tw, tw, lab)
        f.rect(x + tw + gap, y, tw, tw, stroke="#d0d4da", width=0.2)
        tag = SHOWN.get(t["shown_for"], t["shown_for"].replace("_", " "))
        f.text(x + tw + gap / 2, y + tw + 1.7, f"AP {float(t['plane_ap_um']) / 1000:.1f} mm · {tag}", 4.2, DARK,
               align="center", valign="middle")
    yb = 4 + 6 * (tw + 4.6) + 2.0
    ap_bar(f, 140, yb + 1.0, 36, size=4.2)
    f.label(0, yb, "b")
    rend = list(csv.DictReader(open(DATA / "04" / "render_only" / "tiles.csv", encoding="utf-8")))
    sw = 17.0
    for n, t in enumerate(rend):
        x = 2 + n * (2 * sw + 2.6)
        f.image(x, yb + 4, sw, sw, grey_png(DATA / "04" / "render_only" / f"{t['tile']}_image.png"))
        f.image(x + sw + 0.6, yb + 4, sw, sw, grey_png(DATA / "04" / f"{t['tile']}_image.png"))
        f.text(x + sw / 2, yb + 4 + sw + 1.7, "rendered", 4.2, GREY, align="center", valign="middle")
        f.text(x + sw * 1.5 + 0.6, yb + 4 + sw + 1.7, "damaged", 4.2, GREY, align="center", valign="middle")
    yc = yb + 4 + sw + 6.0
    f.label(0, yc, "c")
    rows = list(csv.DictReader(open(DATA / "08" / "validation_curve.csv", encoding="utf-8")))
    st = [int(r["step"]) for r in rows]
    ax = f.axes(14, yc + 4, 70, 30, (0, 62000), (80, 300), xticks=(0, 20000, 40000, 60000),
                xticklabels=["0", "20k", "40k", "60k"], yticks=(100, 150, 200, 250, 300), xlabel="training step",
                ylabel="validation error (µm)", size=5.2, grid=True)
    ax.vband(20000, 60000, BLUE, 0.10)
    for key, col, name in (("synth_val_plane_med", BLUE, "synthetic validation (exact labels)"),
                           ("allen_val_plane_med", DS_C, "Allen validation (Allen's own alignment)")):
        v = [float(r[key]) for r in rows]
        ax.plot(st, v, col, 0.5)
        ax.scatter(st, v, col, 0.45, 1.0)
        f.text(ax.X(st[-1]) + 2.4, ax.Y(v[-1]) - 1.2, name, 4.4, col, valign="middle")
    for r in rows:
        if r["in_average"] == "True":
            f.text(ax.X(int(r["step"])), ax.Y(300) + 1.2, "▼", 4.0, BLUE, align="center", valign="middle")
    f.text(ax.X(40000), ax.Y(300) - 1.4, "checkpoints averaged into the released network (▼)", 4.4, BLUE, align="center")


# ------------------------------------------------------------------------------------------ Extended Data Fig. 13
def _gt_rows():
    return list(csv.DictReader(open(DATA / "per_section_errors_v050.csv", encoding="utf-8")))


def ed13(f):
    import figs_v9_boxes as bx
    rows = _gt_rows()
    # a: per series, DEPTH (against the experts' mean) beside the two experts' disagreement
    f.label(0, 0, "a")
    series = sorted({r["series_id"] for r in rows})
    ax = bx.log_axes(f, 12, 5, 64, 30, len(series), (20, 12000), ylabel="error (µm)")
    for i, s in enumerate(series, 1):
        sub = [r for r in rows if r["series_id"] == s]
        bx.box(ax, i - 0.2, [float(r["err_depth_0_5_0"]) for r in sub], DEPTH_C, 3.0, seed=i)
        bx.box(ax, i + 0.2, [float(r["err_expert1_vs_expert2"]) for r in sub], EXP_C, 3.0, seed=20 + i)
        f.text(ax.X(i), ax.Y(20) + 1.8, s, 4.2, DARK, align="center", valign="middle")
    f.rect(14, 43, 2.0, 1.6, fill=DEPTH_C)
    f.text(16.8, 43.8, "DEPTH vs the experts' mean", 4.4, DARK, valign="middle")
    f.rect(50, 43, 2.0, 1.6, fill=EXP_C)
    f.text(52.8, 43.8, "expert 1 vs expert 2", 4.4, DARK, valign="middle")
    # b: out of plane vs in plane
    f.label(80, 0, "b")
    ax = f.axes(91, 5, 28, 30, (20, 3000), (20, 3000), xlog=True, ylog=True, xticks=(100, 1000),
                xticklabels=["100", "1,000"], yticks=(100, 1000), yticklabels=["100", "1,000"],
                xlabel="error (µm)", ylabel="in-plane error (µm)", size=5.0, grid=True)
    a = np.array([float(r["err_depth_0_5_0"]) for r in rows])
    b = np.array([float(r["err_depth_inplane_only"]) for r in rows])
    ax.plot([20, 3000], [20, 3000], GREY, 0.3, (3, 2))
    ax.scatter(a, b, DEPTH_C, 0.3, 0.55)
    f.lines(121, 8, ["the experts'", "plane imposed", "(AP and both", "cutting angles):", 
                     f"{np.median(a):.0f} → {np.median(b):.0f} µm"], 4.2, GREY)
    # c: pixel size (beside a and b, so that d and e have the page)
    f.label(140, 0, "c")
    ax = f.axes(150, 5, 28, 30, (1, 12), (1, 12), xlog=True, ylog=True, xticks=(1, 3, 10),
                xticklabels=["1", "3", "10"], yticks=(1, 3, 10), yticklabels=["1", "3", "10"],
                xlabel="experts' pixel size (µm)", ylabel="estimated (µm)", size=5.0, grid=True)
    ax.plot([1, 12], [1, 12], GREY, 0.3, (3, 2))
    ref = np.array([float(r["px_um_experts_mean"]) for r in rows])
    for key, col, lab, yy in (("px_um_deepslice_ensemble", DS_C, "DeepSlice ensemble", 46.4),
                              ("px_um_depth_0_5_0", DEPTH_C, "DEPTH, label-free", 43.8)):
        est = np.array([float(r[key]) for r in rows])
        ax.scatter(ref, est, col, 0.3, 0.6)
        rel = np.abs(est / ref - 1) * 100
        f.text(140, yy, f"{lab}: {np.median(rel):.1f}% (median), {np.percentile(rel, 90):.1f}% (p90)", 4.1, col,
               valign="middle")
    # d, e: good, representative placements by a fixed rule (user, 5 Nov 2026: not the worst ones; item 12):
    # DEPTH alone, then the same ten as the full pipeline leaves them, at the same size
    import figs_v9_slide
    figs_v9_slide.ed13cd(f, 50)


WHY = {1: "past the atlas's caudal end, where the reference itself is extrapolated",
       2: "cerebellum with the brainstem apart; pixel size read 2.6× small (flagged unsure)",
       3: "caudal end, a cerebellar piece apart; scale 25% small (flagged unsure)",
       4: "front of the bulbs: 0.46 mm too anterior, where depth is weakly constrained",
       5: "cerebellum and a detached brainstem, one placement pulled between (flagged unsure)",
       6: "bulbs with frontal cortex: 0.31 mm posterior, scale 16% small"}


# ------------------------------------------------------------------------------------------ Extended Data Fig. 14a
def confusion(f, x, y, s, truth, pred, cats, title, color=BLUE):
    n = len(cats)
    m = np.zeros((n, n), int)
    for t, p in zip(truth, pred):
        if t in cats and p in cats:
            m[cats.index(t), cats.index(p)] += 1
    f.text(x + n * s / 2, y - 2.6, title, 4.8, DARK, bold=True, align="center", valign="middle")
    for i in range(n):
        tot = max(m[i].sum(), 1)
        for j in range(n):
            frac = m[i, j] / tot
            f.rect(x + j * s, y + i * s, s, s, fill=color, alpha=0.08 + 0.8 * frac, stroke="#ffffff", width=0.3)
            f.text(x + j * s + s / 2, y + i * s + s / 2, f"{m[i, j]}", 4.4, "#ffffff" if frac > 0.5 else DARK,
                   align="center", valign="middle")
        f.text(x - 0.8, y + i * s + s / 2, cats[i], 4.4, DARK, align="right", valign="middle")
        f.text(x + i * s + s / 2, y + n * s + 1.6, cats[i], 4.4, DARK, align="center", valign="middle")
    f.text(x + n * s / 2, y + n * s + 3.8, "DEPTH", 4.4, GREY, align="center", valign="middle")
    f.text(x - 7.5, y + n * s / 2, "truth", 4.4, GREY, align="center", valign="middle", rotate=-90)
    right = np.trace(m) / max(m.sum(), 1)
    f.text(x + n * s / 2, y + n * s + 6.2, f"{100 * right:.1f}% right (n = {m.sum()})", 4.4, DARK, align="center",
           valign="middle")


def ed14a(f, x0, y0):
    rows = [r for r in csv.DictReader(open(DATA / "13_depth_0_5_0" / "item06" / "piece_outputs.csv", encoding="utf-8")) if r["matched"] == "True"]
    confusion(f, x0 + 12, y0 + 6, 6.0, [r["true_side"] for r in rows], [r["pred_side"] for r in rows],
              ["left", "both", "right"], "side of the brain")
    confusion(f, x0 + 50, y0 + 6, 6.0, [r["true_part"] for r in rows], [r["pred_part"] for r in rows],
              ["olfactory", "both", "brain"], "olfactory part or brain")
    ax = f.axes(x0 + 92, y0 + 4, 28, 24, (0, 1.1), (0, 1.1), xticks=(0, 0.5, 1), yticks=(0, 0.5, 1),
                xlabel="true completeness", ylabel="DEPTH", size=5.0, grid=True)
    tc = np.array([float(r["true_completeness"]) for r in rows])
    pc = np.array([float(r["pred_completeness"]) for r in rows])
    ax.plot([0, 1.1], [0, 1.1], GREY, 0.3, (3, 2))
    ax.scatter(tc, pc, BLUE, 0.25, 0.5)
    r_ = np.corrcoef(tc, pc)[0, 1]
    f.text(x0 + 106, y0 + 37, f"|error| {np.median(np.abs(pc - tc)):.3f} (median); r = {r_:.3f}", 4.4, DARK,
           align="center", valign="middle")
    imgs = {}
    for r in csv.DictReader(open(DATA / "13_depth_0_5_0" / "item06" / "piece_outputs.csv", encoding="utf-8")):
        imgs[r["image"]] = (int(r["image_true_pieces"]), int(r["image_pred_pieces"]))
    t = np.array([v[0] for v in imgs.values()])
    p = np.array([v[1] for v in imgs.values()])
    cats = [str(i) for i in range(1, 6)]
    confusion(f, x0 + 140, y0 + 6, 5.0, [str(min(v, 5)) for v in t], [str(min(v, 5)) for v in p], cats,
              "pieces per image")


def ed14(f):
    """a, from item 06; b, c still to be drawn from the microscope PC's own slides."""
    import figs_v7 as v7
    f.label(0, 0, "a")
    ed14a(f, 0, 0)
    import figs_v9_oct29 as o29                       # the 29 Oct scan (5 Nov 2026; a stand-in scan)
    f.label(0, 48, "b")
    o29.ed14b(f, 2, 52)
    f.label(92, 48, "c")
    o29.ed14c(f, 94, 52)


# ------------------------------------------------------------------------------------------ Extended Data Fig. 10
CELLS_DETS = [("cells_defocus_spots.json", "spot detector", BLUE),
              ("cells_defocus_cp_tuned.json", "Cellpose, tuned", VERMILLION),
              ("cells_defocus_cp_default.json", "Cellpose, defaults", GREY)]


def _count_curve(d, xs):
    """Median over fields of the number found at |offset| (3-um bins, as the recall curve) over the in-focus count."""
    acc = {}
    for fl in d["fields"]:
        for p in fl["planes"]:
            b = 1.5 + 3 * int(abs(p["offset_um"]) // 3)
            acc.setdefault(b, []).append(p["n"] / max(fl["n_ref"], 1))
    return [float(np.median(acc[x])) if x in acc else np.nan for x in xs]


def ed10(f):
    """Nuclei found in focus are lost with defocus (draft 7's Fig. 6a,b, redrawn; analysis/cells_defocus.py,
    cells_examples.py). a: one window at four distances, nuclei found by Cellpose (tuned) and the spot detector;
    b: in-focus nuclei found again above chance (solid) and the number found relative to the in-focus count (dashed),
    medians over 24 fields; ticks, each route's median focus error on the whole slide (head-to-head, 3 Oct)."""
    import figs_v7 as v7
    from figlib import YELLOW
    A = v7.A
    ASSETS = Path(__file__).resolve().parent / "figures" / "assets"
    dets = [(json.loads((A / n).read_text()), lab, col) for n, lab, col in CELLS_DETS]
    ce = np.load(ASSETS / "cells_examples.npz")
    cej = json.loads((ASSETS / "cells_examples.json").read_text())
    h2h = v7.load("headtohead_summary.json")["tools"]

    # a
    f.label(0, 0, "a")
    lo, hi = cej["range"]
    cw, gap = 18.0, 0.8
    for r, (key, lab, col) in enumerate((("cent", "Cellpose", VERMILLION), ("spot", "spot detector", BLUE))):
        y = 4 + r * (cw + gap)
        f.text(2.2, y + cw / 2, lab, 5.0, col, bold=True, rotate=-90, align="center")
        for i, pl in enumerate(cej["planes"]):
            x = 5 + i * (cw + gap)
            t = pl["target_um"]
            full_ = ce[f"img|{t}"]
            S0, SN = (full_.shape[0] - 64) // 2, 64
            im = np.clip((full_[S0:S0 + SN, S0:S0 + SN] - lo) / (hi - lo), 0, 1)
            f.image(x, y, cw, cw, (np.repeat(im[..., None], 3, -1) * 255).astype(np.uint8))
            k = cw / SN
            for cy, cx in ce[f"{key}|{t}"]:
                if S0 <= cy < S0 + SN and S0 <= cx < S0 + SN:
                    f.circle(x + (cx - S0 + 0.5) * k, y + (cy - S0 + 0.5) * k, 0.5, stroke=YELLOW, width=0.16)
            if r == 1:
                f.text(x + cw / 2, y + cw + 2.6, "in focus" if abs(pl["offset_um"]) < 3 else f"{pl['offset_um']:+.0f} µm",
                       5.0, DARK, align="center")
    f.scalebar(5 + cw - 0.8, 4 + cw - 1.2, 25 / (64 * 1.69) * cw, "25 µm", size=5.0)
    f.text(5, 4 + 2 * cw + gap + 6.4, "one window, one display range; yellow, the nuclei found", 4.4, GREY)

    # b
    f.label(86, 0, "b")
    ax = f.axes(98, 11, 50, 30, (0, 60), (0, 1.05), xticks=[0, 10, 20, 30, 40, 50, 60], yticks=[0, 0.5, 1],
                xlabel="distance from focus (µm)", ylabel="fraction of the in-focus nuclei", size=5.0)
    for d, lab, col in dets:
        cv = [c for c in d["curve"] if c["abs_offset_um"] <= 51]
        xs = [c["abs_offset_um"] for c in cv]
        ax.plot(xs, [c["recall_median"] for c in cv], col, 0.6)
        ax.plot(xs, _count_curve(d, xs), col, 0.45, dash=(3, 2))
    # each route's median focus error: a tick on the top edge, its name above the plot (two rows, so none overlap)
    for tool, lab, row, al in (("FathomScan", "FathomScan", 0, "left"),
                               ("Zaber Launcher, no AF", "Launcher, 1 height", 1, "center"),
                               ("Zaber Launcher + AF", "Launcher + AF", 0, "center"),
                               ("Micro-Manager + AF", "Micro-Manager + AF", 0, "center")):
        m = h2h[tool]["median_abs_um"]
        xm = ax.X(m)
        f.line(xm, ax.y, xm, ax.y + 1.8, DARK, 0.4)
        yt = ax.y - 1.6 - row * 2.6
        f.line(xm, ax.y, xm, yt + 0.9, GREY, 0.2)
        f.text(xm - (0.6 if al == "left" else 0), yt, lab, 4.6, DARK, align=al)
    lx = ax.x + ax.w + 3
    for i, (d, lab, col) in enumerate(dets):
        f.text(lx, ax.y + 1.5 + i * 2.4, lab, 5.0, col)
    f.line(lx, ax.y + 10.6, lx + 4, ax.y + 10.6, DARK, 0.6)
    f.text(lx + 5, ax.y + 10.6, "found again,", 4.6, DARK, valign="middle")
    f.text(lx + 5, ax.y + 12.8, "above chance", 4.6, DARK, valign="middle")
    f.line(lx, ax.y + 15.6, lx + 4, ax.y + 15.6, DARK, 0.45, dash=(3, 2))
    f.text(lx + 5, ax.y + 15.6, "number found", 4.6, DARK, valign="middle")
    f.lines(lx, ax.y + 19.5, ["ticks on top, each route's", "median focus error", "on the whole slide"], 4.4, GREY)
    f.text(ax.x, ax.y + ax.h + 8.2, "24 fields, every plane of the saved stacks; medians", 4.4, GREY)
