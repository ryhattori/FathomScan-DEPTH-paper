"""Figure 1 of draft 10 (13 Nov 2026), redrawn in the journal's style: the same panels a-f and the same data as
figs_v9.fig1 drew from schem_v9.pipeline / timeline, make_figures.fig1 (time per field, the whole slide) and
figs_v7.fig1 (time against area, the same place at three objectives), on one grid, with labels only (5-7 pt) -
every explanation is in the legend. Called by figs_v9.fig1; nothing else uses this module.
    python figs_v9.py 1   -> figures/v10/Fig1.png/.pdf, figures/v10/small/Fig1.jpg"""
from __future__ import annotations

import json

import numpy as np

import figs_v7 as v7
import make_figures as mf
import schem_v9 as sc
from figlib import BLUE, DARK, GREEN, GREY, ORANGE, PURPLE, VERMILLION, YELLOW

HEIGHT = 166.0                                  # mm; the (w, h) entry for "1" in figs_v9.FIGURES
FS_C, DEPTH_C = sc.FS_C, sc.DEPTH_C
INK = "#0d0f12"                                 # thumbnail background
FRAME = "#c9ced6"
LW = 0.3                                        # line width of frames, boxes and bars' outlines (mm)


def sbar(f, x_right, y_bottom, length, label=None, backing=False):
    """A white scale bar ending at x_right, its bottom at y_bottom; the label centred above, clear of the bar."""
    tw = f.text_width(label, 5.0, True) if label else 0.0
    w = max(length, tw)
    if backing:
        f.rect(x_right - w - 0.6, y_bottom - (3.6 if label else 1.1), w + 1.2, 4.2 if label else 1.7,
               fill="#000000", alpha=0.55)
    f.rect(x_right - w / 2 - length / 2, y_bottom - 0.5, length, 0.5, fill="#ffffff")
    if label:
        f.text(x_right - w / 2, y_bottom - 1.3, label, 5.0, "#ffffff", bold=True, align="center")


# ------------------------------------------------------------------ a: the pipeline
def damaged_section():
    """The section of Fig. 4b (AP 6.0 mm, hemispheres apart and a fragment), as DEPTH saw it during the scan, and
    its reading (the atlas coordinate of every 100-um cell: ML red, DV green, AP blue), on the same crop."""
    d = np.load(sc.AS / "s1_pred.npz")
    ccf, cells = d["ccf"], d["cells"]
    ml = np.clip((ccf[2] - 2000) / 7400, 0, 1)
    dv = np.clip((ccf[1] - 1000) / 5800, 0, 1)
    ap = np.clip((ccf[0] - 3400) / 300, 0, 1)
    rgb = np.stack([ml, dv, 0.35 + 0.65 * ap], -1)
    out = np.zeros(cells.shape + (3,), np.uint8)
    out[cells] = (rgb[cells] * 255).astype(np.uint8)
    rr, cc = np.nonzero(cells)
    r0, r1, c0, c1 = max(0, rr.min() - 2), rr.max() + 3, max(0, cc.min() - 2), cc.max() + 3
    reading = np.kron(out[r0:r1, c0:c1], np.ones((4, 4, 1), np.uint8))
    canvas = sc.A("s1_canvas.npy")[4 * r0:4 * r1, 4 * c0:4 * c1]
    return np.repeat(canvas[..., None], 3, -1), reading


def pipeline(f, y0):
    W, gap = 27.0, 3.6                                      # 6 W + 5 gaps = 180 mm
    steps = [("Find tissue", FS_C), ("Predict focus", FS_C), ("Stitch online", FS_C),
             ("Read coordinates", DEPTH_C), ("Place in atlas", DEPTH_C), ("3D brain", DEPTH_C)]
    for k, (name, c) in enumerate((("FathomScan", FS_C), ("DEPTH + FathomScan atlas registration", DEPTH_C))):
        xa = k * 3 * (W + gap)
        xb = xa + 3 * W + 2 * gap
        f.text((xa + xb) / 2, y0 + 2.3, name, 7.0, c, bold=True, align="center", valign="middle")
        f.line(xa + (4.0 if k == 0 else 0.0), y0 + 4.6, xb, y0 + 4.6, c, 0.4)
    ty, th = y0 + 10.4, 27.0
    for i, (title, c) in enumerate(steps):
        x = i * (W + gap)
        f.circle(x + 1.5, y0 + 7.6, 1.5, fill=c)
        f.text(x + 1.5, y0 + 7.65, str(i + 1), 5.5, "#ffffff", bold=True, align="center", valign="middle")
        f.text(x + 3.8, y0 + 7.6, title, 6.0, DARK, bold=True, valign="middle")
        dark = i != 1
        bg = INK
        if i == 4:
            # the section of step 4 placed, the atlas outline fitted to the tissue (make_fig1_placed.py, 13 Nov 2026)
            placed = np.asarray(__import__("PIL.Image", fromlist=["Image"]).open(str(sc.AS / "s1_placed_snapped.png")).convert("RGB"))[40:740, 70:1030]
            bg = "#%02x%02x%02x" % tuple(int(v) for v in placed[3, 3])
        if i == 3:
            bg = "#000000"                                 # the canvas's own background
        f.rect(x, ty, W, th, fill=bg if dark else "#ffffff", stroke=FRAME, width=LW)
        if i == 0:                                         # four slides in the holder, the areas found
            sw = (W - 3.2) / 4
            for s in range(4):
                X, Y, dw, dh = sc.fit_image(f, x + 0.7 + s * (sw + 0.6), ty + 1, sw, th - 2, sc.A(f"wb_slide{s + 1}_rgb.npy"))   # 9 Dec 2026: the step-6 brain's slides (fig1a_step1_wholebrain.py)
                f.rect(X - 0.2, Y - 0.2, dw + 0.4, dh + 0.4, stroke=YELLOW, width=LW, dash=(2, 1))
        elif i == 1:                                       # one slide's focus decisions
            img = np.kron(sc.tier_map(), np.ones((8, 8, 1), np.uint8))
            sc.fit_image(f, x + 1.2, ty + 1.2, 10.0, th - 2.4, img)
            key = [("Learn", (40, 40, 40)), ("Verify", (43, 108, 176)), ("Trust", (160, 200, 235)),
                   ("No tissue", (235, 235, 235))]
            for k, (nm, rgb) in enumerate(key):
                ly = ty + th / 2 - 7.6 + k * 4.2
                f.rect(x + 12.6, ly, 2.2, 2.2, fill="#%02x%02x%02x" % rgb, stroke="#999999", width=0.15)
                f.text(x + 15.6, ly + 1.1, nm, 6.0, DARK, valign="middle")
        elif i == 2:                                       # the slide stitched, the band being written
            X, Y, dw, dh = sc.fit_image(f, x + 1.5, ty + 1, 15.0, th - 2, sc.A("slide2_rgb.npy"))
            f.rect(X, Y + dh * 0.62, dw, dh * 0.38, fill=INK, alpha=0.6)
            f.rect(X, Y + dh * 0.62, dw, dh * 0.07, fill=YELLOW, alpha=0.55)
            yb = Y + dh * 0.655
            f.line(X + dw + 0.5, yb, X + dw + 1.8, yb, YELLOW, LW)
            f.text(X + dw + 2.3, yb, "Band", 5.0, YELLOW, valign="middle")
        elif i == 3:                                       # a damaged section and DEPTH's reading of it
            tissue, reading = damaged_section()
            hh = (th - 2.4) / 2
            sc.fit_image(f, x + 0.8, ty + 0.8, 20.5, hh, tissue)
            sc.fit_image(f, x + 0.8, ty + 1.6 + hh, 20.5, hh, reading)
            for k, (nm, col) in enumerate((("ML", "#ff6b6b"), ("DV", "#5fd35f"), ("AP", "#7d9bff"))):
                f.text(x + W - 0.9, ty + 1.6 + hh + 1.6 + k * 2.4, nm, 5.0, col, bold=True, align="right",
                       valign="middle")
        elif i == 4:                                       # the same section placed, regions on each piece
            sc.fit_image(f, x + 0.3, ty + 0.3, W - 0.6, th - 0.6, placed)
        elif i == 5:                                       # the whole-brain run, as Fig. 6b,c
            sc.fit_image(f, x + 0.4, ty + 0.4, W - 0.8, th - 0.8, sc.A("explorer_3d_wholebrain.npy"))
        if i < len(steps) - 1:
            f.arrow(x + W + 0.5, ty + th / 2, x + W + gap - 0.5, ty + th / 2, DARK, LW, 1.0)
    return ty + th


# ------------------------------------------------------------------ b: the run in time
def timeline(f, y0):
    ev = json.load(open(sc.AS / "timeline_fast3b.json"))       # a released-code run (fig_assets_v11_timeline.py)
    n_min = int(ev["built"] // 60) + 1
    x0, x1, T = 24.0, 162.0, 60.0 * n_min + 40.0
    X = lambda t: x0 + (x1 - x0) * t / T                   # noqa: E731
    lanes = ["Stage + camera", "Stitching", "DEPTH", "After scan"]
    lh, pitch, top = 4.2, 5.6, y0 + 4.0
    for k, nm in enumerate(lanes):
        yy = top + k * pitch
        f.text(x0 - 1.5, yy + lh / 2, nm, 6.0, DARK, align="right", valign="middle")
    yy = top
    f.rect(X(0), yy, X(ev["survey_end"]) - X(0), lh, fill="#9aa5b4")
    f.text((X(0) + X(ev["survey_end"])) / 2, yy + lh / 2, "Survey", 5.0, "#ffffff", bold=True, align="center",
           valign="middle")
    for s, (a, b) in enumerate(ev["slide_scan"]):
        f.rect(X(a), yy, X(b) - X(a), lh, fill=sc.SLIDE_C[s])
        f.text((X(a) + X(b)) / 2, yy + lh / 2, f"Slide {s + 1}", 5.0, "#ffffff", bold=True, align="center",
               valign="middle")
    yy = top + pitch
    for s, (a, b) in enumerate(ev["slide_scan"]):          # seams and bands while each slide is scanned
        f.rect(X(a), yy + 0.9, X(ev["written"][s]) - X(a), lh - 1.8, fill=sc.SLIDE_C[s], alpha=0.4)
        wx = X(ev["written"][s])
        f.polygon([(wx - 0.9, yy - 0.4), (wx + 0.9, yy - 0.4), (wx, yy + 0.9)], fill=DARK)
    yy = top + 2 * pitch
    for s in range(4):
        a, b = ev["written"][s], ev["prepared"][s]
        f.rect(X(a), yy, X(b) - X(a), lh, fill=sc.SLIDE_C[s], alpha=0.85)
        f.text((X(a) + X(b)) / 2, yy + lh / 2, f"{s + 1}", 5.0, "#ffffff", bold=True, align="center", valign="middle")
    yy = top + 3 * pitch
    f.rect(X(ev["open"]), yy, X(ev["placed"]) - X(ev["open"]), lh, fill=DEPTH_C)
    f.rect(X(ev["placed"]), yy, X(ev["built"]) - X(ev["placed"]), lh, fill=ORANGE)
    f.text(X(ev["built"]) + 1.0, yy + lh / 2, f"3D brain, {int(ev['built'] // 60)}:{ev['built'] % 60:02.0f}",
           6.0, DARK, bold=True, valign="middle")
    yb = top + 4 * pitch - 0.4
    f.line(X(ev["scan_end"]), top - 0.8, X(ev["scan_end"]), yb, GREY, 0.25, (2, 1.5))
    f.text(X(ev["scan_end"]) + 0.8, top - 1.6, "Last field", 5.0, GREY, valign="middle")
    f.line(x0, yb, X(60 * n_min), yb, DARK, LW)
    for m in range(n_min + 1):
        f.line(X(60 * m), yb, X(60 * m), yb + 0.9, DARK, LW)
        f.text(X(60 * m), yb + 1.4, str(m), 6.0, DARK, align="center", valign="top")
    f.text((x0 + X(60 * n_min)) / 2, yb + 4.2, "Time from click (min)", 6.0, DARK, align="center", valign="top")
    return yb + 6.5


# ------------------------------------------------------------------ c: time per field by phase
def phases(f, x, y, w, h):
    new = [r for r in mf.load("final_summary.json")["runs"] if r["arm"] == "new"]
    cats = [("focus", BLUE), ("capture", GREEN), ("move", PURPLE), ("laser", VERMILLION), ("other", GREY),
            ("all", DARK)]
    ax = f.axes(x, y, w, h, (0, len(cats)), (0, 0.8), yticks=[0, 0.2, 0.4, 0.6, 0.8],
                xticks=[i + 0.5 for i in range(len(cats))],
                xticklabels=[c.capitalize() for c, _ in cats] if w > 50 else [""] * len(cats),
                ylabel="Time per field (s)", size=6.0)
    if w <= 50:                                            # narrow (v12 Fig. 5): slanted names
        for i, (c, _) in enumerate(cats):
            f.text(ax.X(i + 0.5) + 0.8, ax.y + ax.h + 1.8, c.capitalize(), 5.5, DARK, align="right",
                   valign="middle", rotate=-60)
    for i, (c, col) in enumerate(cats):
        vals = [r["phases"]["wall" if c == "all" else c] for r in new]
        mf.boxplot(f, ax, i + 0.5, vals, col, width=5.2, r=0.45, seed=i)


# ------------------------------------------------------------------ d: a whole slide
def slide(f, x0, y0, w):
    m = mf.MEASURED
    s = mf.slide_assets(mf.WS_SCAN, "wholeslide_final", (0.388, 0.493, 0.40), hi_pct={"568": 99.95},
                        patch_hi_pct=99.8)
    img = s["slide"]
    sr0, sc0, size, H, W = s["sect"]
    h = w * img.shape[0] / img.shape[1]
    f.image(x0, y0, w, h, img)
    k = w / W
    f.rect(x0 + sc0 * k, y0 + sr0 * k, size * k, size * k, stroke=YELLOW, width=LW)
    sbar(f, x0 + w - 1.5, y0 + h - 1.5, 5000 / m["um_per_px"] * k, "5 mm")
    gap = 1.2
    sh = (w - 3 * gap) / 4
    ys = y0 + h + gap
    names = ["Merged", "385 nm", "473 nm", "568 nm"]
    panels = [s["section"]] + [s[f"ch{c}"] for c in ("385", "473", "568")]
    for i, im in enumerate(panels):
        px = x0 + i * (sh + gap)
        f.image(px, ys, sh, sh, im)
        f.text(px + 1.0, ys + 1.0, names[i], 6.0, "#ffffff", bold=True, valign="top")
    sbar(f, x0 + w - 1.5, ys + sh - 1.5, 2000 / m["um_per_px"] * sh / size, "2 mm")
    pr0, pc0, ph, pw = s["pat"]
    k2 = sh / size
    f.rect(x0 + (pc0 - sc0) * k2, ys + (pr0 - sr0) * k2, pw * k2, ph * k2, stroke=YELLOW, width=LW)
    yp = ys + sh + gap
    ph_mm = sh * ph / pw
    for i, im in enumerate([s["patch"]] + [s[f"patch_ch{c}"] for c in ("385", "473", "568")]):
        px = x0 + i * (sh + gap)
        f.image(px, yp, sh, ph_mm, im)
        if i == 0:
            f.rect(px, yp, sh, ph_mm, stroke=YELLOW, width=LW)
    sbar(f, x0 + w - 1.5, yp + ph_mm - 1.5, 200 / m["um_per_px"] * sh / pw, "200 µm")
    return yp + ph_mm


# ------------------------------------------------------------------ e: time against area
def scaling(f, x, y, w, h):
    def relfit(xs, t):
        xs, t = np.asarray(xs, float), np.asarray(t, float)
        mm = np.vstack([np.ones_like(xs), xs]).T / t[:, None]
        c, k = np.linalg.lstsq(mm, np.ones_like(t), rcond=None)[0]
        return float(c), float(k)

    def series(doc, extra=True):
        rows = [(s_["area_mm2"], s_["fields"], t) for s_ in doc["scans"] for t in s_["seconds"]]
        if extra:
            w_ = doc["slide_9_sections"]
            rows.append((w_["area_mm2"], w_["fields"], w_["seconds"]))
        return rows

    slide_mm2 = 1272.45
    ax = f.axes(x, y, w, h, (0.25, 2500), (0.025, 60), xticks=[1, 10, 100, 1000], xlog=True,
                xticklabels=["1", "10", "100", "1,000"], yticks=[0.1, 1, 10], ylog=True,
                yticklabels=["0.1", "1", "10"], xlabel="Area scanned (mm²)", ylabel="Total time (min)", size=6.0)
    for t in (0.03, 0.3, 3, 30):                           # minor ticks, half decades
        f.line(ax.x - 0.5, ax.Y(t), ax.x, ax.Y(t), DARK, 0.3)
    ax.vline(slide_mm2, GREY, 0.3, (2, 1.5))
    f.text(ax.X(slide_mm2) + 0.8, ax.y + 1.0, "Whole", 5.0, GREY, valign="middle")
    f.text(ax.X(slide_mm2) + 0.8, ax.y + 3.2, "slide", 5.0, GREY, valign="middle")
    docs = ((mf.load("fourx_timing_final.json"), BLUE, "4×", False),
            (mf.load("tenx_timing_final.json"), GREEN, "10×", True),
            (mf.load("twentyx_timing.json"), VERMILLION, "20×", True))
    for k, (doc, col, name, extra) in enumerate(docs):
        rows = series(doc, extra)
        ca, ka = relfit([r[0] for r in rows], [r[2] for r in rows])
        cf, kf = relfit([r[1] for r in rows], [r[2] for r in rows])
        xs = np.geomspace(min(r[0] for r in rows) * 0.9, slide_mm2, 200)
        ax.plot(list(xs), list((ca + ka * xs) / 60), col, 0.4)
        for a_, _n, t_ in rows:
            ax.scatter([a_], [t_ / 60], col, r=0.45, alpha=0.9)
        yy = ax.y + 1.0 + (2 - k) * 2.5                    # 20x on top, as the curves lie
        f.text(ax.x + 1.6, yy, name, 5.0, col, bold=True, valign="middle")
    # 1 Dec 2026: four whole slides at 10x (open circles; not in the fit - newer code, other exposures)
    for s_ in mf.load("tenx_wholeslide_20261201.json")["scans"]:
        ax.scatter([s_["area_mm2"]], [s_["seconds"] / 60], GREEN, r=0.45, alpha=0.9)   # filled like the rest (5 Dec)


# ------------------------------------------------------------------ f: the same place at three objectives
def objectives(f, x0, y0, W, gap):
    side = 300.0
    pt = v7.same_place_patches(15900.0, 66500.0, side)
    ZF, ZX, ZY = 0.2, 0.17, 0.48                           # zoom: side and top-left as fractions of the square
    IW = W * 11.0 / 26.0                                   # inset (mm)
    for i, obj in enumerate(("4×/0.20", "10×/0.45", "20×/0.75")):
        img, um = pt[obj]
        x = x0 + i * (W + gap)
        f.image(x, y0, W, W, img)
        n = img.shape[0]
        z = img[int(ZY * n):int((ZY + ZF) * n), int(ZX * n):int((ZX + ZF) * n), 0].astype(np.float32)
        zlo, zhi = np.percentile(z, [1, 99.7])
        zg = (np.clip((z - zlo) / max(zhi - zlo, 1), 0, 1) * 255).astype(np.uint8)
        f.rect(x + ZX * W, y0 + ZY * W, ZF * W, ZF * W, stroke=YELLOW, width=LW)
        ix, iy = x + W - IW - 0.6, y0 + W - IW - 0.6
        f.image(ix, iy, IW, IW, np.ascontiguousarray(np.repeat(zg[..., None], 3, -1)))
        f.rect(ix, iy, IW, IW, stroke=YELLOW, width=LW)
        f.text(x, y0 - 1.0, obj, 6.0, v7.OBJ_COL[obj.replace("×", "x")], bold=True)
        f.text(x + W, y0 - 1.0, f"{um:.2f} µm per pixel", 5.0, GREY, align="right")
        if i == 0:
            sbar(f, x + 1.4 + max(50.0 / side * W, f.text_width("50 µm", 5.0, True)), y0 + W - 1.4,
                 50.0 / side * W, "50 µm", backing=True)
            sbar(f, ix + IW - 1.0, iy + IW - 1.0, 10.0 / (ZF * side) * IW, backing=True)


# ------------------------------------------------------------------ the figure
PHASES_W, SCALING_W = 32.0, 34.0     # 5 Dec 2026: narrower c, e for v12 Fig. 5 (0 = the full 64 mm)


def fig1(f):
    f.label(0, 0, "a")
    pipeline(f, 0.0)                                       # ends at 37.4
    yb = 41.5
    f.label(0, yb, "b")
    timeline(f, yb)                                        # ends at ~74
    y0 = 78.0                                              # c-f: left column 0-78 mm, d 84-180 mm
    xd, wd = 84.0, 96.0
    f.label(xd, y0, "d")
    bottom = slide(f, xd + 4.0, y0 + 0.6, wd - 4.0)
    px, pw = 12.0, 64.0                                    # the charts' plot area
    f.label(0, y0, "c")
    phases(f, px, y0 + 2.5, PHASES_W or pw, 16.0 if PHASES_W else 18.0)
    ye = y0 + 29.0
    f.label(0, ye, "e")
    scaling(f, px, ye + 2.5, SCALING_W or pw, 20.0)
    gap = 1.5
    W = (78.0 - 4.0 - 2 * gap) / 3
    f.label(0, bottom - W - 3.6, "f")
    objectives(f, 4.0, bottom - W, W, gap)
