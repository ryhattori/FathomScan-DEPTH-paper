"""Draft-9 schematics (19 Oct 2026, user: "improve pipeline schematics and network architecture schematics for DEPTH"):
pipeline(f, y) - Fig. 1a, one click from slides to the 3D brain, each step shown by its real output from run E;
timeline(f, y) - Fig. 1b, run E's lanes (stage and camera, stitching, DEPTH behind the scan, after the scan);
depth_arch(f, y) - Fig. 4a, DEPTH's network with section 1's real canvas and outputs (kept reading, DEPTH 0.3.0).
Assets from fig_assets_v9.py (figures/v9/assets)."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy import ndimage

from figlib import BLUE, DARK, GREEN, GREY, ORANGE, SKY, VERMILLION, YELLOW, colormap

HERE = Path(__file__).resolve().parent
AS = HERE / "figures" / "v9" / "assets"
RUN_SCAN = Path(r"E:\Ryoma\FathomScan-data\tmp_from_C_20261021\round2_runs\speed_E\scans\scan_20261016_203545")
FS_C, DEPTH_C = "#2b6cb0", "#7b3fa0"           # FathomScan blue, DEPTH purple
FS_BG, DEPTH_BG = "#eef4fb", "#f5eefa"
SLIDE_C = ["#4c78a8", "#59a14f", "#e15759", "#b07aa1"]
DIVERGE = ["#2166ac", "#67a9cf", "#d1e5f0", "#f7f7f7", "#fddbc7", "#ef8a62", "#b2182b"]
TURBO = ["#30123b", "#4662d7", "#36aaf9", "#1ae4b6", "#72fe5e", "#c8ef34", "#faba39", "#f66b19", "#ca2a04"]


def A(name):
    return np.load(AS / name)


def cmap_img(v, mask, lo, hi, stops, bg=(255, 255, 255)):
    rgb = colormap(np.clip(v, lo, hi), lo, hi, stops)
    rgb = (rgb * 255).astype(np.uint8) if rgb.dtype != np.uint8 else rgb
    out = np.empty(v.shape + (3,), np.uint8)
    out[:] = bg
    out[mask] = rgb[mask]
    return out


def crop_to(mask, *arrs, pad=3):
    rr, cc = np.nonzero(mask)
    r0, r1 = max(0, rr.min() - pad), rr.max() + pad + 1
    c0, c1 = max(0, cc.min() - pad), cc.max() + pad + 1
    return [a[r0:r1, c0:c1] for a in arrs]


def fit_image(f, x, y, w, h, img, frame=None):
    """Draw img into the box keeping its aspect, centred; returns the rectangle used."""
    ih, iw = img.shape[:2]
    s = min(w / iw, h / ih)
    dw, dh = iw * s, ih * s
    X, Y = x + (w - dw) / 2, y + (h - dh) / 2
    f.image(X, Y, dw, dh, np.ascontiguousarray(img))
    if frame:
        f.rect(X, Y, dw, dh, stroke=frame, width=0.3)
    return X, Y, dw, dh


# ------------------------------------------------------------------ Fig. 1a
def tier_map():
    recs = [json.loads(x) for x in open(RUN_SCAN / "slot2" / "records.jsonl")]
    nr = max(q["row"] for q in recs) + 1
    nc = max(q["col"] for q in recs) + 1
    col = {"learn": (40, 40, 40), "seeded": (40, 40, 40), "verify": (43, 108, 176), "escalate": (213, 94, 0),
           "extend": (213, 94, 0), "trust": (160, 200, 235), "empty": (235, 235, 235)}
    img = np.full((nr, nc, 3), 255, np.uint8)
    for q in recs:
        if q["channel"] == "385":
            img[q["row"], q["col"]] = col.get(q["fine_focus_mode"], (200, 200, 200))
    return img


def coord_rgb():
    d = np.load(AS / "s1_pred.npz")
    ccf, cells = d["ccf"], d["cells"]
    ml = np.clip((ccf[2] - 2000) / 7400, 0, 1)
    dv = np.clip((ccf[1] - 1000) / 5800, 0, 1)
    ap = np.clip((ccf[0] - 3400) / 300, 0, 1)
    rgb = np.stack([ml, dv, 0.35 + 0.65 * ap], -1)
    out = np.full(cells.shape + (3,), 255, np.uint8)
    out[cells] = (rgb[cells] * 255).astype(np.uint8)
    (o,) = crop_to(cells, out, pad=2)
    return np.kron(o, np.ones((4, 4, 1), np.uint8))


def pipeline(f, y0):
    W, gap, x0 = 26.6, 3.4, 1.0
    top = y0 + 9
    th = 30.0                                              # thumbnail height
    steps = [
        ("Find the tissue", "holder surveyed on a free-\nrunning camera (28 s)", FS_C),
        ("Focus from neighbours", "learn · verify · trust;\naudits re-check", FS_C),
        ("Stitch while scanning", "seams registered as they\nare imaged; bands written", FS_C),
        ("DEPTH reads sections", "atlas coordinate of every\n100-µm cell, behind the scan", DEPTH_C),
        ("Place the series", "piece by piece; faces;\noutline fitted to tissue", DEPTH_C),
        ("3D brain, region tables", "cells, markers, density\nper region and side", DEPTH_C),
    ]
    # group bands
    f.rect(x0 - 0.5, y0 + 0.2, 3 * W + 2 * gap + 1, 5.2, fill=FS_BG, radius=1.0)
    f.text(x0 + (3 * W + 2 * gap) / 2, y0 + 2.8, "FathomScan · imaging", 6.0, FS_C, bold=True, align="center",
           valign="middle")
    xd = x0 + 3 * (W + gap)
    f.rect(xd - 0.5, y0 + 0.2, 3 * W + 2 * gap + 1, 5.2, fill=DEPTH_BG, radius=1.0)
    f.text(xd + (3 * W + 2 * gap) / 2, y0 + 2.8, "DEPTH + FathomScan · atlas", 6.0, DEPTH_C, bold=True, align="center",
           valign="middle")
    for i, (title, sub, c) in enumerate(steps):
        x = x0 + i * (W + gap)
        f.circle(x + 2.2, top + 1.6, 1.7, fill=c)
        f.text(x + 2.2, top + 1.65, str(i + 1), 5.5, "#ffffff", bold=True, align="center", valign="middle")
        f.text(x + 4.6, top + 1.6, title, 5.6, DARK, bold=True, valign="middle")
        ty = top + 4.5
        f.rect(x, ty, W, th, fill="#0d0f12" if i in (0, 2, 4, 5) else "#ffffff", stroke="#c9ced6", width=0.25)
        if i == 0:                                         # four slides in the holder, areas found
            for s in range(4):
                sw = (W - 3) / 4
                img = A(f"slide{s + 1}_rgb.npy")
                X, Y, dw, dh = fit_image(f, x + 0.6 + s * (sw + 0.6), ty + 1, sw, th - 2, img)
                f.rect(X - 0.2, Y - 0.2, dw + 0.4, dh + 0.4, stroke=YELLOW, width=0.3, dash=(2, 1))
        elif i == 1:                                       # slide 2's tiers, as run E focused them
            img = np.kron(tier_map(), np.ones((8, 8, 1), np.uint8))
            X, Y, dw, dh = fit_image(f, x + 1, ty + 1, W * 0.55, th - 2, img)
            leg = [("learn", (40, 40, 40)), ("verify", (43, 108, 176)), ("trust", (160, 200, 235)),
                   ("no tissue", (235, 235, 235))]
            for k, (nm, rgb) in enumerate(leg):
                ly = ty + 4 + k * 4.2
                f.rect(x + W * 0.6, ly, 2.2, 2.2, fill="#%02x%02x%02x" % rgb, stroke="#999999", width=0.15)
                f.text(x + W * 0.6 + 3, ly + 1.1, nm, 4.6, DARK, valign="middle")
            f.lines(x + W * 0.6, ty + th - 6, ["slide 2,", "133 fields"], 4.4, GREY)
        elif i == 2:                                       # slide 2 stitched, the band being written
            img = A("slide2_rgb.npy")
            X, Y, dw, dh = fit_image(f, x + 1, ty + 1, W - 2, th - 2, img)
            f.rect(X, Y + dh * 0.62, dw, dh * 0.07, fill=YELLOW, alpha=0.45)
            f.rect(X, Y + dh * 0.62, dw, dh * 0.38, fill="#0d0f12", alpha=0.55)
            f.lines(X + dw + 0.6, Y + dh * 0.6, ["band", "being", "written"], 4.2, YELLOW)
        elif i == 3:                                       # section 1's coordinate map
            img = coord_rgb()
            fit_image(f, x + 1, ty + 1, W - 2, th - 7, img)
            f.text(x + W / 2, ty + th - 4.6, "colour = atlas position", 4.3, GREY, align="center", valign="middle")
            f.text(x + W / 2, ty + th - 2.4, "ML red · DV green · AP blue", 4.3, GREY, align="center", valign="middle")
        elif i == 4:
            fit_image(f, x + 0.5, ty + 0.5, W - 1, th - 1, A("win_section.npy"))
        elif i == 5:
            # the whole-brain run of 19 Oct 2026 (89 sections, bulb to cerebellum), as Fig. 6b,c
            fit_image(f, x + 0.5, ty + 0.5, W - 1, th - 1, A("explorer_3d_wholebrain.npy"))
        lines = sub.split("\n")
        for k, s_ in enumerate(lines):
            f.text(x + W / 2, ty + th + 2.6 + k * 2.5, s_, 4.9, "#444444", align="center", valign="middle")
        if i < len(steps) - 1:
            f.arrow(x + W + 0.4, ty + th / 2, x + W + gap - 0.4, ty + th / 2, DARK, 0.35, 1.0)
    f.text(x0 + 6 * (W + gap) - gap, y0 + 51.2, "one click · ~5 min for four slides · mini PC, CPU only",
           5.2, DARK, bold=True, align="right", valign="middle")
    return y0 + 53


# ------------------------------------------------------------------ Fig. 1b
def timeline(f, y0):
    ev = json.load(open(AS / "timeline_runE.json"))
    x0, x1, T = 30.0, 150.0, 305.0
    X = lambda t: x0 + (x1 - x0) * t / T                   # noqa: E731
    lanes = ["stage + camera", "stitching", "DEPTH (behind the scan)", "after the scan"]
    lh, top = 5.0, y0 + 3
    for k, nm in enumerate(lanes):
        yy = top + k * (lh + 1.4)
        f.text(x0 - 1.5, yy + lh / 2, nm, 5.2, DARK, align="right", valign="middle")
        f.line(x0, yy + lh + 0.7, x1, yy + lh + 0.7, "#e3e6ea", 0.2)
    yy = top
    f.rect(X(0), yy, X(ev["survey_end"]) - X(0), lh, fill="#9aa5b4")
    f.text((X(0) + X(ev["survey_end"])) / 2, yy + lh / 2, "survey", 4.6, "#ffffff", bold=True, align="center",
           valign="middle")
    for s, (a, b) in enumerate(ev["slide_scan"]):
        f.rect(X(a), yy, X(b) - X(a), lh, fill=SLIDE_C[s])
        f.text((X(a) + X(b)) / 2, yy + lh / 2, f"slide {s + 1}", 4.6, "#ffffff", bold=True, align="center",
               valign="middle")
    yy = top + (lh + 1.4)
    for s, (a, b) in enumerate(ev["slide_scan"]):          # seams and bands while each slide is scanned
        f.rect(X(a), yy + 1.0, X(ev["written"][s]) - X(a), lh - 2.0, fill=SLIDE_C[s], alpha=0.35)
        wx = X(ev["written"][s])
        f.polygon([(wx - 0.9, yy - 0.2), (wx + 0.9, yy - 0.2), (wx, yy + 1.2)], fill=DARK)
    yy = top + 2 * (lh + 1.4)
    for s in range(4):
        a, b = ev["written"][s], ev["prepared"][s]
        f.rect(X(a), yy, X(b) - X(a), lh, fill=DEPTH_C, alpha=0.35 + 0.15 * s)
        f.text((X(a) + X(b)) / 2, yy + lh / 2, f"{s + 1}", 4.6, "#ffffff", bold=True, align="center", valign="middle")
    yy = top + 3 * (lh + 1.4)
    f.rect(X(ev["open"]), yy, X(ev["placed"]) - X(ev["open"]), lh, fill=DEPTH_C)
    f.rect(X(ev["placed"]), yy, X(ev["built"]) - X(ev["placed"]), lh, fill=ORANGE)
    f.text(X(ev["open"]) - 0.8, yy + lh / 2, "series · faces · fit", 4.6, DEPTH_C, align="right", valign="middle")
    f.text(X(ev["built"]) + 0.8, yy + lh / 2, f"3D brain at {int(ev['built'] // 60)}:{ev['built'] % 60:02.0f}",
           5.2, DARK, bold=True, valign="middle")
    yb = top + 4 * (lh + 1.4) + 0.3
    f.line(x0, yb, x1, yb, DARK, 0.3)
    for m in range(6):
        f.line(X(60 * m), yb, X(60 * m), yb + 0.9, DARK, 0.3)
        f.text(X(60 * m), yb + 2.3, "0" if m == 0 else f"{m} min", 5.0, DARK, align="center", valign="middle")
    f.line(X(ev["scan_end"]), top - 1, X(ev["scan_end"]), top + 2 * (lh + 1.4) - 0.3, GREY, 0.25, (2, 1.5))
    f.text(X(ev["scan_end"]), top - 1.8, "last field", 4.6, GREY, align="center", valign="middle")
    f.text(x0, yb + 5.0, "▼ a slide's stitched files written; run E (16 Oct 2026): four slides, 496 fields, three "
                         "channels, 47 sections, from the click", 4.6, GREY, valign="middle")
    return yb + 7


