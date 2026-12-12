"""Fig. 6b,c,e from the brain scanned 12 Nov 2026 (AAV-tdTomato aimed at Cg1/Cg2, PV interneurons; user, 12 Nov):
registered by FathomScan (replay folder C:/FathomScan-tmp/replay_nov12, 91c1d26 and later). b, c: screenshots
(make_acc_shots.py); e: three sections (round25/fig6e_images.py), the injection in 3D - mean tdTomato along each
axis with the atlas's brain, the target and the core outlined (round25/extent3d.py) - and how much of the target the
core fills and where the core lies (extent3d.json). Signal: red over each section's unlabelled tissue - 1
(round25/fig6e_data.py). Copies of all inputs in figures/v9/assets/acc_20261112."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from PySide6.QtGui import QImage
from scipy import ndimage

from figlib import DARK, GREY

ASSETS = Path(__file__).resolve().parent / "figures" / "v9" / "assets" / "acc_20261112"
LEFT, RIGHT = "#c0392b", "#f1a99b"                # the left hemisphere (more of the injection), the right
TARGET_C = (0, 210, 255)                          # the target's outline (Cg1 + Cg2)
SHOTS = json.load(open(ASSETS / "shots.json", encoding="utf-8"))
EXT = json.load(open(ASSETS / "extent3d.json", encoding="utf-8"))


def _img(f, x, y, w, name, h=None):
    im = QImage(str(ASSETS / name))
    ih = w * im.height() / im.width()
    if h is not None and ih > h:
        w, ih = h * im.width() / im.height(), h
    f.image(x, y, w, ih, im)
    return ih, w


FRAME = "#8c8c8c"                                  # thin neutral frame around screenshots and images
PICK_C = [("Cg1 (A24b)", "#ffd500"), ("Cg1 (A24b2)", "#ff3dcd"), ("Cg2 (A24a2)", "#00d4ff")]   # the explorer's own colours


def fig6bc(f, x, y, w=176.0, gap=5.0):
    """b, the atlas window (whole); c, the 3D explorer's four views (its control column cropped away: the picked
    areas' colours are keyed above the panel). One height, thin frames. Returns (height, x of c, width of c)."""
    b = QImage(str(ASSETS / "f6b_window.png"))
    c = QImage(str(ASSETS / "f6c_explorer.png")).copy(0, 0, 1656, 1448)
    ab, ac = b.width() / b.height(), c.width() / c.height()
    h = (w - gap) / (ab + ac)
    wb, wc = h * ab, h * ac
    xc = x + wb + gap
    for xx, ww, im in ((x, wb, b), (xc, wc, c)):
        f.image(xx, y, ww, h, im)
        f.rect(xx, y, ww, h, stroke=FRAME, width=0.2)
    return h, xc, wc


def pick_key(f, x_right, y, size=5.0):
    """The colours of the areas picked out in c, right-aligned on one line (baseline y)."""
    x = x_right
    for name, col in reversed(PICK_C):
        x -= f.text_width(name, size)
        f.text(x, y, name, size, DARK)
        x -= 2.2
        f.rect(x, y - 1.55, 1.5, 1.5, fill=col)
        x -= 2.0


def _edge(m, k=1):
    return m & ~ndimage.binary_erosion(m, iterations=k)


def _projection(name, transpose):
    """The mean tdTomato along one axis as RGB (log scale, full at 4x above background), the atlas's brain outline
    grey, the target's cyan, the core (>5x) white; rows and columns as drawn."""
    load = lambda k: np.load(ASSETS / f"proj_{name}{k}.npy")
    p, brain, target, core = load(""), load("_brain"), load("_target"), load("_core")
    if transpose:
        p, brain, target, core = p.T, brain.T, target.T, core.T
    lab, n = ndimage.label(core)                    # the core's body alone (a speck in one section is no core)
    if n > 1:
        core = lab == (1 + int(np.argmax(ndimage.sum(core, lab, range(1, n + 1)))))
    v = np.clip(np.log1p(np.clip(p, 0, None)) / np.log1p(4.0), 0, 1) * brain
    rgb = np.dstack([v, 0.16 * v, 0.1 * v])
    rgb[_edge(brain, 4 if NONUM else 1)] = 0.5      # 5 Dec: outlines four voxels wide
    rgb[_edge(target, 4 if NONUM else 1)] = np.array(TARGET_C) / 255.0
    rgb[_edge(core, 4 if NONUM else 1)] = 1.0
    return (np.clip(rgb, 0, 1) * 255).astype(np.uint8)


def _key(f, x, y, label, fill=None, stroke=None, size=6.0, cross=False):
    """One colour-key entry: a swatch (or the centre's cross) and its label; returns the x after it."""
    if cross:
        f.line(x, y - 0.9, x + 1.8, y - 0.9, DARK, 0.3)
        f.line(x + 0.9, y - 1.8, x + 0.9, y, DARK, 0.3)
    else:
        f.rect(x, y - 1.75, 1.8, 1.8, fill=fill, stroke=stroke, width=0.2)
    f.text(x + 2.6, y, label, size, DARK)
    return x + 2.6 + f.text_width(label, size) + 3.0


NONUM = True     # draft 12 (5 Dec 2026): no printed values in Fig. 6d (legend); no orange/amber beside red


def fig6e(f, x0, y0, w=176.0):
    im = json.load(open(ASSETS / "fig6e_images.json", encoding="utf-8"))
    xl, xr = x0 + 2, x0 + w + 2                     # the figure's left and right edges
    # three sections: one scale, side by side, the animal's left on the right as in the atlas
    secs = im["sections"]
    imgs = [np.load(ASSETS / f"fig6e_ap{p:.2f}.npy") for p in (4.00, 4.88, 7.38)]
    real_w = [a.shape[1] * s["um_per_px"] / 1000 for a, s in zip(imgs, secs)]
    gap = 2.0
    scale = (xr - xl - gap * (len(imgs) - 1)) / sum(real_w)
    hmax = max(a.shape[0] * s["um_per_px"] / 1000 * scale for a, s in zip(imgs, secs))
    xk = _key(f, x0 + 6, y0 + 2.6, "tdTomato", fill="#e8402a")
    xk = _key(f, xk, y0 + 2.6, "DAPI", fill="#8a94b8")
    f.rect(xk - 0.3, y0 + 0.8, 2.4, 1.8, fill="#000000")              # white outlines on black (colour rule 4 Dec)
    f.line(xk, y0 + 1.7, xk + 1.8, y0 + 1.7, "#ffffff", 0.3)
    f.text(xk + 2.6, y0 + 2.6, "Atlas areas", 6.0, DARK)
    top = y0 + 4.2
    f.rect(xl, top, xr - xl, hmax, fill="#000000")
    x = xl
    for a, s, rw in zip(imgs, secs, real_w):
        hh = a.shape[0] * s["um_per_px"] / 1000 * scale
        f.image(x, top + (hmax - hh) / 2, rw * scale, hh, a)
        f.text(x + 1.2, top + 1.2, f"AP {s['ap_mm']:.1f} mm", 6.0, "#ffffff", bold=True, valign="top")
        x += rw * scale + gap
    f.text(xl + 1.2, top + hmax - 1.2, "R", 6.0, "#ffffff", bold=True, valign="bottom")
    f.text(xr - 1.2, top + hmax - 1.2, "L", 6.0, "#ffffff", bold=True, align="right", valign="bottom")
    f.scalebar(xr - 6, top + hmax - 2.0, scale, "1 mm", size=6.0)
    y = top + hmax + 3.0

    # the injection in 3D: the mean along each axis (25-um grid), outlines of the brain, the target and the core
    v_mm = EXT["voxel_um"] / 1000.0
    s3 = 2.45                                       # page mm per brain mm
    views = [("sagittal", True, "Sagittal"), ("horizontal", True, "Horizontal"), ("coronal", False, "Coronal")]
    xv = xl
    hv = 0.0
    core = EXT["levels"]["5.0"]
    o = EXT["origin_um"]
    mid = EXT["midline_ml_um"]
    yi = y + 3.4
    spots = {}
    for name, tr, label in views:
        a = _projection(name, tr)
        ww, hh = a.shape[1] * v_mm * s3, a.shape[0] * v_mm * s3
        f.text(xv, y + 2.3, label, 6.0, DARK)
        f.rect(xv, yi, ww, hh, fill="#000000")
        f.image(xv, yi, ww, hh, a)
        # the core's centre: a cross
        c = core["centre_mm"]
        ap = (c["AP"] * 1000 - o[0]) / EXT["voxel_um"]
        dv = (c["DV"] * 1000 - o[1]) / EXT["voxel_um"]
        ml = (mid + c["ML_from_midline"] * 1000 - o[2]) / EXT["voxel_um"]
        px, py = {"sagittal": (ap, dv), "horizontal": (ap, ml), "coronal": (ml, dv)}[name]
        cx, cy = xv + px * v_mm * s3, yi + py * v_mm * s3
        f.line(cx - 0.6, cy, cx + 0.6, cy, "#ffffff", 0.3)      # 5 Dec: half size
        f.line(cx, cy - 0.6, cx, cy + 0.6, "#ffffff", 0.3)
        if name == "coronal":
            f.scalebar(xv + ww - 1.5, yi + hh - 1.6, 2 * s3, "2 mm", size=6.0)
        spots[name] = (xv, yi + hh)
        xv += ww + 2.0
        hv = max(hv, hh)
    # colour key in the space under the two shorter views
    kx, ky = spots["sagittal"]
    _key(f, kx, ky + 3.6, "Core" if NONUM else f"Core, {core['volume_mm3']:.1f} mm³", fill="#ffffff", stroke=DARK)
    _key(f, kx, ky + 6.6, "Core centre", cross=True)
    kx, ky = spots["coronal"]
    _key(f, kx, ky + 3.6, "Target (Cg1 + Cg2)", fill="#00d2ff")
    _key(f, kx, ky + 6.6, "Brain", fill="#808080")

    # how much of each area the core fills (each hemisphere), and where the core lies
    T = EXT["target"]["5.0"]
    # the atlas's own names (Franklin-Paxinos labels, Kim lab unified atlas)
    rows = [("Cg1 + Cg2 (target)", "target: Cg1 + Cg2"), ("Cg1 (A24b)", "A24b (Cg1)"), ("Cg1 (A24b2)", "A24b2 (Cg1)"),
            ("Cg2 (A24a2)", "A24a2 (Cg2)"), ("IL (A24a)", "A24a (atlas: IL)"), ("M2", "M2"), ("PrL (A32)", "A32 (PrL)")]
    rh = 3.8
    xb = xv + 4 + 23
    wa = 36.0
    ya = y + 1.0
    hb = rh * len(rows)
    ax = f.axes(xb, ya, wa, hb, (0, 50), (0, len(rows)), xticks=(0, 25, 50), yticks=(), size=6.0,
                xlabel="Area filled by core (%)")
    bh = (rh - 0.6) / 2
    for i, (lab, key) in enumerate(rows):
        yy = ya + i * rh
        for j, (h, c) in enumerate((("left", LEFT), ("right", RIGHT))):
            val = T[key][h]["filled_pct"]
            f.rect(ax.X(0), yy + 0.3 + j * bh, ax.X(min(val, 50)) - ax.X(0), bh, fill=c)
            if not NONUM:
                f.text(ax.X(min(val, 50)) + 0.5, yy + 0.3 + j * bh + bh / 2, f"{val:.0f}", 5.0, "#555555",
                       valign="middle")
        f.text(xb - 1.2, yy + rh / 2, lab, 6.0, DARK, align="right", valign="middle", bold=(i == 0))
    xk = ax.X(30)
    _key(f, xk, ya + 5 * rh + 2.6, "Left", fill=LEFT)
    _key(f, xk, ya + 6 * rh + 2.6, "Right", fill=RIGHT)
    # where the core lies: one stacked bar, as tall as the chart beside it
    parts = [("Cg1 + Cg2", T["target: Cg1 + Cg2"]["both"]["share_of_injection_pct"], LEFT, "#ffffff"),
             ("IL (A24a)", T["A24a (atlas: IL)"]["both"]["share_of_injection_pct"],
              "#9b7fc0" if NONUM else "#e67e22", "#ffffff"),          # 5 Dec: purple / sky, no orange or amber by red
             ("M2", T["M2"]["both"]["share_of_injection_pct"], "#8cc4e6" if NONUM else "#f5b041", DARK)]
    parts.append(("Other", max(0.0, 100 - sum(p[1] for p in parts)), "#cccccc", DARK))
    xs, ws, ys = xr - 13.5 - 5.5, 5.5, ya
    for lab, val, c, tc in parts:
        hh = hb * val / 100
        f.rect(xs, ys, ws, hh, fill=c)
        if not NONUM:
            f.text(xs + ws / 2, ys + hh / 2, f"{val:.0f}", 6.0, tc, align="center", valign="middle", bold=True)
        f.text(xs + ws + 1.0, ys + hh / 2, lab, 6.0, DARK, valign="middle")
        ys += hh
    if NONUM:                                      # a 0-100 % scale on the bar's left (no values printed)
        xa_ = xs - 1.0
        f.line(xa_, ya, xa_, ya + hb, DARK, 0.3)
        for v_ in (0, 50, 100):
            yv = ya + hb * (100 - v_) / 100      # 0 at the bottom
            f.line(xa_ - 0.8, yv, xa_, yv, DARK, 0.3)
            f.text(xa_ - 1.2, yv, str(v_), 5.0, DARK, align="right", valign="middle")
    f.text(xs + ws / 2 + 4, ya + hb + 1.4, "Core volume", 6.0, DARK, align="center", valign="top")
    f.text(xs + ws / 2 + 4, ya + hb + 4.15, "by area (%)", 6.0, DARK, align="center", valign="top")
    yb = ya + hb
    return max(yi + hv, yb + 7.0) - y0
