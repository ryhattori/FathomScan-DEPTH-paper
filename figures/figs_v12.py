"""The manuscript's figures (draft 12, 4 Dec 2026): the 25 Nov brain for the new examples, the Extended Data
grouping, no new Micro-Manager baseline.

Main figures: DEPTH four (1-4), FathomScan one (5), the pipeline one (6, unchanged). Panels are cut from draft 10/11's
600-dpi images (figures/v10, figures/v11) and placed anew, their old letters blanked; the new panels (Fig. 1a, Fig. 4e)
are drawn here from the 25 Nov brain (analysis/v12_render_concept.py, choice rules in
C:/FathomScan-tmp/v12_panels/CHOICE_RULES.md); panels waiting for data (Fig. 2c, Fig. 3b, Fig. 4i, Fig. 5h) are drawn
as placeholders. The E: data drive was not mounted on 4 Dec, so the draw functions that read it could not be re-run:
these figures are composed from the rendered images (the PDFs carry them as 600-dpi images, not vectors).

    python figs_v12.py [1 2 3 4 5 ED1 ED4 ED6 ED8]      -> figures/v12/*.png, *.pdf, small/*.jpg, docx/v12_*.png
Panel map old -> new: figures/v12/PANEL_MAP.md."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from PySide6.QtCore import Qt
from PySide6.QtGui import QImage

import figlib
from figlib import DARK, GREY, render

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures" / "v12"
V10, V11 = HERE / "figures" / "v10", HERE / "figures" / "v11"
RENDER = Path("C:/FathomScan-tmp/v12_panels/render")
PX = 600 / 25.4                                   # source px per mm
VERM, BLUE = "#d55e00", "#0072b2"   # colour rule 4 Dec 2026: DEPTH vermilion, DeepSlice blue
_cache: dict = {}


def src(name: str) -> np.ndarray:
    if name not in _cache:
        if name.startswith("v12src/"):          # redrawn sources (figures/v12/src), e.g. draft 10's Fig. 5 from latest DEPTH
            p = OUT / "src" / name[7:]
        else:
            p = V11 / name[4:] if name.startswith("v11/") else V10 / name
        _cache[name] = np.asarray(Image.open(p).convert("RGB"))
    return _cache[name]


import os
VECTOR = os.environ.get("FIGS_RASTER") != "1"     # 4 Dec: panels drawn by their own code (figs_v12_sources.py)


class Cut:
    """A region of a source figure (mm) to be drawn as vectors: the source's own drawing, shifted and clipped."""
    def __init__(self, name, x0, y0, x1, y1, blank):
        self.name, self.box, self.blank = name, (x0, y0, x1, y1), tuple(blank)


def crop(name, x0, y0, x1, y1, blank=()):
    """A region of a source figure (mm), with `blank` rectangles (source mm) painted white (old panel letters).
    Vector mode: a Cut, drawn by put(); raster mode (FIGS_RASTER=1): the region of the source's 600-dpi PNG."""
    if VECTOR:
        return Cut(name, x0, y0, x1, y1, blank)
    a = src(name)
    r = a[int(round(y0 * PX)):int(round(y1 * PX)), int(round(x0 * PX)):int(round(x1 * PX))].copy()
    for bx0, by0, bx1, by1 in blank:
        r[max(0, int((by0 - y0) * PX)):max(0, int((by1 - y0) * PX)), max(0, int((bx0 - x0) * PX)):max(0, int((bx1 - x0) * PX))] = 255
    return r


def put(f, arr, x, y, scale=1.0):
    """Draw a cut region at (x, y) mm, at its own size times `scale`; returns (w, h) mm on the page."""
    if isinstance(arr, Cut):
        from PySide6.QtCore import QRectF
        import figs_v12_sources
        draw, _w, _h = figs_v12_sources.source(arr.name)
        x0, y0, x1, y1 = arr.box
        p = f.p
        p.save()
        p.translate(x, y)
        p.scale(scale, scale)
        p.translate(-x0, -y0)
        p.setClipRect(QRectF(x0, y0, x1 - x0, y1 - y0), Qt.IntersectClip)
        keep = dict(f.__dict__)                  # a source may swap f.label etc.; leave f as it was
        f.label = lambda lx, ly, s: type(f).label(f, lx, ly, s)   # the source's own letters now, under the clip
        f.image = lambda ix, iy, iw, ih, img: _visible_image(f, ix, iy, iw, ih, img)
        try:                                     # (not deferred by _letters_last, which would draw them unclipped)
            draw(f)
        finally:
            f.__dict__.clear()
            f.__dict__.update(keep)
        for bx0, by0, bx1, by1 in arr.blank:
            f.rect(bx0, by0, bx1 - bx0, by1 - by0, fill="#ffffff")
        p.restore()
        return (x1 - x0) * scale, (y1 - y0) * scale
    h, w = arr.shape[:2]
    W, H = w / PX * scale, h / PX * scale
    f.image(x, y, W, H, arr)
    return W, H


def _visible_image(f, x, y, w, h, img, margin=2):
    """f.image for a vector cut: only the pixels the clip shows (+ a 2-pixel margin) go into the PDF; images the
    clip hides are left out (the whole source figure is drawn for each cut, so otherwise every micrograph of every
    source would be embedded)."""
    import math
    from PySide6.QtCore import QRectF
    p = f.p
    r = QRectF(x, y, w, h)
    v = r.intersected(p.clipBoundingRect()) if p.hasClipping() else r
    if v.isEmpty() or w <= 0 or h <= 0:
        return
    if isinstance(img, np.ndarray):
        img = figlib.to_qimage(img)
    W, H = img.width(), img.height()
    px0 = max(0, math.floor((v.left() - x) / w * W) - margin)
    px1 = min(W, math.ceil((v.right() - x) / w * W) + margin)
    py0 = max(0, math.floor((v.top() - y) / h * H) - margin)
    py1 = min(H, math.ceil((v.bottom() - y) / h * H) + margin)
    if (px0, py0, px1, py1) == (0, 0, W, H):
        return type(f).image(f, x, y, w, h, img)
    sub = img.copy(px0, py0, px1 - px0, py1 - py0)
    type(f).image(f, x + px0 * w / W, y + py0 * h / H, (px1 - px0) * w / W, (py1 - py0) * h / H, sub)


def letter_box(x, y):
    return (x - 0.3, y - 0.3, x + 5.0, y + 4.6)


def placeholder(f, x, y, w, h, lines, title=None):
    f.rect(x, y, w, h, fill="#fafafa", stroke="#b0b0b0", width=0.3, radius=1.2, dash=(4, 3))
    if title:
        f.text(x + 2.5, y + 2.5, title, 6.0, DARK, bold=True, valign="top")
    n = len(lines)
    for i, s in enumerate(lines):
        f.text(x + w / 2, y + h / 2 + (i - (n - 1) / 2) * 3.4, s, 6.0, GREY, align="center", valign="middle")


def fit_image(f, path, x, y, w, h):
    """An image fitted inside w x h mm, centred; returns its drawn rectangle."""
    im = np.asarray(Image.open(path).convert("RGB"))
    ih, iw = im.shape[:2]
    s = min(w / iw, h / ih)
    W, H = iw * s, ih * s
    X, Y = x + (w - W) / 2, y + (h - H) / 2
    f.image(X, Y, W, H, im)
    return X, Y, W, H


AP = json.load(open(RENDER / "ap_pipeline.json"))   # AP (mm) of the pipeline's final placement


# ------------------------------------------------------------------------------------------------ Fig. 1
PURPLE = "#7b3fa0"
RUNE_AP = 5.96      # DEPTH's AP for the run E section of steps 4-5 (replay_runElobe)


F1 = "v12src/Fig1_latest.png"   # draft 10's Fig. 1, step 5 redrawn 4 Dec from run E re-registered with e35bd90


def fig1(f):
    # Revised request (4 Dec, 15:06): a = draft 10's 1a, its right-hand header "DEPTH" (registration is DEPTH's);
    # b = 1b (one-click timeline); c = the AP 6.0 mm section of steps 4-5, one plane against a plane for each piece
    # (run E brain, on E:); d = 1d (the whole slide); e = 1f (three objectives). The request had the comparison as b
    # and the timeline as c; lettered here in reading order (the comparison sits beside the slide, above e)
    f.label(0, 0, "a")
    put(f, crop(F1, 0, 0, 180, 38.5, [letter_box(0, 0), (104.0, 0.3, 171.0, 5.2)]), 0, 0)
    f.line(104.0, 4.59, 171.0, 4.59, color=PURPLE, width=0.38)          # the header rule, unbroken
    f.text(135.75, 2.3, "DEPTH", 7.0, PURPLE, bold=True, align="center", valign="middle")
    f.label(0, 40.5, "b")
    put(f, crop(F1, 0, 41.5, 180, 76.0, [letter_box(0, 41.5), (12.0, 57.3, 23.2, 60.6), (12.0, 62.9, 23.2, 66.2)]),
        0, 40.5)
    # lane names: both lanes are DEPTH (4 Dec): the networks read during the scan, the fits place after it
    for yc, name in ((59.0 - 1.0, "DEPTH reads"), (64.6 - 1.0, "DEPTH places")):
        f.text(22.5, yc, name, 6.0, DARK, align="right", valign="middle")
    y = 78.0
    f.label(0, y, "c")
    if FIG1C_PICK:
        fig1c_two(f, y)
    else:
        fig1c_one(f, y)
    f.label(83.0, y, "d")
    put(f, crop(F1, 83.5, 78.0, 180, 165.5, [letter_box(83.5, 78.0)]), 83.5, y)
    f.label(0, 136.5, "e")
    put(f, crop(F1, 0, 136.5, 80.0, 166.0, [(0, 136.5, 3.4, 141.0)]), 0, 136.5)


FIG1C_PICK = True   # 5 Dec 2026 (Ryoma picked candidates 3 and 7 of fig1c_candidates.png)


def _brain_schematic(f, x0, y0, sc, colour, per_piece):
    """An oblique mouse brain (olfactory bulbs, cerebrum, cerebellum as ellipsoids; AP to the right, ML receding
    up-right, DV up) cut coronally through the cerebrum: by one flat plane for the whole section (DeepSlice), or by a
    plane for each half, each at its own AP and tilt, the atlas inside bent to the tissue (DEPTH)."""
    from scipy.spatial import ConvexHull
    SKIN, EDGE_ = "#eeeeee", "#9c9c9c"

    def P(ap, ml, dv):
        return x0 + sc * (ap + 0.5 * ml), y0 + sc * (-dv - 0.38 * ml)

    def ellipsoid(c, r):
        u, v = np.meshgrid(np.linspace(0, np.pi, 30), np.linspace(0, 2 * np.pi, 60))
        pts = np.array([P(c[0] + r[0] * np.cos(a_), c[1] + r[1] * np.sin(a_) * np.cos(b_),
                          c[2] + r[2] * np.sin(a_) * np.sin(b_)) for a_, b_ in zip(u.ravel(), v.ravel())])
        f.polygon([tuple(q) for q in pts[ConvexHull(pts).vertices]], fill=SKIN, stroke=EDGE_, width=0.22)
    RA, RM, RD = 6.0, 4.3, 3.0                                     # the cerebrum
    ellipsoid((7.0, 0.0, -0.6), (1.8, 3.0, 2.0))                   # cerebellum, behind
    for side in (1.0, -1.0):                                       # olfactory bulbs, in front
        ellipsoid((-6.6, side * 1.0, -0.2), (1.4, 0.95, 1.0))
    ellipsoid((0.0, 0.0, 0.0), (RA, RM, RD))
    aps = np.linspace(-RA * 0.96, RA * 0.96, 60)                   # the midline between the hemispheres
    f.polyline([P(a_, 0.0, RD * np.sqrt(1 - (a_ / RA) ** 2)) for a_ in aps], EDGE_, 0.22)
    cuts = [(-2.0, -RM - 0.7, RM + 0.7, 0.0)] if not per_piece else         [(-2.6, -RM - 0.7, -0.15, 0.16), (-1.3, 0.15, RM + 0.7, -0.16)]
    th = np.linspace(0, 2 * np.pi, 120)
    for ap0, m0, m1, tilt in cuts:
        ap = lambda ml: ap0 + tilt * ml                            # the plane: AP as a function of ML
        f.polygon([P(ap(m0), m0, -RD - 0.7), P(ap(m1), m1, -RD - 0.7), P(ap(m1), m1, RD + 0.7),
                   P(ap(m0), m0, RD + 0.7)], fill=colour, stroke=colour, width=0.25, alpha=0.12)
        k = np.sqrt(max(0.0, 1 - (ap0 / RA) ** 2))
        rr = 1.0 + (0.08 * np.sin(3 * th + ap0) + 0.05 * np.cos(5 * th) if per_piece else 0.0)
        ml_, dv_ = RM * k * rr * np.cos(th), RD * k * rr * np.sin(th)
        mc = (m0 + m1) / 2 if per_piece else 0.0
        keep = (ml_ >= m0) & (ml_ <= m1)
        order = np.argsort(np.arctan2(dv_[keep], ml_[keep] - mc))
        q = [P(ap(m), m, d) for m, d in zip(ml_[keep][order], dv_[keep][order])]
        f.polygon(q, fill=colour, stroke=colour, width=0.3, alpha=0.55)
        for d0 in ((-0.35, 0.0, 0.35) if per_piece else ()):    # the atlas inside, bent
            mm = np.linspace(max(m0, -RM * k * 0.85), min(m1, RM * k * 0.85), 24)
            lim = RD * k * np.sqrt(np.clip(1 - (mm / (RM * k)) ** 2, 0, 1)) * 0.9
            dd = np.clip(RD * k * (d0 + 0.18 * np.sin(np.pi * (mm - mm[0]) / max(1e-6, mm[-1] - mm[0]))), -lim, lim)
            f.polyline([P(ap(m), m, d) for m, d in zip(mm, dd)], "#ffffff", 0.28)
        if not per_piece:
            for d0 in (-0.35, 0.0, 0.35):                          # the atlas inside, straight
                mm = np.linspace(-RM * k * 0.85, RM * k * 0.85, 2)
                f.polyline([P(ap(m), m, RD * k * d0) for m in mm], "#ffffff", 0.28)
    return P


def fig1c_two(f, y):
    """Fig. 1c: one plane for the section (DeepSlice, blue) against a plane for each piece bent to the tissue (DEPTH,
    vermilion), each with a schematic, on two sections of the 25 Nov brain (DEPTH = FathomScan main 430ac46); one
    scale for all four images."""
    C2 = Path(os.environ.get("FIG1C2_DIR") or OUT / "src" / "fig1c2")     # (another folder: a variant, to look at)
    info = json.load(open(C2 / "fig1c2.json"))
    secs = info["sections"]
    damage = {13: "frontal halves apart", 59: "cortices apart"}
    sx0, gap, hrow = 26.5, 2.0, 20.0
    sc = min((80.0 - sx0 - gap * (len(secs) - 1)) / sum(s_["canvas_px"][1] for s_ in secs),
             hrow / max(s_["canvas_px"][0] for s_ in secs))          # mm per px
    xs_ = [sx0]
    for s_ in secs[:-1]:
        xs_.append(xs_[-1] + s_["canvas_px"][1] * sc + gap)
    for s_, xx in zip(secs, xs_):
        xm = xx + s_["canvas_px"][1] * sc / 2
        f.text(xm, y + 1.75, f"AP {s_['ap_mm']:.1f} mm", 6.0, DARK, align="center", valign="middle")
        f.text(xm, y + 4.3, damage.get(s_["n"], ""), 6.0, GREY, align="center", valign="middle")
    rows = (("One plane for the section", "DeepSlice", BLUE, "deepslice", False),
            ("A plane for each piece, bent to the tissue", "DEPTH", VERM, "depth", True))
    for i, (title, who, col, nm, per) in enumerate(rows):
        yt = y + 8.3 + i * (hrow + 3.6)
        f.text(4.0, yt, who, 6.0, col, bold=True, valign="middle")
        f.text(4.0 + f.text_width(who, 6.0, bold=True) + 1.2, yt, title, 6.0, DARK, valign="middle")
        yi = yt + 1.8
        if (C2 / f"brain_{nm}.png").exists():
            # 6 Dec 2026: the atlas's own brain, rendered and cut by the plane(s) (analysis/v12_fig1c_brain.py)
            bm = np.asarray(Image.open(C2 / f"brain_{nm}.png").convert("RGB"))
            bw = 21.5
            bh = bw * bm.shape[0] / bm.shape[1]
            f.image(0.6, yi + (hrow - bh) / 2, bw, bh, bm)
        else:
            _brain_schematic(f, 11.0, yi + hrow / 2 + 1.0, 0.98, col, per)
        f.arrow(22.3, yi + hrow / 2, 25.3, yi + hrow / 2, col, 0.3, 0.9)
        for s_, xx in zip(secs, xs_):
            hp, wp = s_["canvas_px"]
            im = np.asarray(Image.open(C2 / f"s{s_['n']:03d}_{nm}.png").convert("RGB"))
            f.image(xx, yi + (hrow - hp * sc) / 2, wp * sc, hp * sc, im)
    s_, xx = secs[-1], xs_[-1]
    L_ = 2000.0 / info["um_per_px"] * sc
    xr, yb = xx + s_["canvas_px"][1] * sc - 0.5, y + 8.3 + (hrow + 3.6) + 1.8 + hrow + 1.4
    f.line(xr - L_, yb, xr, yb, DARK, 0.5)
    f.text(xr - L_ / 2, yb - 0.8, "2 mm", 5.0, DARK, align="center")


def fig1c_one(f, y):
    # the section of steps 4-5 (run E, slide 2), re-registered 4 Dec with e35bd90; both drawn at one scale on canvases
    # wide enough for DeepSlice's outline (analysis/v12_fig1c_runE.py); DeepSlice 1.2.8 as for Fig. 4d
    C1 = OUT / "src" / "fig1c"
    info = json.load(open(C1 / "fig1c.json"))
    f.text(5.0, y + 1.75, f"AP {info['ap_mm']:.1f} mm, hemispheres apart and a fragment", 6.0, GREY, valign="middle")
    rows = (("One plane for the section (DeepSlice)", BLUE, "fig1c_deepslice.png"),
            ("A plane for each piece (DEPTH)", VERM, "fig1c_depth.png"))
    for i, (title, col, fn) in enumerate(rows):
        yy = y + 5.0 + i * 26.5
        f.text(42.0, yy, title, 6.0, col, bold=True, align="center", valign="top")
        X, Y, W, H = fit_image(f, C1 / fn, 4.0, yy + 3.0, 76.0, 22.5)
        if i == 1:
            hp, wp = info["canvas_px"]
            f.line(X + W - 1.0 - 2000.0 / info["um_per_px"] * W / wp, Y + H - 0.6, X + W - 1.0, Y + H - 0.6, DARK, 0.5)
            f.text(X + W - 1.0 - 1000.0 / info["um_per_px"] * W / wp, Y + H - 1.3, "2 mm", 5.0, DARK, align="center")


# ------------------------------------------------------------------------------------------------ Fig. 2
HEAD_DOTS = ("#0072b2", "#009e73", "#e69f00")     # the maps' own head dots (draft 10's 4b): main, side, mask
NET_BG, NET_BOX = "#f0f0f0", "#8c8c8c"


def net_strip(f, x, y, w, h, blocks, heads=(), size=5.5):
    """A narrow network schematic (Fig. 2a, d, 4 Dec): a grey container tagged "network" above, its
    blocks stacked top to bottom with small arrows, then the heads (name + the dot colour of the maps each gives).
    Block names only, as in the Methods; the full diagrams stay in ED 8d and ED 10a."""
    f.text(x + w / 2, y - 1.3, "network", size, GREY, italic=True, align="center", valign="middle")
    f.rect(x, y, w, h, fill=NET_BG, radius=1.0)
    n = len(blocks) + (1 if heads else 0)
    lead = size * figlib.PT * 1.15
    gap = 1.6                                    # room for the arrow between blocks
    hh = 3.0 if heads else 0.0
    heads_h = len(heads) * hh + max(0, len(heads) - 1) * 0.45
    bh = (h - 1.4 - (n - 1) * gap - heads_h) / len(blocks)
    yy = y + 0.7
    for i, lines in enumerate(blocks):
        f.rect(x + 0.8, yy, w - 1.6, bh, fill="#ffffff", stroke=NET_BOX, width=0.25, radius=0.7)
        for j, s in enumerate(lines):
            f.text(x + w / 2, yy + bh / 2 + (j - (len(lines) - 1) / 2) * lead, s, size, DARK, align="center",
                   valign="middle")
        yy += bh
        if i < n - 1:
            f.arrow(x + w / 2, yy + 0.15, x + w / 2, yy + gap - 0.15, DARK, 0.25, 0.6)
            yy += gap
    for name, col in heads:
        f.rect(x + 0.8, yy, w - 1.6, hh, fill="#ffffff", stroke=NET_BOX, width=0.25, radius=0.7)
        f.circle(x + 2.4, yy + hh / 2, 0.75, fill=col)
        f.text(x + 3.7, yy + hh / 2, name, size, DARK, valign="middle")
        yy += hh + 0.45


FIG2_FULL = True     # 5 Dec 2026 (Ryoma): both networks' full diagrams in Fig. 2 (draft 10's 4a/4b), not the strips


def fig2(f):
    if not FIG2_FULL:
        return fig2_compact(f)
    # a: DEPTH-section, the full diagram with its maps (draft 10's 4b)
    f.label(0, 0, "a")
    f.text(5, 1.7, "DEPTH-section: an atlas point and its uncertainty for every 100-µm cell", 7.0, DARK, bold=True,
           valign="middle")
    _, ha = put(f, crop("Fig4.png", 0, 62.6, 180, 101.0), 0, 4.2)
    # where the network ends: the plane fit (b) is geometry
    yn = 4.2 + ha + 1.6
    f.line(0, yn, 180, yn, GREY, 0.3, dash=(3, 2))
    f.text(179.0, yn - 1.5, "network", 5.5, GREY, italic=True, align="right", valign="middle")
    f.text(179.0, yn + 1.7, "geometry", 5.5, GREY, italic=True, align="right", valign="middle")
    # b: the plane left to geometry - each piece fitted on its own (ED Fig. 7a, steps 3 and 4)
    yb = yn + 2.2
    f.label(0, yb, "b")
    f.text(5, yb + 1.7, "Geometry: a plane for each piece", 7.0, DARK, bold=True, valign="middle")
    _, hb = put(f, crop("ExtDataFigM7.png", 84.8, 8.0, 177.7, 47.0), 0, yb + 6.0, scale=0.80)
    # c: does the predicted uncertainty track the error? two compact plots beside b
    xc = 97.0
    f.label(xc, yb, "c")
    fig2c(f, yb + 6.5, x1=xc + 10.0, w1=29.0, x2=xc + 54.0, w2=28.0, h=hb - 10.5, xlab2="Section mean b (µm)",
          key_low=True)
    # d: DEPTH-slide, the full diagram with its maps (draft 10's 4a)
    yd = yb + 6.0 + hb + 3.0
    f.label(0, yd, "d")
    f.text(5, yd + 1.7, "DEPTH-slide: a centre and an offset for every pixel, sections by voting", 7.0, DARK, bold=True,
           valign="middle")
    put(f, crop("Fig4.png", 0, 4.0, 180, 57.6), 0, yd + 3.0)


def fig2_compact(f):
    # a: DEPTH-section, image -> network (compact; full diagram in ED 8d) -> its maps (draft 10's 4b maps, full size)
    f.label(0, 0, "a")
    f.text(5, 1.7, "DEPTH-section: an atlas point and its uncertainty for every 100-µm cell", 7.0, DARK, bold=True,
           valign="middle")
    si = 0.70                                    # the input section only (the maps keep their size)
    wi, hi = put(f, crop("Fig4.png", 1.8, 68.8, 28.2, 95.2), 0, 15.6, scale=si)
    f.text(wi / 2, 10.0, "Section,", 6.0, DARK, align="center", valign="middle")
    f.text(wi / 2, 12.6, "25-µm canvas", 6.0, DARK, align="center", valign="middle")
    f.text(wi / 2, 15.6 + hi + 2.0, "512 × 512 px", 5.5, GREY, align="center", valign="middle")
    yc = 15.6 + hi / 2
    xs, ws = 21.9, 19.0
    f.arrow(wi + 0.5, yc, xs - 0.4, yc, DARK, 0.3, 0.9)
    net_strip(f, xs, 11.0, ws, 29.4, [("ConvNeXt-T", "encoder"), ("Feature-pyramid", "decoder")],
              heads=[("Main head", HEAD_DOTS[0]), ("Side head", HEAD_DOTS[1]), ("Mask head", HEAD_DOTS[2])])
    xm = xs + ws + 3.3
    f.arrow(xs + ws + 0.4, yc, xm - 0.6, yc, DARK, 0.3, 0.9)
    wm, hm = put(f, crop("Fig4.png", 121.0, 62.6, 180, 101.0), xm, 5.0)
    # where the network ends: the plane fit (b) is geometry
    xb0 = 105.4
    xl = (xm + wm + xb0) / 2
    f.line(xl, 3.0, xl, 43.0, GREY, 0.3, dash=(3, 2))
    f.text(xl - 1.0, 42.3, "network", 5.5, GREY, italic=True, align="right", valign="middle")
    f.text(xl + 1.0, 42.3, "geometry", 5.5, GREY, italic=True, valign="middle")
    # b: the plane left to geometry - each piece fitted on its own (ED Fig. 7a, steps 3 and 4)
    f.label(xb0, 0, "b")
    f.text(xb0 + 5, 1.7, "Geometry: a plane for each piece", 7.0, DARK, bold=True, valign="middle")
    put(f, crop("ExtDataFigM7.png", 84.8, 8.0, 177.7, 47.0), xb0, 6.0, scale=0.80)
    # c: does the predicted uncertainty track the error? (training PC)
    yc2 = 46.0
    f.label(0, yc2, "c")
    fig2c(f, yc2)
    # d: DEPTH-slide (draft 10's 4a, lower row, its four panels at 0.86) with the network between overview and outputs
    yd = 75.0
    f.label(0, yd, "d")
    f.text(5, yd + 1.7, "DEPTH-slide: a centre and an offset for every pixel, sections by voting", 7.0, DARK, bold=True,
           valign="middle")
    s = 0.86
    y0 = yd + 4.5
    panels = [(1.6, 42.9), (46.8, 88.1), (91.9, 133.2), (137.1, 178.3)]
    pw = (42.9 - 1.6) * s
    ybox0, ybox1 = y0 + (41.2 - 36.5) * s, y0 + (56.1 - 36.5) * s
    ym = (ybox0 + ybox1) / 2
    xs = [0.0, 0.0, 0.0, 0.0]
    xs[0] = 0.0
    xnet = pw + 3.6
    wnet = 22.0
    xs[1] = xnet + wnet + 3.6
    xs[2] = xs[1] + pw + 3.6
    xs[3] = 180.0 - pw
    for (a0, a1), x in zip(panels, xs):
        put(f, crop("Fig4.png", a0, 36.5, a1, 57.0), x, y0, scale=s)
    f.arrow(pw + 0.5, ym, xnet - 0.5, ym, DARK, 0.3, 0.9)
    net_strip(f, xnet, ybox0, wnet, ybox1 - ybox0, [("Residual encoder",), ("Dilated context",), ("U-Net decoder, head",)],
              size=5.0)
    f.arrow(xnet + wnet + 0.5, ym, xs[1] - 0.5 + 0.3 * s, ym, DARK, 0.3, 0.9)
    f.arrow(xs[1] + pw + 0.3, ym, xs[2] - 0.2, ym, DARK, 0.3, 0.9)
    xl = (xs[2] + pw + xs[3]) / 2
    f.arrow(xs[2] + pw + 0.3, ym, xs[3] - 0.2, ym, DARK, 0.3, 0.9)
    f.line(xl, y0 + 0.5, xl, ybox1 + 3.2, GREY, 0.3, dash=(3, 2))
    f.text(xl - 1.0, ybox1 + 2.4, "network", 5.5, GREY, italic=True, align="right", valign="middle")
    f.text(xl + 1.0, ybox1 + 2.4, "voting", 5.5, GREY, italic=True, valign="middle")


def fig2c(f, yc, x1=13.0, w1=70.0, x2=108.0, w2=70.0, h=16.5,
          xlab2="Mean predicted b of the section (µm)", key_low=False):
    """Fig. 2c (item 21, 4 Dec): the predicted scale b against the actual error. Left: per 100-um cell,
    20 equal-count bins of b, median error and its quartiles; Allen test split and the damage benchmark. Right: per
    section on DeepSlice's ground truth, mean b against the placement error (eq. 7), with the 90th percentiles."""
    import csv
    src = OUT / "src" / "item21"
    rows = list(csv.DictReader(open(src / "binned.csv")))
    summ = json.load(open(src / "summary.json"))
    # ---- left: per cell
    ax = f.axes(x1, yc + 2.0, w1, h, (50, 600), (40, 1000), xticks=(50, 100, 200, 500),
                yticks=(50, 100, 200, 500, 1000), xlabel="Predicted b (µm)", ylabel="Error (µm)",
                xlog=True, ylog=True, size=5.5)
    ax.plot((50, 600), (50, 600), GREY, 0.3, dash=(3, 2))
    f.text(ax.X(560), ax.Y(560) - 0.8, "error = b", 5.0, GREY, align="right", valign="bottom")
    for key, name, dash, lx in (("allen_test", "Allen test split", None, 0),
                                ("damage", "Damage benchmark", (3, 1.5), 1)):
        r = [q for q in rows if q["set"] == key]
        bx = [float(q["b_median"]) for q in r]
        lo = [float(q["err_p25"]) for q in r]
        hi = [float(q["err_p75"]) for q in r]
        md = [float(q["err_median"]) for q in r]
        band = [(ax.X(a), ax.Y(b)) for a, b in zip(bx, hi)] + [(ax.X(a), ax.Y(b)) for a, b in zip(bx[::-1], lo[::-1])]
        f.polygon(band, fill=VERM, alpha=0.16 if lx == 0 else 0.09)
        ax.plot(bx, md, VERM, 0.6, dash=dash)
        rho = summ[key]["spearman_cells"]
        yy = yc + 3.0 + lx * 3.0
        kx = ax.x + 2.0
        if key_low:                                # compact plots (5 Dec): the key in the empty lower right
            yy, kx = ax.y - 5.0 + lx * 2.6, ax.x + 2.0      # above the axes
        f.line(kx, yy, kx + 4.0, yy, VERM, 0.6, dash=dash)
        f.text(kx + 5.0, yy, name, 5.5, DARK, valign="middle")
    # ---- right: per section
    rs = list(csv.DictReader(open(src / "per_section_b.csv")))
    b = np.array([float(q["mean_b"]) for q in rs])
    e = np.array([float(q["err_depth_0_3_0"]) for q in rs])
    bx = f.axes(x2, yc + 2.0, w2, h, (80, 4000), (30, 2500), xticks=(100, 300, 1000, 3000),
                yticks=(50, 100, 200, 500, 1000), xlabel=xlab2,
                ylabel="Placement error (µm)", xlog=True, ylog=True, size=5.5)
    pb, pe = np.percentile(b, 90), np.percentile(e, 90)
    bx.plot((pb, pb), (30, 2500), GREY, 0.3, dash=(3, 2))
    bx.plot((80, 4000), (pe, pe), GREY, 0.3, dash=(3, 2))
    bx.scatter(b, e, VERM, r=0.32, alpha=0.55)
    ps = summ["per_section_gt"]
    n_hit = int(round(ps["mean_b"]["share_of_worst_10pct_in_top_10pct_b"] * 16))
    ny = bx.y + bx.h - 1.0
    if key_low:
        ny = bx.y - 1.0
    f.text(bx.X(3800), ny, "dashed: 90th percentiles", 5.0, GREY, align="right", valign="bottom")


# ------------------------------------------------------------------------------------------------ Fig. 3
ABL_RUNS = (("released", "DEPTH", VERM), ("abl_nodamage", "Without generated damage", "#9a9a9a"),
            ("abl_oneplane", "One plane per image", DARK))
ABL_ROWS = (("gt", "Ground truth"), ("intact", "Intact"), ("midline_split", "Hemispheres apart"),
            ("four_piece", "Four pieces"), ("one_hemisphere", "One hemisphere"), ("fragment", "Wedge missing"),
            ("tears_holes", "Tears and holes"), ("combined", "Apart + tears"))


def fig3b(f, x0, y0):
    """Fig. 3b (item 22, 4 Dec): the two ablations against the released network, all three scored the same
    way (float weights in torch, research pipeline; not the shipped package's numbers). Rows: DeepSlice's ground truth
    (315 sections, per section) and the damage benchmark's seven types (314-315 images each, per piece). Median and
    25th-75th percentiles, log axis."""
    import csv
    src = OUT / "src" / "item22"
    gt = list(csv.DictReader(open(src / "per_section_errors_ablations.csv")))
    dm = list(csv.DictReader(open(src / "damage_per_image_ablations.csv")))

    def vals(row, run):
        if row == "gt":
            v = [q[f"err_{run}"] for q in gt]
        else:
            v = [q[f"err_{run}_pieces"] for q in dm if q["type"] == row]
        return np.array([float(a) for a in v if a not in ("", "nan")])

    for k, (_, name, col) in enumerate(ABL_RUNS):
        yy = y0 + 2.2 + k * 2.8
        _abl_mark(f, x0 + 2.0, yy, k, col)
        f.line(x0 + 0.2, yy, x0 + 3.8, yy, col, 0.5)
        f.text(x0 + 5.0, yy, name, 5.5, DARK, valign="middle")
    n = len(ABL_ROWS)
    ax = f.axes(x0 + 21.0, y0 + 10.5, 37.0, 33.0, (60, 20000), (0.4, n + 0.6), xticks=(100, 1000, 10000),
                xticklabels=("100", "1,000", "10,000"), xlabel="Error (µm)", xlog=True, size=5.5)
    for t in (100, 1000, 10000):
        f.line(ax.X(t), ax.y, ax.X(t), ax.y + ax.h, "#e4e4e4", 0.2)
    f.line(ax.x, ax.Y(n - 0.5), ax.x + ax.w, ax.Y(n - 0.5), GREY, 0.25, dash=(2, 1.5))
    for i, (key, lab) in enumerate(ABL_ROWS):
        yc = ax.Y(n - i)
        f.text(ax.x - 1.2, yc, lab, 5.5, DARK, align="right", valign="middle")
        for k, (run, _, col) in enumerate(ABL_RUNS):
            v = vals(key, run)
            q1, md, q3 = np.percentile(v, [25, 50, 75])
            yk = yc + (k - 1) * 1.15
            f.line(ax.X(q1), yk, ax.X(q3), yk, col, 0.45)
            _abl_mark(f, ax.X(md), yk, k, col)
    f.text(ax.x + ax.w - 0.5, ax.Y(n - 0.5) + 0.5, "Damage benchmark", 5.0, GREY, align="right", valign="top")


def _abl_mark(f, x, y, k, col):
    if k == 0:
        f.circle(x, y, 0.55, fill=col)
    elif k == 1:
        f.rect(x - 0.5, y - 0.5, 1.0, 1.0, fill=col)
    else:
        f.polygon([(x, y - 0.65), (x + 0.65, y), (x, y + 0.65), (x - 0.65, y)], fill=col)


def fig3(f):
    # a: the generator - draft 10's 4c, a small gallery (ED Fig. 8a, its first two columns) and ED Fig. 8d
    f.label(0, 0, "a")
    put(f, crop("Fig4.png", 0, 130.0, 66.0, 178.5, [letter_box(0, 130.0)]), 0, 0)
    put(f, crop("v11/ExtDataFig8.png", 0, 0, 90.5, 54.1, [letter_box(0, 0)]), 79.0, 0.5)   # 5 Dec: with the second row's captions
    put(f, crop("v11/ExtDataFig8.png", 0, 206.0, 180, 247.0, [letter_box(0, 206.0)]), 0, 56.0)
    # b: ablations (training PC)
    yb = 99.5
    f.label(0, yb, "b")
    fig3b(f, 4.0, yb + 1.0)
    # c: distance to each expert (draft 10's 4d); d: error by region and series (draft 10's 4e). Both plot DEPTH's
    # network plane per section, labelled "DEPTH, single plane" (5 Dec 2026, Ryoma's test-set decision)
    import fig4_v10
    keep = fig4_v10.DEPTH_LAB
    fig4_v10.DEPTH_LAB = "DEPTH, single plane"
    try:
        f.label(66.0, yb, "c")
        put(f, crop("Fig4.png", 66.0, 130.0, 180, 184.0, [letter_box(66.0, 130.0), letter_box(68.5, 130.0)]), 66.0, yb)
        yd = yb + 56.0
        f.label(0, yd, "d")
        put(f, crop("Fig4.png", 0, 186.0, 180, 224.5, [letter_box(0, 186.0)]), 0, yd)
    finally:
        fig4_v10.DEPTH_LAB = keep


# ------------------------------------------------------------------------------------------------ Fig. 4
EX = ((7, "Bulb halves apart"), (17, "Frontal halves apart"), (65, "Tissue missing"), (79, "Cerebellum apart"))


def examples(f, x0, y, cw, ch, gap=1.0, size=5.5):
    """Our damaged sections: DeepSlice (top row) and the DEPTH pipeline (bottom row), 25 Nov brain."""
    for j, (n, what) in enumerate(EX):
        ap = AP.get(str(n))
        cx = x0 + j * (cw + gap) + cw / 2
        f.text(cx, y + 0.6, what, size, DARK, align="center", valign="top")
        if ap is not None:
            f.text(cx, y + 3.0, f"AP {ap:.1f} mm", size, GREY, align="center", valign="top")
    for i, (meth, col, suf) in enumerate((("DeepSlice", BLUE, "deepslice"), ("DEPTH", VERM, "pipeline"))):
        yy = y + 6.0 + i * (ch + gap)
        f.text(x0 - 2.0, yy + ch / 2, meth, size, col, bold=True, align="center", valign="bottom", rotate=-90)
        for j, (n, _w) in enumerate(EX):
            X, Y, W, H = fit_image(f, RENDER / f"s{n:03d}_{suf}.png", x0 + j * (cw + gap), yy, cw, ch)
            if suf == "deepslice" and n == 79:
                f.text(X + W / 2, Y + H / 2, "plane outside the atlas", 5.0, BLUE, align="center", valign="middle")


F5 = "v12src/Fig5_latest.png"   # draft 10's Fig. 5 redrawn 4 Dec from the 29 Oct brain re-registered with e35bd90


E8_ROW_G = 34.435   # mm, height of Fig. 4g (examples row); checked against the images in fig4()


def _e8():
    """E8 gt_1 benchmark (8 Dec 2026, approved): rows and example images from analysis/fig_e8_benchmark_draft.py."""
    sys.path.insert(0, str(HERE / "analysis"))
    import fig_e8_benchmark_draft as B
    return B


def e8_paired(f, B, x0, y0, w, h, title, g, ylab):
    """Expert vs expert beside DEPTH vs experts (mean of its distances to the two), paired by section."""
    mm = np.array([r["maker_vs_maker"] for r in g])
    dm = np.array([r["depth"] for r in g])
    ax = f.axes(x0, y0, w, h, (-0.6, 1.6), (0, 900), xticks=(0, 1), yticks=(0, 300, 600, 900),
                xticklabels=["Experts", "DEPTH"], ylabel=ylab, size=6)
    f.text(x0 + w / 2, y0 - 2.5, title, 6.5, DARK, align="center")
    for a_, b_ in zip(mm, dm):
        ax.plot([0, 1], [a_, b_], color=B.LIGHT, width=0.3)
    ax.scatter(np.zeros(len(mm)), mm, color=B.GREY, r=0.6, alpha=1, stroke="#ffffff")
    ax.scatter(np.ones(len(dm)), dm, color=VERM, r=0.6, alpha=1, stroke="#ffffff")
    for x, v, c in ((0, mm, B.GREY), (1, dm, VERM)):
        ax.plot([x - 0.25, x + 0.25], [np.median(v)] * 2, color=c, width=0.8)
    # paired two-sided Wilcoxon, experts vs DEPTH, as stars over a bracket (9 Dec 2026, user; no printed numbers)
    from scipy.stats import wilcoxon
    p = float(wilcoxon(dm, mm).pvalue)
    st_ = "****" if p < 1e-4 else "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"
    yb, yt = ax.Y(830), ax.Y(870)
    f.line(ax.X(0), yb, ax.X(0), yt, DARK, 0.25)
    f.line(ax.X(0), yt, ax.X(1), yt, DARK, 0.25)
    f.line(ax.X(1), yt, ax.X(1), yb, DARK, 0.25)
    f.text(ax.X(0.5), yt - (0.6 if st_ == "ns" else 0.2), st_, 6.0, DARK, align="center", valign="bottom")
    print(f"  Fig. 4e {title}: n {len(g)}, Wilcoxon P {p:.4f} -> {st_}")


def e8_examples(f, B, y, img_w=27.5, gap=2.0, top=5.0):
    """Intact and damaged example: borders (expert 1 reddish purple #cc79a7, expert 2 yellow, DEPTH vermilion), then the per-pixel
    disagreement maps expert vs expert and DEPTH vs experts on one colour scale. Returns the row height."""
    hmax = max(img_w * im.shape[0] / im.shape[1] for _t, ims in B.EX for im in ims)
    for i, (title, ims) in enumerate(B.EX):
        x0 = 4.0 + i * 89.0
        f.text(x0, y + 1.8, title.replace(" example", ""), 6.5, DARK, bold=True, valign="middle")
        for j, (im, cap) in enumerate(zip(ims, ("Borders", "Expert vs expert", "DEPTH vs experts"))):
            x = x0 + j * (img_w + gap)
            h = img_w * im.shape[0] / im.shape[1]
            f.image(x, y + top + (hmax - h) / 2, img_w, h, im)
            f.text(x + img_w / 2, y + top + hmax + 2.4, cap, 5.8, DARK, align="center", valign="middle")
    ly = y + top + hmax + 6.6
    f.text(4.0, ly, "Borders:", 5.8, DARK, valign="middle")
    for k, (txt, c) in enumerate((("Expert 1 (pink)", "#cc79a7"), ("Expert 2 (yellow)", "#a89400"), ("DEPTH", VERM))):
        f.text(14.0 + k * 21.0, ly, txt, 5.8, c, bold=True, valign="middle")
    cb = figlib.colormap(np.linspace(0, B.VMAX, 256)[None, :].repeat(6, 0), 0, B.VMAX)
    cb = (cb * 255 if cb.max() <= 1 else cb).astype(np.uint8)
    cx = 128.0
    f.image(cx, ly - 1.3, 40.0, 2.4, cb)
    for v in (0, 500, 1000):
        f.text(cx + 40.0 * v / B.VMAX, ly + 3.0, f"{v:,}", 5.5, DARK, align="center", valign="middle")
    f.text(cx - 2.0, ly, "Disagreement (µm)", 5.8, DARK, align="right", valign="middle")
    return top + hmax + 11.0


def fig4(f):
    # Revised request: a-c the damage benchmark (draft 10's 5a-c); d our damaged sections; e E8 paired plots;
    # f series (5e); g E8 examples; h outline fit and torn piece (5f, 5g)
    f.label(0, 0, "a")
    put(f, crop(F5, 0, 0, 58.5, 50.0, [letter_box(0, 0)]), 0, 0)
    f.label(60.0, 0, "b")
    put(f, crop(F5, 60.0, 0, 180, 49.0, [letter_box(60.0, 0)]), 60.0, 0)
    y = 51.0
    f.label(0, y, "c")
    put(f, crop(F5, 0, 51.0, 58.5, 90.5, [letter_box(0, 51.0)]), 0, y)
    f.label(60.0, y, "d")
    examples(f, 67.0, y, 27.0, 19.5)
    # 5 Dec 2026: the grouping bars (old f) dropped - ED Fig. 10d has them
    # 8 Dec 2026 (approved): E8 gt_1 benchmark replaces the e placeholder; examples a new row g; old g -> h
    B = _e8()
    y = 97.0
    f.label(0, y, "e")
    e8_paired(f, B, 15.0, y + 5.5, 27.0, 29.0, "Intact", B.intact, "Atlas distance (µm)")
    e8_paired(f, B, 56.0, y + 5.5, 27.0, 29.0, "Damaged", B.damaged, "")
    f.label(89.5, y, "f")
    put(f, crop(F5, 0, 92.0, 90.5, 132.0, [letter_box(0, 92.0)]), 89.5, y)
    y = 139.0
    f.label(0, y, "g")
    rg = e8_examples(f, B, y)
    if abs(rg - E8_ROW_G) > 0.01:
        print(f"WARNING Fig. 4g row is {rg:.3f} mm, E8_ROW_G = {E8_ROW_G}: set E8_ROW_G and re-run")
    y += E8_ROW_G
    f.label(0, y, "h")
    put(f, crop(F5, 92.0, 92.0, 180, 131.0, [letter_box(92.0, 92.0)]), 0, y)
    put(f, crop(F5, 0, 134.0, 80.5, 176.0, [letter_box(0, 134.0)]), 92.0, y)

# ------------------------------------------------------------------------------------------------ Fig. 5
def seam_examples(f, x0, y0, tile=11.0, gap=1.5):
    """5 Dec 2026: one typical tissue seam as three methods place it - the difference between the two fields over
    their overlap (ED Fig. 4b's maps, shared scale +/-0.12), no numbers."""
    import figs_v7 as v7
    import make_figures as mf
    from figlib import colormap
    cz = np.load(mf.ASSETS / "fig4_crops.npz")
    for i, (name, lab) in enumerate((("recalibrated lattice", "None"), ("Fiji", "Fiji"),
                                     ("FathomScan, online", "FathomScan"))):
        x = x0 + i * (tile + gap)
        f.text(x + tile / 2, y0 + 1.0, lab, 4.8, DARK, align="center", valign="middle",
               bold=name.startswith("FathomScan"))
        mm = np.clip(cz[f"mis|typical|{name}"] / 0.12, -1, 1)
        f.image(x, y0 + 2.4, tile, tile, colormap(mm, -1, 1, v7.DIVERGING))
        f.rect(x, y0 + 2.4, tile, tile, stroke="#d0d0d0", width=0.15)
    f.text(x0, y0 + 2.4 + tile + 1.6, "Difference across the seam", 4.8, GREY, valign="middle")


def flat_examples(f, x0, y0, tile=16.0, gap=1.0):
    """5 Dec 2026: the same stitched region with each flat-field correction (ED Fig. 4's crops), in one row."""
    import make_figures as mf
    cz = dict(np.load(mf.ASSETS / "fig4_crops.npz"))
    cz.update(np.load(mf.ASSETS / "fig3_cidre_crop.npz"))
    cm = json.loads((mf.ASSETS / "fig4_crops.json").read_text())
    lo, hi = cm["flat_range"]
    for i, (name, lab) in enumerate((("none", "None"), ("BaSiC", "BaSiC"), ("FathomScan", "FathomScan"))):
        x = x0 + i * (tile + gap)                          # one row; CIDRE's example dropped (user, 5 Dec)
        y = y0
        im = np.clip((cz[f"flat|{name}"] - lo) / (hi - lo), 0, 1)
        f.image(x, y + 2.4, tile, tile, (np.repeat(im[..., None], 3, -1) * 255).astype(np.uint8))
        f.text(x + tile / 2, y + 1.0, lab, 4.8, DARK, align="center", valign="middle", bold=name == "FathomScan")
    f.scalebar(x0 + tile - 1.0, y0 + 2.4 + tile - 1.4, 500 / (cm["flat_px"] * 1.69) * tile, "500 µm", size=4.5)


def fig5(f):
    # 5 Dec 2026 re-layout, to give the VS120 comparison (E1) a full row: a the slide and its focus map
    #, b variogram, c the focus scheme; d frontier, e accuracy, f time per field, g time
    # against area (both narrowed, fig1_v10.PHASES_W/SCALING_W); h seams; i flat field; j VS120
    f.label(0, 0, "a")                                     # a in two rows: the slide over its focus map (5 Dec)
    import fig2_v10
    fig2_v10.surface_b2(f, 1.5, 6.5, w=40.0)              # VS120 slide B2 (user, 5 Dec); type stays 5-6 pt
    f.label(51.0, 0, "b")
    put(f, crop("Fig2.png", 126.5, 0, 180, 48.5, [(126.5, 0, 131.5, 5.0)]), 52.0, 3.0)
    f.label(112.0, 0, "c")
    fig2_v10.controller(f, 117.0, 3.5)                     # drawn natively (was a crop of draft 10's 2c)
    fig2_v10.predict_key(f, 117.0, 37.5, w=61.0)           # how the prediction is made, under the tiers (user, 5 Dec)
    y = 60.0
    f.label(0, y, "d")
    put(f, crop("Fig2.png", 96.5, 50.0, 134.0, 92.0, [letter_box(96.5, 52.0), letter_box(133.5, 52.0)]), 0, y)
    f.label(38.0, y, "e")
    put(f, crop("Fig2.png", 134.0, 50.0, 180, 92.0, [(134.0, 50.0, 140.0, 57.0)]), 38.0, y)
    f.label(84.5, y, "f")
    import fig1_v10                                        # f, g drawn natively, as tall as d and e (5 Dec)
    fig1_v10.phases(f, 94.0, y + 7.5, 32.0, 24.0)
    f.label(130.5, y, "g")
    fig1_v10.scaling(f, 141.0, y + 7.5, 35.0, 24.0)
    y = 104.0
    f.label(0, y, "h")
    put(f, crop("Fig3.png", 0, 0, 40.0, 29.0, [letter_box(0, 0)]), 0, y)
    seam_examples(f, 1.0, y + 28.5)
    put(f, crop("Fig3.png", 54.0, 0, 128.0, 44.5, [letter_box(123.0, 0)]), 40.0, y)
    put(f, crop("Fig3.png", 128.0, 0, 180, 44.5), 113.0, y)
    # i: flat-field correction against BaSiC and CIDRE (was ED Fig. 4d, e)
    y = 152.5
    f.label(0, y, "i")
    put(f, crop("Fig3.png", 72.0, 51.0, 180, 89.0, [letter_box(72.0, 51.0)]), 0, y)
    flat_examples(f, 106.0, y + 5.0, tile=23.5, gap=1.2)
    # j: the Olympus VS120 on the same slides (E1; data 8 Dec 2026, drawn by fig5j_vs120.py, analysis/vs120)
    import fig5j_vs120
    fig5j_vs120.vs120_row(f, 191.5)


# ------------------------------------------------------------------------------------------------ Extended Data
def ed1(f):
    # the window screenshot (b) cut (4 Dec): a only, its letter dropped
    put(f, crop("ExtDataFig1.png", 0, 0, 180, 69.5, [letter_box(0, 0)]), 0, 0)   # 6 Dec: + the tissue survey's lane


def ed2(f):
    # j, k (the lock through the day) cut (4 Dec)
    put(f, crop("ExtDataFigM2.png", 0, 0, 180, 143.6), 0, 0)


def ed3(f):
    # a: the ablations without the three rows that changed no field (no plane, no escalation, no weak-peak clamp),
    # cut out of the image; b-h cut (4 Dec); b: replay against the instrument (draft 10's 2d)
    # a drawn natively since 5 Dec 2026 (CIs on the times, brackets with stars, no printed numbers)
    import ed_v10_routes
    ed_v10_routes.ablation_panel(f, 0.0, 0.0)
    f.label(0, 0, "a")
    f.label(127.0, 0, "b")
    put(f, crop("Fig2.png", 62.0, 50.0, 96.5, 92.0, [(62.0, 50.0, 64.0, 56.0)]), 132.5, 0)


ED4_SEAM_ONLY = True   # 5 Dec 2026 (user): old a (offset arrows) removed, old c (raw illumination) is
                       # now ED 6a's first row; ED 4 is the one seam as each method places it, no letter, no printed errors


def ed4(f):
    if ED4_SEAM_ONLY:
        import ed_v10_seams
        ed_v10_seams.SEAM_NONUM = True
        base = ed_v10_seams.BASE_LAB
        ed_v10_seams.BASE_LAB = ["None", "(stage grid)"]     # 5 Dec 2026 (user): the baseline named as in Fig. 5h
        try:
            ed_v10_seams._seam_methods(f, 0.0, 0.0, 180.0)
        finally:
            ed_v10_seams.SEAM_NONUM = False
            ed_v10_seams.BASE_LAB = base
        return
    # a, b kept; c, d (seams at 5% and 10% overlap) cut (4 Dec); c-e: draft 10's 3d-f
    put(f, crop("ExtDataFigM4.png", 0, 0, 180, 42.0), 0, 0)
    y = 44.0
    f.label(0, y, "c")
    put(f, crop("Fig3.png", 0, 51.0, 70.0, 78.0, [letter_box(0, 51.0)]), 0, y)
    # old d (seam brightness against BaSiC and CIDRE) and e (the example crops) moved to Fig. 5i (5 Dec 2026)


def ed6(f):
    # 5 Dec 2026 (user): the one-focus-height Launcher run is left out of every panel
    import ed_v10_routes, ed_v10_pieces, fig_h2h, fig3_v9
    NOAF = "Zaber Launcher, no AF"
    keep = (ed_v10_routes.TOOLS, fig_h2h.TOOLS, set(ed_v10_pieces.D_DROP), fig3_v9.I_TOOLS)
    # and "HL04" (a product name) reads "laser autofocus" (5 Dec 2026, user)
    ed_v10_routes.TOOLS = [(k, lab.replace("HL04 autofocus", "laser autofocus")) for k, lab in keep[0] if k != NOAF]
    fig_h2h.TOOLS = [(k, lab.replace("HL04 autofocus", "laser autofocus")) for k, lab in keep[1] if k != NOAF]
    ed_v10_pieces.D_DROP = {NOAF}
    fig3_v9.I_TOOLS = tuple(t for t in keep[3] if t != NOAF)
    ed_v10_routes.RAW_ROW = ED4_SEAM_ONLY        # old ED 4c as ED 6a's first row (5 Dec 2026)
    try:
        _ed6(f)
    finally:
        ed_v10_routes.TOOLS, fig_h2h.TOOLS, ed_v10_pieces.D_DROP, fig3_v9.I_TOOLS = keep
        ed_v10_routes.RAW_ROW = False


def _ed6(f):
    # a-d kept (a redrawn without the laser spot, 4 Dec); e, f: draft 10's 3h, 3i (3j cut)
    put(f, crop("v12src/ExtDataFigM6_nospot.png", 0, 0, 180, 103.0), 0, 0)   # a: laser spot greyed (ed_v10_routes.NO_SPOT)
    y = 105.0                     # 5 Dec 2026: old c, d (nuclei against defocus) cut; e, f re-lettered c, d
    import fig_h2h
    fig_h2h.NONUM = True          # 5 Dec 2026: no printed times / medians; run dots in e, median + CI dots in f
    try:
        f.label(0, y, "c")
        put(f, crop("Fig3.png", 0, 123.0, 88.0, 173.0, [letter_box(0, 123.0)]), 0, y)
        f.label(89.0, y, "d")
        put(f, crop("Fig3.png", 89.0, 123.0, 180, 165.8, [letter_box(91.0, 123.0)]), 89.0, y)   # to 165.8: the axis labels
        f.text(89.0 + 4.5, y + 2.05, "4× objective", 6.0, DARK)   # 8 Dec 2026 (Ryoma): objective named on d and e (after the crop, which paints its letter box white)
    finally:
        fig_h2h.NONUM = False
    # e (8 Dec 2026, Ryoma): the Olympus VS120's autofocus against FathomScan, by d's ground truth (fig_vs120_focus.py)
    import fig_vs120_focus
    fig_vs120_focus.focus_panel(f, 150.0, letter="e")


ED_NO_SCHEM = True   # 5 Dec 2026 (user): the network diagrams live in Fig. 2a/2d; ED 8d removed (ED 10d is the synthetic-slide schematic, kept)


def ed8(f):
    put(f, crop("v11/ExtDataFig8.png", 0, 0, 180, 206.5 if ED_NO_SCHEM else 205.0), 0, 0)
    if ED_NO_SCHEM:
        return
    y = 207.0
    f.label(0, y, "d")
    f.text(5, y + 1.7, "DEPTH-section's network", 7.0, DARK, bold=True, valign="middle")
    put(f, crop("Fig4.png", 0, 62.6, 119.0, 99.9), 0, y + 3.8)


# ------------------------------------------------------------------------------------------------ Fig. 6
FIG6_TOP = 19.0                    # where draft 10's panel b started; its panel a (the timeline) is dropped (4 Dec)
FIG6_H = 217.0 - FIG6_TOP


def fig6(f):
    """Draft 10's Fig. 6 (figs_v9.fig6) without panel a, the click-to-3D timeline (user, 4 Dec: Fig. 1b shows the
    timeline); the rest moved up and re-lettered a-d, from assets re-made 4 Dec with the 12 Nov brain re-registered."""
    import figs_v9_acc
    import figs_v9_time
    yb = 0.0
    hbc, xc, wc = figs_v9_acc.fig6bc(f, 2, yb + 4.2)
    f.label(0, yb, "a")
    f.text(5, yb + 2.9, "Atlas window", 7.0, DARK)
    f.label(xc - 2, yb, "b")
    f.text(xc + 3, yb + 2.9, "3D explorer", 7.0, DARK)
    figs_v9_acc.pick_key(f, xc + wc, yb + 2.9)
    yd = yb + 4.2 + hbc + 3.5
    f.label(0, yd, "c")
    hd = figs_v9_time.fig6d(f, 0, yd)
    ye = yd + hd + 2.5
    f.label(0, ye, "d")
    figs_v9_acc.fig6e(f, 0, ye)


def _now_letters(draw):
    """A whole source figure drawn with its own letters at once (its merged halves shift them; _letters_last would
    draw them later, unshifted)."""
    def d(f):
        keep = f.label
        f.label = lambda x, y, s: type(f).label(f, x, y, s)
        try:
            draw(f)
        finally:
            f.label = keep
    return d


def _v9fig(key):
    import figs_v9
    draw, w, h = figs_v9.FIGURES[key]
    return _now_letters(draw), w, h


def _ed10():
    """Draft 11's ED 10: draft 10's ED 15 with the DEPTH-slide schematic below (ed_v11_schem.compose, as vectors)."""
    import ed_v11_schem
    base, w, h0 = _v9fig("ED15")
    schem, _w, h1 = ed_v11_schem.ED10_SCHEM

    def draw(f):
        base(f)
        f.p.save()
        f.p.translate(0, h0)
        keep = f.label                       # panels d and e dropped 5 Dec 2026:
        f.label = lambda x, y, s: keep(x, y, "d" if s == "f" else s)   # the schematic is now d
        try:
            schem(f)
        finally:
            f.label = keep
        f.p.restore()
    return _now_letters(draw), w, h0 + h1


FIGURES = {"1": (fig1, 180, 166.0), "2": (fig2, 180, 145.0), "3": (fig3, 180, 194.5), "4": (fig4, 180, 182.0 + E8_ROW_G),
           "5": (fig5, 180, 233.0), "ED1": (ed1, 180, 69.5), "ED2": (ed2, 180, 143.6), "ED3": (ed3, 180, 42.0),
           "ED4": (ed4, 180, 52.0 if ED4_SEAM_ONLY else 72.0), "ED6": (ed6, 180, 176.0), "ED8": (ed8, 180, 206.5),
           "6": (fig6, 180, FIG6_H),
           # Extended Data figures that draft 12 keeps whole, drawn from their sources (vector, colour rule 4 Dec)
           "ED7": _v9fig("EDM7"), "ED9": (_v9fig("ED13")[0], 180, 166.0), "ED10": _ed10()}


def _letters_last(draw):
    """Panel letters drawn after everything else (a cut panel placed later would cover them)."""
    def d(f):
        old, keep = f.label, []
        f.label = lambda x, y, s: keep.append((x, y, s))
        try:
            draw(f)
        finally:
            f.label = old
        for x, y, s in keep:
            old(x, y, s)
    return d


def main(which):
    (OUT / "small").mkdir(parents=True, exist_ok=True)
    docx = HERE / "figures" / "docx"
    for key, (draw, w, h) in FIGURES.items():
        if which and key not in which:
            continue
        stem = OUT / (f"ExtDataFig{key[2:]}" if key.startswith("ED") else f"Fig{key}")
        render(_letters_last(draw), w, h, stem)
        q = QImage(str(stem) + ".png")
        q.scaledToWidth(1800, Qt.SmoothTransformation).save(str(OUT / "small" / (stem.name + ".jpg")), "JPG", 88)
        q.scaledToWidth(q.width() // 2, Qt.SmoothTransformation).save(str(docx / ("v12_" + stem.name + ".png")))
        print("wrote", stem)


if __name__ == "__main__":
    main(sys.argv[1:])
