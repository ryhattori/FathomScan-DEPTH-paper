"""The two DEPTH schematics as editable SVG (text as text, shapes as paths, the example images embedded as PNG):
  depth_training_data.svg   how DEPTH's training sections are made (real Allen sections; synthetic ones)
  depth_placement.svg       how DEPTH places a section and a series, and FathomScan's steps after it
from schematic_assets.py's PNGs and series.json. Standard library only; a PDF and PNG copy are made with PyMuPDF
when it is installed.

    python analysis/schematic_svg.py --assets .../out/schematics --out .../DEPTH-paper-data/09_schematics
"""
from __future__ import annotations

import argparse
import base64
import json
import struct
from pathlib import Path

FONT = "Helvetica, Arial, sans-serif"
INK, GREY, LIGHT, PANEL, EDGE, ARROW = "#1f2328", "#5f6670", "#8b929b", "#f5f6f8", "#dfe2e6", "#9aa1aa"
DEPTH_BG, DEPTH_FG = "#eee8fa", "#6a4bb5"          # as Fig. 1a's "DEPTH + FathomScan · atlas" band
FS_BG, FS_FG = "#e6eefa", "#3b67ad"                # as Fig. 1a's "FathomScan · imaging" band
REAL_BG, REAL_FG = "#e4f2ef", "#257565"
RED = "#d1362f"


class Svg:
    def __init__(self, w, h):
        self.w, self.h, self.parts = w, h, []

    def add(self, s):
        self.parts.append(s)

    def rect(self, x, y, w, h, fill=PANEL, stroke=EDGE, r=10, sw=1.2):
        self.add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}" stroke="{stroke}" '
                 f'stroke-width="{sw}"/>')

    def text(self, x, y, lines, size=15, fill=INK, weight="normal", anchor="start", lh=1.3, italic=False):
        if isinstance(lines, str):
            lines = [lines]
        st = ' font-style="italic"' if italic else ""
        spans = "".join(f'<tspan x="{x}" dy="{0 if i == 0 else size * lh:.1f}">{_esc(t)}</tspan>'
                        for i, t in enumerate(lines))
        self.add(f'<text x="{x}" y="{y}" font-family="{FONT}" font-size="{size}" fill="{fill}" '
                 f'font-weight="{weight}" text-anchor="{anchor}"{st}>{spans}</text>')
        return y + size * lh * len(lines)

    def chip(self, x, y, label, bg, fg, w=None):
        w = w or 14 + 8.4 * len(label)
        self.rect(x, y, w, 30, fill=bg, stroke="none", r=7)
        self.text(x + w / 2, y + 20, label, 15, fg, "bold", "middle")

    def step(self, x, y, n, title, fg):
        self.add(f'<circle cx="{x + 13}" cy="{y + 13}" r="13" fill="{fg}"/>')
        self.text(x + 13, y + 18.5, str(n), 14, "#fff", "bold", "middle")
        self.text(x + 34, y + 19, title, 17, INK, "bold")

    def image(self, path, x, y, w=None, h=None):
        """Embedded PNG fitted inside w x h (kept to its aspect), centred; returns the drawn box."""
        data = Path(path).read_bytes()
        iw, ih = struct.unpack(">II", data[16:24])
        s = min((w or 1e9) / iw, (h or 1e9) / ih)
        dw, dh = iw * s, ih * s
        x0, y0 = x + ((w or dw) - dw) / 2, y + ((h or dh) - dh) / 2
        b64 = base64.b64encode(data).decode()
        self.add(f'<image x="{x0:.1f}" y="{y0:.1f}" width="{dw:.1f}" height="{dh:.1f}" '
                 f'preserveAspectRatio="xMidYMid meet" href="data:image/png;base64,{b64}"/>')
        return x0, y0, dw, dh

    def arrow(self, x1, y1, x2, y2, color=ARROW, sw=2.2, head=9.0):
        """A line with its head drawn as a triangle (markers are lost by some PDF converters)."""
        import math
        L = math.hypot(x2 - x1, y2 - y1) or 1.0
        ux, uy = (x2 - x1) / L, (y2 - y1) / L
        bx, by = x2 - ux * head, y2 - uy * head
        self.add(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{bx:.1f}" y2="{by:.1f}" stroke="{color}" '
                 f'stroke-width="{sw}"/>')
        w = head * 0.55
        self.add(f'<path d="M{x2:.1f},{y2:.1f} L{bx - uy * w:.1f},{by + ux * w:.1f} L{bx + uy * w:.1f},'
                 f'{by - ux * w:.1f} Z" fill="{color}"/>')

    def path(self, d, fill="none", stroke=INK, sw=1.5, extra=""):
        self.add(f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')

    def save(self, path):
        head = (f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
                f'viewBox="0 0 {self.w} {self.h}" width="{self.w}" height="{self.h}">'
                f'<defs><marker id="ah" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" '
                f'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{ARROW}"/></marker></defs>'
                f'<rect width="100%" height="100%" fill="#ffffff"/>')
        Path(path).write_text(head + "".join(self.parts) + "</svg>", encoding="utf-8")


def _esc(t):
    return t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


# a coronal section glyph (two hemispheres), centred on 0, 0, about 90 x 70
BRAIN = ("M0,-30 C-12,-38 -42,-32 -45,-4 C-47,18 -30,34 -12,34 C-6,34 -2,31 0,28 C2,31 6,34 12,34 "
         "C30,34 47,18 45,-4 C42,-32 12,-38 0,-30 Z")


def glyph(svg, cx, cy, s=1.0, fill="#c9ccd2", stroke="#7d838c", extra=""):
    svg.add(f'<g transform="translate({cx},{cy}) scale({s})"><path d="{BRAIN}" fill="{fill}" stroke="{stroke}" '
            f'stroke-width="{1.5 / s:.2f}" {extra}/></g>')


# ------------------------------------------------------------------------------------------- training data

def training(a, out):
    A = Path(a.assets)
    S = Svg(1800, 900)
    # real
    S.chip(20, 14, "Real sections · Allen Mouse Brain Atlas", REAL_BG, REAL_FG)
    y0, bw, bh = 56, 350, 330
    S.rect(20, y0, bw, bh)
    S.step(34, y0 + 12, 1, "Allen sections", REAL_FG)
    S.image(A / "t_allen_ish.png", 34, y0 + 52, 158, 190)
    S.image(A / "t_allen_conn.png", 198, y0 + 52, 158, 190)
    S.text(113, y0 + 258, "in situ hybridization", 13, GREY, anchor="middle")
    S.text(277, y0 + 258, "connectivity (two-photon)", 13, GREY, anchor="middle")
    S.text(34, y0 + 290, ["specimens split 70 / 10 / 10 / 10 (train, unused,", "validation, test); background removed"],
           13.5, GREY)
    S.arrow(20 + bw + 4, y0 + bh / 2, 400 - 6, y0 + bh / 2)
    S.rect(400, y0, bw, bh)
    S.step(414, y0 + 12, 2, "Target: Allen's registration", REAL_FG)
    S.image(A / "t_allen_target_rgb.png", 414, y0 + 52, 322, 190)
    S.text(414, y0 + 266, ["the atlas point of every 100-µm cell, from", "Allen's (affine) alignment of the section;",
                           "colour: ML red, DV green, AP blue (Fig. 1a)"], 13.5, GREY)
    S.arrow(400 + bw + 4, y0 + bh / 2, 780 - 6, y0 + bh / 2)
    S.rect(780, y0, bw, bh)
    S.step(794, y0 + 12, 3, "Cleaned and varied", REAL_FG)
    S.text(794, y0 + 76, ["Sections Allen mis-registered are dropped", "(over 25% of their cells outside the brain)."],
           14.5, INK)
    S.text(794, y0 + 140, ["Each draw (p = 0.7) is changed as sections", "change on a slide: hemispheres, bulbs or",
                           "cortex caps split off, turned, moved,", "mirrored; the lab's bright rim (p = 0.4)."],
           14.5, INK)
    S.text(794, y0 + 262, ["Front of the brain drawn more often:", "30% before AP 3.5 mm, 15% bulb-rich."], 14.5, INK)
    S.text(1130, y0 + bh + 26, "14,845 sections, 192 specimens · 25% of each batch", 15, REAL_FG, "bold", "end")
    # synthetic
    y1 = 450
    S.chip(20, y1 - 42, "Synthetic sections · DEPTH's generator, exact labels", DEPTH_BG, DEPTH_FG)
    S.rect(20, y1, bw, 400)
    S.step(34, y1 + 12, 1, "A cut through an animal", DEPTH_FG)
    S.image(A / "t_atlas_sagittal.png", 34, y1 + 52, 322, 200)
    S.text(34, y1 + 276, ["CCFv3 Nissl volume; every sample its own", "animal (smooth 3-D deformation, size per",
                          "axis) cut at a plane: AP and two tilts.", "Here AP 5.1 mm, tilted 9.7°; red, the cut",
                          "1 mm from the midline"], 13.5, GREY)
    S.arrow(20 + bw + 4, y1 + 160, 400 - 6, y1 + 160)
    S.rect(400, y1, bw, 400)
    S.step(414, y1 + 12, 2, "Imaged like a slide", DEPTH_FG)
    S.image(A / "t_synth_render.png", 414, y1 + 52, 322, 222)
    S.text(414, y1 + 300, ["cell density read as DAPI, scanned at 4×:", "blur, tile vignetting, uneven light, noise,",
                           "dust and fibres; bright cut rim"], 13.5, GREY)
    S.arrow(400 + bw + 4, y1 + 160, 780 - 6, y1 + 160)
    S.rect(780, y1, bw, 400)
    S.step(794, y1 + 12, 3, "Damaged as it comes off", DEPTH_FG)
    S.image(A / "t_synth_damaged.png", 794, y1 + 52, 322, 222)
    S.text(794, y1 + 300, ["pieces apart (hemispheres, bulbs, cortex),", "turned, moved, face down; tears, holes,",
                           "folds, lost edges, open ventricles;", "a mounting warp. Here the hemispheres",
                           "lie apart, the right one face down"], 13.5, GREY)
    S.arrow(780 + bw + 4, y1 + 160, 1160 - 6, y1 + 160)
    S.rect(1160, y1, bw, 400)
    S.step(1174, y1 + 12, 4, "Exact labels, every pixel", DEPTH_FG)
    lab = [("t_synth_lab_ap.png", "AP"), ("t_synth_lab_dv.png", "DV"), ("t_synth_lab_ml.png", "ML"),
           ("t_synth_lab_piece.png", "piece")]
    for i, (f, t) in enumerate(lab):
        cx, cy = 1174 + (i % 2) * 164, y1 + 50 + (i // 2) * 130
        S.image(A / f, cx, cy, 154, 104)
        S.text(cx + 77, cy + 120, t, 13, GREY, anchor="middle")
    S.text(1174, y1 + 322, ["the animal's true point of each pixel", "(AP, DV, ML), tissue, piece and face:",
                            "no registration error in the labels"], 13.5, GREY)
    S.text(1510, y1 + 426, "42,000 sections (generated in 25 min on a GPU) · 75% of each batch", 15, DEPTH_FG,
           "bold", "end")
    # training
    tx = 1560
    S.rect(tx, y0, 220, y1 + 400 - y0, fill="#ffffff", stroke=DEPTH_FG, sw=1.6)
    S.text(tx + 110, y0 + 34, "Training", 18, DEPTH_FG, "bold", "middle")
    S.text(tx + 16, y0 + 74, ["Every section on a", "512 × 512 canvas at", "25 µm per pixel, turned,",
                              "mirrored and rescaled", "at random."], 14.5)
    S.text(tx + 16, y0 + 208, ["Loss per 100-µm cell:", "the atlas point under", "a Laplace error of",
                               "learned scale b, and", "tissue or not."], 14.5)
    S.text(tx + 16, y0 + 342, ["ConvNeXt-Tiny from", "DINOv3 weights;", "60,000 steps of 24;",
                               "the last five 10k-step", "checkpoints averaged."], 14.5)
    S.text(tx + 16, y0 + 476, ["One RTX 4090, 2.5 h", "(3.2 GPU-h with the", "side and mask heads", "and the data)."],
           14.5)
    S.text(tx + 16, y0 + 594, ["→ the network of", "Fig. 4a"], 14.5, DEPTH_FG, "bold")
    S.arrow(1130 + 4, y0 + bh / 2, tx - 6, y0 + bh / 2)
    S.arrow(1510 + 4, y1 + 160, tx - 6, y1 + 160)
    S.save(out / "depth_training_data.svg")


# ------------------------------------------------------------------------------------------- placement

def series_plot(S, x, y, w, h, rows):
    """Each section's own AP (open) and after the series step (line), the flagged ones in red."""
    rows = sorted(rows, key=lambda r: r["nr"])
    nr = [r["nr"] for r in rows]
    aps = [r["own_ap"] / 1000 for r in rows] + [r["series_ap"] / 1000 for r in rows]
    x0, x1 = min(nr), max(nr)
    y_lo, y_hi = min(aps) - 0.2, max(aps) + 0.2
    px = lambda v: x + 46 + (v - x0) / (x1 - x0) * (w - 60)                     # noqa: E731
    py = lambda v: y + 8 + (v - y_lo) / (y_hi - y_lo) * (h - 50)               # noqa: E731  anterior at the top
    S.add(f'<line x1="{x + 46}" y1="{y + h - 36}" x2="{x + w - 8}" y2="{y + h - 36}" stroke="{LIGHT}"/>')
    S.add(f'<line x1="{x + 46}" y1="{y + 4}" x2="{x + 46}" y2="{y + h - 36}" stroke="{LIGHT}"/>')
    t = int(y_lo) + 1
    while t < y_hi:
        S.add(f'<line x1="{x + 42}" y1="{py(t):.1f}" x2="{x + 46}" y2="{py(t):.1f}" stroke="{LIGHT}"/>')
        S.text(x + 38, py(t) + 4.5, f"{t}", 12.5, GREY, anchor="end")
        t += 1
    for v in (x0, (x0 + x1) // 2, x1):
        S.text(px(v), y + h - 18, str(v), 12.5, GREY, anchor="middle")
    S.text(x + 46 + (w - 54) / 2, y + h + 2, "section number", 13, GREY, anchor="middle")
    S.add(f'<text transform="translate({x + 10},{y + (h - 36) / 2}) rotate(-90)" font-family="{FONT}" '
          f'font-size="13" fill="{GREY}" text-anchor="middle">AP (mm)</text>')
    d = " ".join(f"{'M' if i == 0 else 'L'}{px(r['nr']):.1f},{py(r['series_ap'] / 1000):.1f}"
                 for i, r in enumerate(rows))
    S.path(d, stroke=DEPTH_FG, sw=2.4)
    for r in rows:
        c = RED if r["outlier"] else "#7d838c"
        S.add(f'<circle cx="{px(r["nr"]):.1f}" cy="{py(r["own_ap"] / 1000):.1f}" r="{4.6 if r["outlier"] else 3.4}" '
              f'fill="#fff" stroke="{c}" stroke-width="{2 if r["outlier"] else 1.3}"/>')
    return [(px(r["nr"]), py(r["own_ap"] / 1000)) for r in rows if r["outlier"]]


def placement(a, out):
    A = Path(a.assets)
    meta = json.loads((A / "assets.json").read_text())["placement"]
    ser = json.loads((A / "series.json").read_text())
    S = Svg(1800, 1010)
    S.chip(20, 14, "DEPTH · each section", DEPTH_BG, DEPTH_FG)
    y0, h0 = 56, 384
    # 1 read
    S.rect(20, y0, 300, h0)
    S.step(34, y0 + 12, 1, "Read", DEPTH_FG)
    S.image(A / "p_input.png", 34, y0 + 48, 272, 132)
    S.arrow(170, y0 + 184, 170, y0 + 204)
    S.image(A / "p_canvas.png", 34, y0 + 208, 272, 96)
    S.text(34, y0 + 324, ["on a 512 × 512 canvas, 25 µm per pixel;", "pixel size unknown: read at the scale",
                          "it implies (3 rounds), turned upright"], 13, GREY)
    S.arrow(324, y0 + 190, 340, y0 + 190)
    # 2 per cell
    S.rect(344, y0, 430, h0)
    S.step(358, y0 + 12, 2, "Per 100-µm cell", DEPTH_FG)
    cellmaps = [("p_ap.png", "AP"), ("p_dv.png", "DV"), ("p_ml.png", "ML"), ("p_b.png", "error scale b"),
                ("p_side.png", "side of midline")]
    for i, (f, t) in enumerate(cellmaps):
        cx, cy = 358 + (i % 3) * 136, y0 + 48 + (i // 3) * 132
        S.image(A / f, cx, cy, 130, 98)
        S.text(cx + 65, cy + 114, t, 12.5, GREY, anchor="middle")
    S.text(358, y0 + 324, ["its atlas point, how far off it may be (b),", "tissue, and which hemisphere it looks like"],
           13, GREY)
    S.arrow(778, y0 + 190, 794, y0 + 190)
    # 3 pieces
    S.rect(798, y0, 290, h0)
    S.step(812, y0 + 12, 3, "Pieces", DEPTH_FG)
    S.image(A / "p_pieces.png", 812, y0 + 52, 262, 200)
    S.text(812, y0 + 290, ["apart, or touching where neighbouring", "cells' points jump > 350 µm; cut further",
                           "at gaps and seams in the image itself.", f"Here {meta['pieces']}: cortical and bulb halves"],
           13, GREY)
    S.arrow(1092, y0 + 190, 1108, y0 + 190)
    # 4 a plane per piece
    S.rect(1112, y0, 668, h0)
    S.step(1126, y0 + 12, 4, "A plane per piece", DEPTH_FG)
    S.image(A / "p_place_pieces.png", 1126, y0 + 48, 380, 220)
    S.text(1316, y0 + 288, "per piece · 198 µm", 14, DEPTH_FG, "bold", "middle")
    S.image(A / "p_place_whole.png", 1532, y0 + 82, 234, 136)
    S.text(1649, y0 + 238, ["one plane for the image", "2,035 µm"], 13, GREY, "bold", "middle")
    S.text(1126, y0 + 318, ["robust, shear-free plane per piece (Huber, weights tissue / b): its anchoring. A piece read",
                            "unsure (median b > 600 µm) keeps the section's plane; its turn and place come from its",
                            "outline on atlas area the sure pieces leave free (mirrored tried)."], 13, GREY)
    # series
    y1 = 492
    S.chip(20, y1 - 42, "DEPTH · the series", DEPTH_BG, DEPTH_FG)
    S.rect(20, y1, 640, 500)
    S.step(34, y1 + 12, 5, "Series step", DEPTH_FG)
    rows = [dict(r, key=k) for k, r in ser.items() if k.startswith("CamKII/") and r["nr"] is not None]
    flagged = series_plot(S, 40, y1 + 52, 380, 280, rows)
    for fx, fy in flagged:
        S.add(f'<line x1="{fx + 6:.1f}" y1="{fy:.1f}" x2="{fx + 44:.1f}" y2="{fy - 26:.1f}" stroke="{RED}"/>')
        S.text(fx + 47, fy - 30, "flagged", 12.5, RED, "bold")
    S.add(f'<circle cx="112" cy="{y1 + 224}" r="3.4" fill="#fff" stroke="#7d838c" stroke-width="1.3"/>')
    S.text(124, y1 + 229, "own reading", 13, GREY)
    S.add(f'<line x1="104" y1="{y1 + 250}" x2="120" y2="{y1 + 250}" stroke="{DEPTH_FG}" stroke-width="2.4"/>')
    S.text(124, y1 + 255, "after the series step", 13, GREY)
    S.text(452, y1 + 200, ["DeepSlice's CamKII test", f"series, {len(rows)} sections"], 13, GREY)
    S.text(34, y1 + 380, ["One cutting angle for the brain (robust mean of the sections' tilts); AP on a robust smooth",
                          "curve in section number (10-section kernel). Two halves of one section share a place; hidden",
                          "missing sections are filled in. A section > 500 µm off the curve stays on it but is flagged,",
                          "its own reading kept as the alternative. One in-plane scale for the series fits small pieces."],
           13, GREY)
    S.arrow(664, y1 + 200, 680, y1 + 200)
    # 6 linear outline fit
    S.rect(684, y1, 404, 500)
    S.step(698, y1 + 12, 6, "Outline fit (linear)", DEPTH_FG)
    for cx, dx, dy, rot, lbl in ((800, 16, -12, 9, "before"), (980, 0, 0, 0, "after")):
        glyph(S, cx, y1 + 190, 1.55, fill="#cfd3d9", stroke="none")
        S.add(f'<g transform="translate({cx + dx},{y1 + 190 + dy}) rotate({rot}) scale(1.62)"><path d="{BRAIN}" '
              f'fill="none" stroke="{DEPTH_FG}" stroke-width="1.3" stroke-dasharray="4 3"/></g>')
        S.text(cx, y1 + 290, lbl, 13, GREY, anchor="middle")
    S.arrow(886, y1 + 190, 904, y1 + 190)
    S.add(f'<rect x="704" y="{y1 + 316}" width="16" height="12" fill="#cfd3d9"/>')
    S.text(726, y1 + 327, "tissue", 13, GREY)
    S.add(f'<line x1="790" y1="{y1 + 322}" x2="812" y2="{y1 + 322}" stroke="{DEPTH_FG}" stroke-width="1.5" '
          f'stroke-dasharray="4 3"/>')
    S.text(818, y1 + 327, "atlas brain outline", 13, GREY)
    S.text(698, y1 + 380, ["Each placement nudged (in-plane shift, turn,", "scale, and depth) until the atlas outline",
                           "meets the tissue's edge; tissue from the", "network's own fine mask. Placements stay",
                           "linear (QuickNII anchorings)."], 13, GREY)
    S.arrow(1092, y1 + 200, 1108, y1 + 200)
    # FathomScan
    S.chip(1112, y1 - 42, "FathomScan · after DEPTH", FS_BG, FS_FG)
    S.rect(1112, y1, 326, 500)
    S.step(1126, y1 + 12, 7, "Face-down check", FS_FG)
    for i, cx in enumerate((1170, 1275, 1380)):
        down = i == 1
        glyph(S, cx, y1 + 150, 0.95)
        mx = 16 if down else -16                                   # an asymmetric mark (a cut, an injection)
        S.add(f'<circle cx="{cx + mx}" cy="{y1 + 146}" r="6" fill="{RED if down else "#5f6670"}"/>')
        S.text(cx, y1 + 200, f"s{i + 11}", 12.5, GREY, anchor="middle")
    S.path(f"M1255,{y1 + 98} C1262,{y1 + 84} 1282,{y1 + 80} 1291,{y1 + 90}", stroke=RED, sw=1.6)
    S.add(f'<path d="M1297,{y1 + 99} L1286,{y1 + 93} L1295,{y1 + 86} Z" fill="{RED}"/>')
    S.text(1275, y1 + 78, "mirrored", 12.5, RED, "bold", "middle")
    S.text(1126, y1 + 250, ["Each section seen in the atlas frame,", "its left-right differences about its",
                            "own midline compared with those of", "the sections up to 2 places along the",
                            "series. Turned over only when its own", "evidence is 5 z beyond chance.",
                            "Which way the whole series lies", "cannot be told: a brain is symmetric."], 13, GREY)
    S.arrow(1442, y1 + 200, 1458, y1 + 200)
    S.rect(1462, y1, 318, 500)
    S.step(1476, y1 + 12, 8, "Outline fit (bent)", FS_FG)
    glyph(S, 1621, y1 + 160, 1.55, fill="#cfd3d9", stroke="none",
          extra='transform="matrix(1.06,0,0.08,0.95,0,0)"')
    S.add(f'<g transform="translate(1621,{y1 + 160}) scale(1.55)"><path d="{BRAIN}" fill="none" stroke="{FS_FG}" '
          f'stroke-width="1.3"/></g>')
    for ax, ay, bx, by in ((1556, 140, 1546, 150), (1690, 132, 1702, 126), (1640, 210, 1646, 222)):
        S.arrow(ax, y1 + ay, bx, y1 + by, color=FS_FG, sw=1.4)
    S.text(1476, y1 + 266, ["The atlas outline bent onto the", "tissue's edge (non-linear), each",
                            "hemisphere on its own where they", "lie apart; a piece torn partly off",
                            "fitted by itself."], 13, GREY)
    S.text(1476, y1 + 400, ["→ the 3-D brain in the atlas's", "space; cells and markers per region"], 13.5, FS_FG,
           "bold")
    S.save(out / "depth_placement.svg")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--assets", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    training(a, out)
    placement(a, out)
    try:
        import fitz
    except ImportError:
        return
    for f in ("depth_training_data", "depth_placement"):
        doc = fitz.open(out / f"{f}.svg")
        pdf = fitz.open("pdf", doc.convert_to_pdf())
        pdf.save(out / f"{f}.pdf")
        pdf[0].get_pixmap(dpi=110).save(out / f"{f}_preview.png")
    print("wrote", sorted(p.name for p in out.iterdir()))


if __name__ == "__main__":
    main()
