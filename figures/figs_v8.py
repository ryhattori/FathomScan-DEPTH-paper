"""Draft 8 figures that are re-arrangements of draft-7 panels (9 Oct 2026; user: "Do them. You can include placeholders
for missing figures"): Fig. 4 (seams), Fig. 5 (commercial scanner - placeholders - supplied routes, nuclei against
defocus), Fig. 6 (the whole brain, E7 - placeholders) and Extended Data Fig. 6 (illumination). Each panel is drawn by
the draft-7 code (figs_v7.py, fig_h2h.py) into a clipped region (figs_v7.embed), relettered to the draft-8 legends.
    python figs_v8.py [4 5 6 ED6]   -> figures/v8/Fig4.png ... and figures/v8/small/*.jpg"""
from __future__ import annotations

import sys
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtGui import QImage

import figs_v7 as v7
from fig_h2h import fig_h2h
from figlib import DARK, render

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures" / "v8"
placeholder = v7.placeholder


def embed(f, draw, src, dst, label=None, label_at=(0.0, 0.0)):
    """v7.embed with every embedded panel letter dropped, the region clipped INSIDE whatever clip is already set
    (the draft-7 figures embed older ones; a plain setClipRect let those inner panels spill into their
    neighbours), and our own letter drawn at dst + label_at."""
    from PySide6.QtCore import QRectF
    sx, sy, sw, sh = src
    dx, dy = dst
    old_label = f.label
    f.label = lambda *a, **k: None
    p = f.p
    p.save()
    p.setClipRect(QRectF(dx, dy, sw, sh), Qt.IntersectClip)
    p.translate(dx - sx, dy - sy)
    try:
        draw(f)
    finally:
        p.restore()
        f.label = old_label
    if label:
        f.label(dx + label_at[0], dy + label_at[1], label)


v7.embed = lambda f, draw, src, dst, letters=None, keep_letters=True: embed(f, draw, src, dst)


def fig4(f):
    # a truth, b offsets, c placement errors, d error against wait, e a typical seam (draft-7 Fig. 4a, b, d, e, h)
    embed(f, v7.fig4, (0, 0, 50, 48), (0, 0), "a")
    embed(f, v7.fig4, (50, 0, 72, 48), (50, 0), "b")
    embed(f, v7.fig4, (0, 49, 84, 57), (0, 50), "c", (0, 1))
    embed(f, v7.fig4, (84, 49, 96, 57), (84, 50), "d", (0, 1))
    embed(f, v7.fig4, (0, 154, 180, 52), (0, 109), "e", (0, 3))


def ed6(f):
    # a profiles, b seam steps, c the same place under each correction (draft-7 Fig. 4f, g, i)
    embed(f, v7.fig4, (0, 105, 70, 49), (0, 0), "a", (0, 1))
    embed(f, v7.fig4, (70, 105, 110, 49), (70, 0), "b", (0, 1))
    embed(f, v7.fig4, (0, 204, 180, 40), (0, 51), "c", (0, 3))


def fig5(f):
    # a-c the commercial scanner (E1); d, e the supplied routes (draft-7 Fig. 5a, b); f-h nuclei (draft-7 Fig. 6a-c)
    f.text(0, 2.6, "Against a commercial whole-slide scanner (Olympus VS120), the same ⟦n⟧ slides", 5.5, DARK, bold=True)
    boxes = [("a", "time from loading to stitched image", ["by phase, per slide", "⟦E1⟧"]),
             ("b", "tissue fields in focus", ["each instrument against", "its own z-stack truth ⟦E1⟧"]),
             ("c", "the same region", ["FathomScan beside VS120", "⟦E1⟧"])]
    bw = 58
    for i, (lt, title, lines) in enumerate(boxes):
        x = 1 + i * (bw + 2)
        f.label(x - 1, 5.5, lt)
        placeholder(f, x + 2, 8, bw - 2, 30, title, lines)
    y = 42
    f.line(0, y - 1.5, 180, y - 1.5, "#cccccc", 0.3)
    embed(f, fig_h2h, (0, 0, 92, 52), (0, y), "d")
    embed(f, fig_h2h, (92, 0, 88, 46), (92, y), "e")
    y = 96
    embed(f, v7.fig6, (0, 0, 78, 46), (0, y), "f")
    embed(f, v7.fig6, (78, 0, 102, 46), (78, y), "g")
    old_text = f.text
    f.text = lambda x_, y_, t, *a, **k: old_text(x_, y_, t.replace("curve in b", "curve in g"), *a, **k)
    try:
        embed(f, v7.fig6, (0, 47, 180, 41), (0, y + 47), "h", (0, 1))
    finally:
        f.text = old_text
    f.text(178, y + 47 + 39.5, "⟦VS120: E1⟧", 5.0, "#7f7f7f", align="right")


def fig6(f):
    # the whole brain (E7): every panel still to be acquired
    f.text(0, 2.6, "Four slides spanning a mouse brain, 4×, three channels ⟦E7⟧", 5.5, DARK, bold=True)
    rows = [[("a", 70, "timeline from Start", ["scanning the four slides, stitched images,",
                                               "finding, placing and orienting the sections,",
                                               "rebuilding the brain ⟦E7⟧"]),
             ("b", 106, "the reconstruction in atlas space", ["coronal, sagittal and horizontal slices,",
                                                              "a 3D view, a region picked out ⟦E7⟧"])],
            [("c", 58, "placement error vs expert landmarks", ["FathomScan and DeepSlice alone ⟦E7⟧"]),
             ("d", 58, "per-region cell densities", ["two scans and registrations", "of the same slides ⟦E7⟧"]),
             ("e", 58, "sections placed unaided", ["and time spent on any correction ⟦E7⟧"])]]
    y = 6
    for row in rows:
        x = 1
        for lt, w, title, lines in row:
            f.label(x - 1, y, lt)
            placeholder(f, x + 2, y + 3, w - 4, 40, title, lines)
            x += w
        y += 48


FIGURES = {"4": (fig4, 180, 161), "5": (fig5, 180, 186), "6": (fig6, 180, 102), "ED6": (ed6, 180, 92)}


def main(which):
    (OUT / "small").mkdir(parents=True, exist_ok=True)
    for key, (draw, w, h) in FIGURES.items():
        if which and key not in which:
            continue
        stem = OUT / (f"ExtDataFig{key[2:]}" if key.startswith("ED") else f"Fig{key}")
        render(draw, w, h, stem)
        QImage(str(stem) + ".png").scaledToWidth(1800, Qt.SmoothTransformation).save(
            str(OUT / "small" / (stem.name + ".jpg")), "JPG", 88)
        print("wrote", stem)


if __name__ == "__main__":
    main(sys.argv[1:])
