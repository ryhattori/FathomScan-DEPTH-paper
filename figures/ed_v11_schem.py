"""Draft 11 (1 Dec 2026): schematics of DEPTH's training-data generators, replacing draft 10's Supplementary Tables
14-16 (every parameter is in the generator code and its configuration). Two panels, each appended below its Extended
Data figure: ED Fig. 8d (DEPTH-section's synthetic sections and training mix) and ED Fig. 10f (DEPTH-slide's synthetic
slides). Ranges as in analysis/depth_tables/*.csv (from the training PC, item 19).
    python ed_v11_schem.py   -> figures/v11/SchemSection.png, SchemSlide.png and the composed ED figures"""
from __future__ import annotations

import sys
from pathlib import Path

from figlib import DARK, GREY

HERE = Path(__file__).resolve().parent
STEP_FILL, STEP_EDGE = "#eef2f7", "#9aa5b4"
OUT_FILL, OUT_EDGE = "#fdf1e4", "#d9a05b"
REAL_FILL = "#eaf4ec"


def chain(f, x0, y, w_box, h_box, gap, steps, out=None, size=5.6):
    """A row of boxes joined by arrows: steps = [(title, [lines]), ...]; out = (title, [lines]) drawn highlighted."""
    items = steps + ([out] if out else [])
    for i, (title, lines) in enumerate(items):
        x = x0 + i * (w_box + gap)
        last = out is not None and i == len(items) - 1
        f.rect(x, y, w_box, h_box, fill=OUT_FILL if last else STEP_FILL, stroke=OUT_EDGE if last else STEP_EDGE,
               width=0.25, radius=1.2)
        f.text(x + w_box / 2, y + 2.6, title, size, DARK, bold=True, align="center", valign="middle")
        for k, ln in enumerate(lines):
            f.text(x + w_box / 2, y + 5.9 + k * 2.55, ln, size - 0.8, "#3d4450", align="center", valign="middle")
        if i < len(items) - 1:
            f.arrow(x + w_box + 0.4, y + h_box / 2, x + w_box + gap - 0.4, y + h_box / 2, GREY, 0.3, 1.0)


def schem_section(f):
    f.label(0, 0, "d")
    f.text(8, 2.2, "DEPTH-section's synthetic sections: every pixel keeps its exact atlas coordinate", 6.0, DARK,
           bold=True, valign="middle")
    steps = [
        ("Atlas plane", ["random AP, frontal-rich", "cutting angles to ±20°"]),
        ("Animal", ["brain size ±4% per axis", "smooth 3D deformation"]),
        ("Mounting", ["turned, shrunk 0.88–1.08", "face down (25%), warped"]),
        ("Pieces", ["bulbs, hemispheres apart", "turned, mirrored, lost"]),
        ("Damage", ["ventricles, holes, tears", "folds, edge loss, fragments"]),
        ("Appearance", ["stain per region, rim, light", "debris, bubbles, blur, noise"]),
    ]
    chain(f, 2, 6, 22.6, 12.5, 2.6, steps, ("Training image", ["+ atlas coordinate", "of every pixel"]))
    # the training mix
    y2 = 23.5
    f.text(8, y2, "Training batches", 6.0, DARK, bold=True, valign="middle")
    f.rect(2, y2 + 3, 54, 10.5, fill="#f1edf7", stroke="#9d8cc4", width=0.25, radius=1.2)   # synthetic purple, as in Fig. 3a (5 Dec)
    f.text(29, y2 + 5.8, "Synthetic sections, 75%", 5.6, DARK, bold=True, align="center", valign="middle")
    f.text(29, y2 + 9.0, "as above, rendered once", 4.8, "#3d4450", align="center", valign="middle")
    f.rect(60, y2 + 3, 54, 10.5, fill=REAL_FILL, stroke="#7fb08a", width=0.25, radius=1.2)
    f.text(87, y2 + 5.8, "Allen sections, 25%", 5.6, DARK, bold=True, align="center", valign="middle")
    f.text(87, y2 + 9.0, "frontal oversampled; 70% cut and damaged", 4.8, "#3d4450", align="center", valign="middle")
    f.rect(118, y2 + 3, 60, 10.5, fill=STEP_FILL, stroke=STEP_EDGE, width=0.25, radius=1.2)
    f.text(148, y2 + 5.8, "Both, at every draw", 5.6, DARK, bold=True, align="center", valign="middle")
    f.text(148, y2 + 9.0, "quarter turns, mirror, scale, shift, gamma,", 4.8, "#3d4450", align="center", valign="middle")
    f.text(148, y2 + 11.4, "contrast, blur, noise; inversion (15%)", 4.8, "#3d4450", align="center", valign="middle")


def schem_slide(f):
    f.label(0, 0, "f")
    f.text(8, 2.2, "DEPTH-slide's synthetic slides: every tissue pixel knows its section", 6.0, DARK, bold=True,
           valign="middle")
    steps = [
        ("Series", ["8–60 sections, 40–150 µm", "one cutting angle per brain"]),
        ("Sections", ["pieces, damage, looks", "as for single sections"]),
        ("Flaps", ["hemispheres split", "cortex, cerebellum torn"]),
        ("Layout", ["rows in cutting order", "gaps, touching neighbours"]),
        ("Slide", ["haze, dust, fibres", "air bubbles"]),
        ("Optics", ["uneven light, vignetting", "blur, shot and read noise"]),
    ]
    chain(f, 2, 6, 22.6, 12.5, 2.6, steps, ("Slide overview", ["+ each pixel's section", "(30% real slide crops)"]))


ED8_SCHEM = (schem_section, 180, 39)
ED10_SCHEM = (schem_slide, 180, 21)


def compose(base_png, schem_png, out_png, out_jpg):
    """The Extended Data figure with its schematic appended below, at the same width."""
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QColor, QImage, QPainter
    a, b = QImage(str(base_png)), QImage(str(schem_png))
    b = b.scaledToWidth(a.width(), Qt.SmoothTransformation)
    c = QImage(a.width(), a.height() + b.height(), QImage.Format_RGB32)
    c.fill(QColor("#ffffff"))
    p = QPainter(c)
    p.drawImage(0, 0, a)
    p.drawImage(0, a.height(), b)
    p.end()
    c.save(str(out_png))
    c.scaledToWidth(1800, Qt.SmoothTransformation).save(str(out_jpg), "JPG", 88)


if __name__ == "__main__":
    import figs_v9 as fv
    out = HERE / "figures" / "v11"
    (out / "small").mkdir(parents=True, exist_ok=True)
    for name, (draw, w, h) in (("SchemSection", ED8_SCHEM), ("SchemSlide", ED10_SCHEM)):
        fv.render(draw, w, h, out / name)
    v10 = HERE / "figures" / "v10"
    compose(v10 / "ExtDataFig12.png", out / "SchemSection.png", out / "ExtDataFig8.png", out / "small" / "ExtDataFig8.jpg")
    compose(v10 / "ExtDataFig15.png", out / "SchemSlide.png", out / "ExtDataFig10.png", out / "small" / "ExtDataFig10.jpg")
    print("wrote", out)
    sys.exit(0)
