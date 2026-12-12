"""Draft 10 restyle (13 Nov 2026) of three Extended Data / Supplementary figures, Nature Methods style: 5-7 pt labels
only, no notes inside the figure (they are the legend's). Old (draft-9) numbers, as in the file names:
  ED1  (Supplementary Fig. 1)  a, the three threads as a three-lane schematic; b, the window with region labels
  ED6  (Extended Data Fig. 4)  a, each field's offset from the stage lattice; b, one typical seam as each method places it
  ED7  (Supplementary Fig. 3)  seams at 5% (a) and 10% (b) overlap
Same data and drawing rules as make_figures._fig1a / fig3, figs_v7.fig4 (panel h) and fig_ed_extra.fig_seams, which
stay untouched for the older drafts.
    python figs_v9.py ED1 ED6 ED7   -> figures/v10/ExtDataFig{1,6,7}.*"""
from __future__ import annotations

import glob
import json
import math
from pathlib import Path

import numpy as np
from PySide6.QtGui import QImage

from figlib import BLUE, DARK, GREY, ORANGE, SKY, colormap

HERE = Path(__file__).resolve().parent
SUB = "#555555"
EDGE = "#9aa5b4"
LEARN, VERIFY, TRUST = "#333333", BLUE, "#9ecae1"          # the tiers' colours of Figs. 1a and 2
GOLD = "#e0a800"


# ====================================================================== ED1: threads and window
def _block(f, x, y, w, h, title, fill="#ffffff", stroke=EDGE, color=DARK, size=6.0, bold=False):
    f.rect(x, y, w, h, fill=fill, stroke=stroke, width=0.25, radius=0.8)
    f.text(x + w / 2, y + h / 2, title, size, color, bold=bold, align="center", valign="middle")


def _threads(f, y0):
    """Panel a: microscope | tissue survey, acquisition, seam registration, stitched-image writer | file,
    calibration, files."""
    ACQ, REG, WRITE = "#dbe8f6", "#e3f1ea", "#f6ead8"
    SURVEY = "#ece6f4"                                # the tissue survey's lane (6 Dec 2026)
    # ---- the microscope
    mx, mw, bh, bg = 1.0, 24.0, 6.0, 2.0
    f.text(mx + mw / 2, y0 + 4.6, "Microscope", 7.0, DARK, bold=True, align="center")
    parts = ["Camera", "Filter turret", "LEDs", "Focus axis", "XY stage"]
    ym = y0 + 8.0
    for i, name in enumerate(parts):
        _block(f, mx, ym + i * (bh + bg), mw, bh, name, fill="#f4f6f9")
    mid = ym + (len(parts) * (bh + bg) - bg) / 2
    # ---- FathomScan: one program, three threads
    sx, sw = 40.0, 96.0
    sy, sh = y0 + 1.0, 66.0
    f.rect(sx, sy, sw, sh, fill="#f7f9fc", stroke=BLUE, width=0.35, radius=1.5)
    f.text(sx + 2.0, sy + 4.4, "FathomScan", 7.0, DARK, bold=True)
    f.arrow(mx + mw + 1.0, mid - 4.0, sx - 1.0, mid - 4.0, DARK, 0.35, 1.0)
    f.arrow(sx - 1.0, mid + 4.0, mx + mw + 1.0, mid + 4.0, DARK, 0.35, 1.0)
    f.text((mx + mw + sx) / 2, mid - 5.2, "Images", 6.0, SUB, align="center")
    f.text((mx + mw + sx) / 2, mid + 7.0, "Control", 6.0, SUB, align="center")

    lx, lw = sx + 1.5, sw - 3.0
    cx0 = lx + 19.0                                   # blocks start here; the lane's name sits left of it
    stw, gap, sbh = 15.4, 2.6, 6.0
    xs = [cx0 + i * (stw + gap) for i in range(4)]

    def lane(y, h, colour, name):
        f.rect(lx, y, lw, h, fill=colour, stroke="#b3bcc8", width=0.2, radius=0.9)
        f.lines(lx + 1.5, y + h / 2 - (len(name) - 1) * 1.3 + 0.8, name, 6.0, DARK, bold=True, lead=1.2)

    def chain(y, names):
        for x, name in zip(xs, names):
            _block(f, x, y, stw, sbh, name)
        for i in range(3):
            f.arrow(xs[i] + stw + 0.2, y + sbh / 2, xs[i + 1] - 0.2, y + sbh / 2, DARK, 0.3, 0.8)

    # the tissue survey: what the one click does first - focus found on the specimen, the holder looked over,
    # the tissue told from the glass, an area to scan proposed for each slide
    y0s = sy + 7.0
    lane(y0s, 10.0, SURVEY, ["Tissue", "survey"])
    chain(y0s + 2.0, ["Auto focus", "Survey", "Find tissue", "Scan areas"])

    # acquisition: the per-field loop and the focus tiers
    y1 = y0s + 10.0 + 1.5
    lane(y1, 21.5, ACQ, ["Acquisition"])
    ya = y1 + 5.0
    chain(ya, ["Move", "Focus", "Image", "Save"])
    f.polyline([(xs[3] + stw / 2, ya), (xs[3] + stw / 2, ya - 2.0), (xs[0] + stw / 2, ya - 2.0)], DARK, 0.3)
    f.arrow(xs[0] + stw / 2, ya - 2.0, xs[0] + stw / 2, ya - 0.1, DARK, 0.3, 0.8)
    # the areas found are what is scanned: from the survey's last step into Move
    xin, ygap = xs[0] + 3.0, y0s + 10.0 + 0.75
    f.polyline([(xs[3] + stw / 2, y0s + 2.0 + sbh), (xs[3] + stw / 2, ygap), (xin, ygap)], DARK, 0.3)
    f.arrow(xin, ygap, xin, ya - 0.1, DARK, 0.3, 0.8)
    f.rect((xs[1] + xs[2] + stw) / 2 - 6.5, ya - 3.2, 13.0, 2.4, fill=ACQ)
    f.text((xs[1] + xs[2] + stw) / 2, ya - 2.0, "Next field", 6.0, SUB, align="center", valign="middle")
    yt = ya + sbh + 3.0
    tw_, tg = 12.5, 1.5
    tx0 = xs[1] + stw / 2 - (3 * tw_ + 2 * tg) / 2
    f.line(xs[1] + stw / 2, ya + sbh, xs[1] + stw / 2, yt - 1.5, DARK, 0.3)
    f.line(tx0 + tw_ / 2, yt - 1.5, tx0 + 2 * (tw_ + tg) + tw_ / 2, yt - 1.5, DARK, 0.3)
    for i, (name, col, ink) in enumerate((("Learn", LEARN, "#ffffff"), ("Verify", VERIFY, "#ffffff"),
                                          ("Trust", TRUST, DARK))):
        x = tx0 + i * (tw_ + tg)
        f.line(x + tw_ / 2, yt - 1.5, x + tw_ / 2, yt, DARK, 0.3)
        _block(f, x, yt, tw_, 5.0, name, fill=col, stroke=col, color=ink)

    # seam registration
    y2 = y1 + 21.5 + 1.5
    lane(y2, 10.0, REG, ["Seam", "registration"])
    sb = 2 * stw + gap
    _block(f, xs[0], y2 + 2.0, sb, sbh, "Rigid shift")
    _block(f, xs[2], y2 + 2.0, sb, sbh, "Seam knots")

    # stitched-image writer
    y3 = y2 + 10.0 + 1.5
    lane(y3, 10.0, WRITE, ["Stitched-image", "writer"])
    yw = y3 + 2.0
    chain(yw, ["Wait", "Place", "Render", "Write"])

    # each saved field goes to both threads; the seams' shifts place the fields, their knots shape the blend
    f.arrow(xs[3] + stw / 2, ya + sbh, xs[3] + stw / 2, y2 + 1.9, DARK, 0.3, 0.8)
    xe = xs[3] + stw + 2.0
    f.polyline([(xs[3] + stw, ya + sbh / 2), (xe, ya + sbh / 2), (xe, y3 - 0.6)], DARK, 0.3)
    f.arrow(xe, y3 - 0.6, xe, y3 + 0.1, DARK, 0.3, 0.8)
    f.arrow(xs[1] + stw / 2, y2 + 2.0 + sbh, xs[1] + stw / 2, yw - 0.1, DARK, 0.3, 0.8)
    f.arrow(xs[2] + stw / 2, y2 + 2.0 + sbh, xs[2] + stw / 2, yw - 0.1, DARK, 0.3, 0.8)

    # ---- right: the file following the stage, the stored calibration, the files of a scan
    rx, rw = 142.0, 37.6
    f.text(rx, y0 + 4.6, "File follows the stage", 7.0, DARK, bold=True)
    gx, gy, cw, chh, ncol, nrow = rx, y0 + 7.0, 3.6, 2.9, 5, 5
    done, held, now = "#9ec5ea", "#dbe8f6", "#ffffff"
    for r in range(nrow):
        for c in range(ncol):
            x, y = gx + c * cw, gy + r * chh
            k = ncol - 1 - c                              # the last row runs right to left
            if r <= 2:
                f.rect(x, y, cw, chh, fill=done, stroke="#5b8dc4", width=0.2)
            elif r == 3 or k < 2:
                f.rect(x, y, cw, chh, fill=held, stroke="#5b8dc4", width=0.2)
            elif k > 2:
                f.rect(x, y, cw, chh, stroke=EDGE, width=0.2, dash=(1.0, 0.8))
    f.rect(gx + 2 * cw, gy + 4 * chh, cw, chh, fill=now, stroke=BLUE, width=0.55)
    f.rect(gx - 0.4, gy + 3 * chh - 0.8, ncol * cw + 0.8, 1.6, fill=ORANGE, alpha=0.6)
    kx = gx + ncol * cw + 2.2
    for i, (fill, stroke, name) in enumerate(((done, "#5b8dc4", "Written"), (held, "#5b8dc4", "Held one row"),
                                              (ORANGE, None, "Band written"), (now, BLUE, "Current field"))):
        y = gy + 1.7 + i * 3.6
        f.rect(kx, y - 1.0, 2.6, 2.0, fill=fill, stroke=stroke, width=0.4 if stroke == BLUE else 0.2,
               alpha=0.6 if fill == ORANGE else 1.0)
        f.text(kx + 3.6, y, name, 6.0, DARK, valign="middle")
    bx_h = 10.0
    cy = y2
    f.box(rx, cy, rw, bx_h, "Calibration", "Geometry, flat field, dark", size=6.0)
    f.box(rx, y3, rw, bx_h, "Scan files", "Images, records, offsets", size=6.0)
    # calibration feeds the rendering; the written bands are the scan's files
    xc = (sx + sw + rx) / 2
    f.polyline([(rx, cy + bx_h / 2), (xc, cy + bx_h / 2), (xc, yw + 1.3)], DARK, 0.3)
    f.arrow(xc, yw + 1.3, lx + lw + 0.1, yw + 1.3, DARK, 0.3, 0.8)
    f.arrow(xs[3] + stw, yw + sbh - 1.5, rx - 0.2, yw + sbh - 1.5, DARK, 0.3, 0.8)
    return sh + 1.0


def _window(f, y0):
    """Panel b: the window (FathomScan's docs screenshot, no marks on it) with its regions named beside it."""
    shot = Path(r"C:\Users\USER\FathomScan\docs\shots\window.png")
    img = QImage(str(shot))
    if img.isNull():
        raise FileNotFoundError(shot)
    w = 128.0
    h = w * img.height() / img.width()
    x0 = (180.0 - w) / 2
    f.image(x0, y0, w, h, img)
    f.rect(x0, y0, w, h, stroke="#444444", width=0.2)
    k = h / img.height()                                 # page mm per screenshot pixel
    left = [("Objective bar", 36, 66), ("Control sections", 76, 1050)]
    right = [("Illumination strip", 84, 132), ("Live mosaic", 147, 768), ("Live-frame readout", 776, 802),
             ("Log and display", 812, 1040), ("Status bar", 1056, 1080)]
    for side, items in ((-1, left), (1, right)):
        xb = x0 - 1.2 if side < 0 else x0 + w + 1.2
        for name, a, b in items:
            ya, yb = y0 + a * k, y0 + b * k
            f.polyline([(xb - side * 0.7, ya), (xb, ya), (xb, yb), (xb - side * 0.7, yb)], DARK, 0.3)
            ym = (ya + yb) / 2
            f.line(xb, ym, xb + side * 1.2, ym, DARK, 0.3)
            if name == "Log and display":
                f.lines(xb + side * 2.0, ym - 0.5, [name, "controls"], 6.0, DARK, lead=1.2, valign="middle")
            else:
                f.text(xb + side * 2.0, ym, name, 6.0, DARK, align="right" if side < 0 else "left", valign="middle")
    return h


def ed1(f):
    f.label(0, 0, "a")
    ha = _threads(f, 0.0)
    yb = ha + 4.0
    f.label(0, yb, "b")
    _window(f, yb + 1.0)


ED1_SIZE = (180, 145.5)


# ====================================================================== ED6: seam placement in detail
def _offsets(f, x0, y0, k):
    """Each field's offset from the stage lattice (make_figures.fig3 panel a): the slide turned a quarter clockwise
    as in Fig. 1d, a stage row a column here, an offset (dx, dy) drawn as (-dy, dx), x1,000."""
    import make_figures as mf
    offs, _meta = mf.registered_offsets()
    if not offs:
        raise FileNotFoundError(f"registered_offsets.json under {mf.REG_RUN}")
    step_r, step_c, fw_, fh_ = 2.368, 3.149, 2.534, 3.460      # mm: row and column steps, the field
    mag = 1000.0
    rows = 1 + max(rc[0] for rc in offs)
    cols = 1 + max(rc[1] for rc in offs)
    for r in range(rows):
        for c in range(cols):
            f.rect(x0 + k * r * step_r, y0 + k * c * step_c, k * fw_, k * fh_, stroke="#c4cad3", width=0.12)
    for (r, c), (dx, dy) in offs.items():
        cx_ = x0 + k * (r * step_r + fw_ / 2)
        cy_ = y0 + k * (c * step_c + fh_ / 2)
        ex, ey = -dy * mag / 1000.0 * k, dx * mag / 1000.0 * k
        if math.hypot(ex, ey) < 0.15:
            f.circle(cx_, cy_, 0.18, fill=BLUE)
            continue
        f.arrow(cx_, cy_, cx_ + ex, cy_ + ey, BLUE, 0.28, 0.55)
    yb = y0 + k * ((cols - 1) * step_c + fh_) + 4.0
    f.arrow(x0, yb, x0 + 2.0 * mag / 1000.0 * k, yb, BLUE, 0.3, 0.6)
    f.text(x0 + 2.0 * mag / 1000.0 * k + 1.2, yb, "2 µm", 6.0, DARK, valign="middle")


SEAM_NONUM = False   # 5 Dec 2026: no printed errors (values to the legend)
BASE_LAB = ["Recalibrated", "lattice"]   # the baseline column's label; figs_v12 sets Fig. 5h's name (5 Dec 2026)


def _seam_methods(f, x0, y0, width):
    """One typical tissue seam as each method places it (figs_v7.fig4 panel h): overlay, misplacement map, numbers."""
    import figs_v7 as v7
    import make_figures as mf
    cz = np.load(mf.ASSETS / "fig4_crops.npz")
    pr = json.loads((mf.ASSETS / "fig4_profiles.json").read_text())
    meths = [("recalibrated lattice", BASE_LAB), ("Fiji", ["Fiji"]),
             ("BigStitcher", ["BigStitcher"]), ("ASHLAR", ["ASHLAR"]), ("MIST", ["MIST"]),
             ("FathomScan, online", ["FathomScan"]), ("truth", ["Truth"])]
    lab_w, cb_w, gap = 15.5, 8.0, 0.8
    cw = (width - lab_w - cb_w - 6 * gap) / 7
    ts = pr["tissue_seams"]
    MIS = 0.12                                               # shared colour scale of the misplacement maps
    xc0 = x0 + lab_w
    y = y0 + 6.2
    ym = y + cw + gap
    yn = ym + cw + 3.4
    for i, (name, lab) in enumerate(meths):
        x = xc0 + i * (cw + gap)
        f.lines(x + cw / 2, y - 1.3 - 2.55 * (len(lab) - 1), lab, 6.0, DARK, align="center", lead=1.2,
                bold=name.startswith("FathomScan"))
        f.image(x, y, cw, cw, cz[f"ov2|typical|{name}"])
        mm = np.clip(cz[f"mis|typical|{name}"] / MIS, -1, 1)
        f.image(x, ym, cw, cw, colormap(mm, -1, 1, v7.DIVERGING))
        if name == "truth":
            f.rect(x, ym, cw, cw, stroke="#d0d0d0", width=0.15)
            continue
        if SEAM_NONUM:
            continue
        e = pr["typical"]["methods"][name]["error_um"]
        f.text(x + 0.8, y + cw - 1.1, f"{e:.2f} µm", 6.0, "#ffffff", bold=True)
        lab_ = f"{pr['mis_rms']['typical'][name]:.3f}"
        f.rect(x + 0.4, ym + cw - 3.4, f.text_width(lab_, 6.0) + 0.9, 3.0, fill="#ffffff", alpha=0.85)
        f.text(x + 0.85, ym + cw - 1.1, lab_, 6.0, DARK)
        f.text(x + cw / 2, yn, f"{ts[name]['median']:.2f}", 6.0, DARK, align="center")
        f.text(x + cw / 2, yn + 3.0, f"{ts[name]['max']:.2f}", 6.0, DARK, align="center")
    f.text(x0, y + cw / 2, "Overlay", 6.0, DARK, valign="middle")
    f.lines(x0, ym + cw / 2 - 0.5, ["Difference", "(r.m.s.)"], 6.0, DARK, lead=1.2, valign="middle")
    if not SEAM_NONUM:
        f.text(x0, yn, "Median (µm)", 6.0, DARK)
        f.text(x0, yn + 3.0, "Worst (µm)", 6.0, DARK)
    xt = xc0 + 6 * (cw + gap)                                # the truth column carries the scale bar
    bar = 20 / (48 * 1.69) * cw
    f.rect(xt + cw - 1.0 - bar, y + cw - 1.5, bar, 0.6, fill="#ffffff")
    f.text(xt + cw - 1.0, y + cw - 2.3, "20 µm", 6.0, "#ffffff", bold=True, align="right")
    # the colour bar of the misplacement maps
    cbx = xc0 + 7 * (cw + gap) + 0.4
    for i in range(48):
        v = -MIS + 2 * MIS * i / 47
        f.rect(cbx, ym + cw - (i + 1) * cw / 48, 1.3, cw / 48 + 0.02,
               fill=v7.hexrgb(colormap(np.array([v]), -MIS, MIS, v7.DIVERGING)[0]))
    for t, s in ((-0.1, "−0.1"), (0.0, "0"), (0.1, "+0.1")):
        f.text(cbx + 2.1, ym + cw - (t + MIS) / (2 * MIS) * cw, s, 6.0, DARK, valign="middle")
    return (ym + cw if SEAM_NONUM else yn + 3.0) - y0


def ed6(f):
    f.label(0, 0, "a")
    _offsets(f, 2.0, 6.2, 1.0)
    f.label(57, 0, "b")
    _seam_methods(f, 60.0, 0.0, 120.0)


ED6_SIZE = (180, 41)


# ====================================================================== ED7: seams at 5% and 10% overlap
def ed7(f):
    """fig_ed_extra.fig_seams: the two X and two Y seams nearest the slide centre with tissue on both sides, 385 nm,
    0.8 mm crops; gold bars outside each crop, the extent of the two fields' overlap."""
    import tifffile

    import fig_ed_extra as fx
    TW, TH, HALF = 2048, 1500, 240
    UM_PX = 1.69
    size, gx = 42.0, 3.4
    x_first = 180.0 - 4 * size - 3 * gx
    for i, (label, tag) in enumerate((("5% overlap", "ov5"), ("10% overlap", "bench_default"))):
        found = glob.glob(str(fx.RUNS / tag / "scans" / "scan_*" / "area1"))
        if not found:
            raise FileNotFoundError(f"{fx.RUNS / tag}: no scan")
        folder = Path(found[0])
        pos = fx._layout(folder)
        img = tifffile.memmap(str(folder / "stitched_ch385.tif"))
        seams = fx._tissue_seams(img, pos, TW, TH, HALF)
        y0 = 5.2 + i * (size + 12.0)
        f.label(0, y0 - 4.2, "ab"[i])
        f.text(5.0, y0 - 1.5, label, 7.0, DARK)
        for j, (axis, x, y, band) in enumerate(seams):
            x, y = int(round(x)), int(round(y))
            cr = np.asarray(img[y - HALF:y + HALF, x - HALF:x + HALF], np.float32)
            lo, hi = np.percentile(cr, 1.0), np.percentile(cr, 99.7)
            a = np.clip((cr - lo) / max(hi - lo, 1.0), 0, 1)
            xx = x_first + j * (size + gx)
            f.image(xx, y0, size, size, fx._rgb(a))
            c0 = x if axis == "X" else y
            u0, u1 = (max(0.0, min(size, size * (e - (c0 - HALF)) / (2 * HALF))) for e in band)
            if axis == "X":
                f.rect(xx + u0, y0 + size + 0.7, u1 - u0, 1.1, fill=GOLD)
            else:
                f.rect(xx - 1.8, y0 + u0, 1.1, u1 - u0, fill=GOLD)
            f.text(xx + size / 2, y0 + size + 4.6, f"{axis} seam", 6.0, DARK, align="center")
            if i == 0 and j == 0:
                bar = 200.0 / UM_PX / (2 * HALF) * size
                f.rect(xx + size - bar - 2.4, y0 + size - 5.6, bar + 1.6, 4.6, fill="#000000", alpha=0.55)
                f.scalebar(xx + size - 1.6, y0 + size - 2.2, bar, "200 µm", size=6.0)


ED7_SIZE = (180, 107)
