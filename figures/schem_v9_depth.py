"""Fig. 4a (draft 9): DEPTH's network, with run E section 24's real canvas and outputs (slide 2, AP 6.0 mm, hemispheres
lying apart; DEPTH's reading kept during the scan) and its pieces as DEPTH fits them. Assets: fig_assets_v9.py."""
from __future__ import annotations

import numpy as np

from figlib import DARK, GREY
from schem_v9 import A, AS, DIVERGE, TURBO, cmap_img, crop_to, fit_image

ENC_C, DEC_C, LAT_C = "#9ec5e8", "#c7b3dd", "#8a6fb0"
PIECE_C = [(76, 120, 168), (225, 87, 89), (242, 142, 43), (89, 161, 79)]


def slab(f, x, yc, depth, size, color):
    """A feature map drawn as a slab: front face `size` tall (its spatial size), `depth` wide (its channels)."""
    dx, dy = depth * 0.6, -depth * 0.45
    y = yc - size / 2
    f.polygon([(x, y), (x + depth, y), (x + depth + dx, y + dy), (x + dx, y + dy)], fill=color, alpha=0.55,
              stroke=DARK, width=0.15)
    f.polygon([(x + depth, y), (x + depth + dx, y + dy), (x + depth + dx, y + dy + size), (x + depth, y + size)],
              fill=color, alpha=0.75, stroke=DARK, width=0.15)
    f.rect(x, y, depth, size, fill=color, stroke=DARK, width=0.15)
    return x + (depth + dx) / 2


def depth_arch(f, y0):
    d = np.load(AS / "s1_pred.npz")
    cells, ccf = d["cells"], d["ccf"]
    yc = y0 + 19.0                                  # the slabs' centre line
    yl = y0 + 32.0                                  # their labels
    # ---- input
    f.text(14, y0 + 3.0, "section on a 25-µm canvas", 5.0, DARK, bold=True, align="center", valign="middle")
    f.image(1, y0 + 5.5, 26, 26, A("s1_canvas.npy"))
    f.rect(1, y0 + 5.5, 26, 26, stroke="#888888", width=0.25)
    f.text(14, y0 + 33.6, "512 × 512 px, tissue centred;", 4.4, GREY, align="center", valign="middle")
    f.text(14, y0 + 35.8, "any angle, in pieces, face down", 4.4, GREY, align="center", valign="middle")
    f.arrow(27.8, yc, 31.6, yc, DARK, 0.3, 0.9)
    # ---- encoder and decoder
    f.rect(31.6, y0 + 0.8, 34.6, 38.6, fill="#f3f5f8", radius=1.2)
    f.rect(70.0, y0 + 0.8, 32.0, 38.6, fill="#f3f5f8", radius=1.2)
    f.text(48.9, y0 + 3.0, "ConvNeXt-T encoder", 5.2, DARK, bold=True, align="center", valign="middle")
    f.text(48.9, y0 + 5.1, "DINOv3 initialisation · 3-3-9-3 blocks", 4.3, GREY, align="center", valign="middle")
    f.text(86.0, y0 + 3.0, "feature-pyramid decoder", 5.2, DARK, bold=True, align="center", valign="middle")
    f.text(86.0, y0 + 5.1, "to stride 4: one cell = 100 µm", 4.3, GREY, align="center", valign="middle")
    enc = [(33.4, 1.5, 19.0, "96", "128²"), (40.2, 2.3, 13.5, "192", "64²"), (47.6, 3.3, 9.5, "384", "32²"),
           (56.4, 4.5, 6.5, "768", "16²")]
    dec = [(72.4, 2.2, 6.5, "16²"), (79.0, 2.2, 9.5, "32²"), (86.0, 2.2, 13.5, "64²"), (93.4, 2.2, 19.0, "128²")]
    ce, cd = [], []
    for x, dp, sz, ch, sp in enc:
        cx = slab(f, x, yc, dp, sz, ENC_C)
        ce.append(cx)
        f.text(cx, yl, ch, 4.5, DARK, align="center", valign="middle")
        f.text(cx, yl + 2.1, sp, 4.2, GREY, align="center", valign="middle")
    for x, dp, sz, sp in dec:
        cx = slab(f, x, yc, dp, sz, DEC_C)
        cd.append(cx)
        f.text(cx, yl + 2.1, sp, 4.2, GREY, align="center", valign="middle")
    ylat = yl + 4.6                                 # lateral connections, under the labels
    for xe, xd, (_, _, se, _, _), (_, _, sd, _) in zip(ce, cd[::-1], enc, dec[::-1]):
        f.polyline([(xe, yc + se / 2), (xe, yl - 1.4)], LAT_C, 0.25, (2, 1.2))
        f.polyline([(xe, yl + 3.4), (xe, ylat), (xd, ylat), (xd, yl + 3.4)], LAT_C, 0.25, (2, 1.2))
        f.polyline([(xd, yl - 1.4), (xd, yc + sd / 2)], LAT_C, 0.25, (2, 1.2))
    f.text(67.8, ylat + 1.6, "lateral connections", 4.2, LAT_C, align="center", valign="middle")
    f.arrow(64.4, yc, 71.8, yc, DARK, 0.3, 0.9)
    f.arrow(101.0, yc, 104.4, yc, DARK, 0.3, 0.9)
    f.text(102.6, yc - 2.2, "heads", 4.3, GREY, align="center", valign="middle")
    # ---- the outputs of section 24, as DEPTH read it
    mask = cells
    ap, dv, ml = ccf[0], ccf[1], ccf[2]
    lb = d["log_b"] / np.log(10)
    alo, ahi = np.percentile(ap[mask], [2, 98])
    blo, bhi = np.percentile(lb[mask], [2, 98])
    tf = 1 / (1 + np.exp(-d["tissue_fine"]))
    maps = [("AP", cmap_img(ap, mask, alo, ahi, TURBO), f"{alo / 1000:.2f}–{ahi / 1000:.2f} mm"),
            ("DV", cmap_img(dv, mask, 1100, 6800, TURBO), "1.1–6.8 mm"),
            ("ML", cmap_img(ml, mask, 2100, 9300, DIVERGE), "white = midline"),
            ("uncertainty b", cmap_img(lb, mask, blo, bhi, ["#fff7ec", "#fdd49e", "#fc8d59", "#d7301f", "#7f0000"]),
             f"{10 ** blo:.0f}–{10 ** bhi:.0f} µm"),
            ("side of midline", cmap_img(d["side"], mask, -8, 8, DIVERGE), "left · right"),
            ("tissue, 25 µm", None, "fine mask")]
    gx, gy, cw, ch_ = 105.6, y0 + 0.5, 23.6, 19.0
    for k, (title, img, sub) in enumerate(maps):
        cx = gx + (k % 3) * (cw + 0.6)
        cy = gy + (k // 3) * (ch_ + 1.2)
        if img is None:
            (t_,) = crop_to(tf > 0.5, (255 - tf * 255).astype(np.uint8), pad=8)
            img = np.repeat(t_[..., None], 3, -1)
        else:
            (img,) = crop_to(mask, img, pad=2)
            img = np.kron(img, np.ones((4, 4, 1), np.uint8))
        f.text(cx + cw / 2, cy + 1.2, title, 4.8, DARK, bold=True, align="center", valign="middle")
        fit_image(f, cx, cy + 2.6, cw, ch_ - 5.6, img)
        f.text(cx + cw / 2, cy + ch_ - 1.6, sub, 4.2, GREY, align="center", valign="middle")
    f.text(gx + 1.5 * cw + 0.6, y0 + 41.4, "for every 100-µm cell: its CCF coordinate, a Laplace scale b, tissue and side",
           4.4, DARK, align="center", valign="middle")
    # ---- second row: DEPTH's pieces -> a robust fit each -> the placement
    y2 = y0 + 45.0
    pc = A("s1_piece_cells.npy")
    img = np.full(pc.shape + (3,), 255, np.uint8)
    n = int(pc.max()) + 1
    for k in range(n):
        img[pc == k] = PIECE_C[k % len(PIECE_C)]
    (img,) = crop_to(pc >= 0, img, pad=2)
    img = np.kron(img, np.ones((4, 4, 1), np.uint8))
    f.text(1, y2 + 0.6, "DEPTH's pieces", 5.2, DARK, bold=True, valign="middle")
    fit_image(f, 1, y2 + 2.4, 26, 15.5, img)
    f.text(14, y2 + 19.6, f"{n} pieces: right, left, a fragment", 4.3, GREY, align="center", valign="middle")
    f.arrow(28.2, y2 + 10, 31.8, y2 + 10, DARK, 0.3, 0.9)
    f.box(32.2, y2 + 3.0, 33.0, 14.0, "robust plane fit, each piece", "Huber; weights tissue / b; shear removed", size=5.1)
    f.arrow(65.8, y2 + 10, 69.4, y2 + 10, DARK, 0.3, 0.9)
    f.box(69.8, y2 + 3.0, 33.0, 14.0, "an anchoring per piece", "AP · 2 cutting angles · rotation · scale", size=5.1)
    f.arrow(103.4, y2 + 10, 107.0, y2 + 10, DARK, 0.3, 0.9)
    fit_image(f, 107.4, y2 + 0.4, 32, 20, A("explorer_coronal.npy"))
    f.lines(141.6, y2 + 2.2, ["then, for the series: one", "cutting angle and a robust", "smooth curve in section number;",
                              "in FathomScan, faces from", "the neighbours and the", "outline fitted to the tissue"],
            4.4, DARK)
    f.text(1, y2 + 23.2, "run E section 24 (slide 2, AP 6.0 mm, hemispheres lying apart): its canvas and DEPTH's "
                         "outputs as kept during the scan; right, the section placed, in FathomScan's 3D explorer", 4.3,
           GREY, valign="middle")
    return y2 + 25
