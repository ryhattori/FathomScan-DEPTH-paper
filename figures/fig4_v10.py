"""Figure 4, draft 10 restyle (13 Nov 2026; "tiny verbose texts ... unusual for Nature Methods"): the same panels and
data as the draft-9 fig4 (DEPTH-slide, DEPTH-section, training data, distance to each expert, error by region and
series), redrawn with 5-7 pt labels only and on one grid. Shared helpers (figs_v9_slide, schem_v9, figs_v9_boxes,
stats_marks) are used unchanged; nothing here is used by another figure."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

import figs_v9_slide as SL
from figlib import BLUE, DARK, GREY, VERMILLION, colormap
from figs_v9_boxes import _rows, box, log_axes
from figs_v9_depthdata import REAL_C, SYN_C, png
from schem_v9 import A, AS, DIVERGE, TURBO, cmap_img, crop_to, fit_image
from schem_v9_depth import DEC_C, ENC_C, LAT_C, PIECE_C, slab
from stats_marks import STATS, bracket, stacked, stars

DEPTH_C, DS_C, EXP_C = VERMILLION, BLUE, "#000000"   # colour rule 4 Dec 2026
NONEXP_C, DS1_C = GREY, "#7fb8d8"
L, R = 2.0, 178.0               # the content's left and right edges (mm)
T, LAB, SM_ = 7.0, 6.0, 5.0     # in-panel titles, labels, smallest text (pt)
BOX_F, BOX_S = "#f4f6f9", "#9aa5b4"
HEAD_C = ("#0072b2", "#009e73", "#e69f00")       # main, side, mask heads (Fig. 4b, 2 Dec 2026)
UNC = ["#fff7ec", "#fdd49e", "#fc8d59", "#d7301f", "#7f0000"]


def _arrow(f, x1, y, x2):
    f.arrow(x1, y, x2, y, DARK, 0.3, 0.9)


def _block(f, x, yc, w, h, title, sub=None):
    f.box(x, yc - h / 2, w, h, title, sub, fill=BOX_F, stroke=BOX_S, size=LAB)


# ------------------------------------------------------------------------------------------------ a
def panel_a(f, y0):
    f.label(0, y0, "a")
    f.text(5, y0 + 1.7, "DEPTH-slide", T, DARK, bold=True, valign="middle")
    # 2 Dec 2026: drawn as panel b's network - groups named, each block a slab sized by its scale (height) and channels
    # (width), channels beneath, one skip line per scale (layers as in slide_seg.onnx; Extended Data Fig. 10a)
    top = y0 + 4.5
    yc = top + 15.0
    yl, ylat = yc + 10.6, yc + 12.9
    ph = ylat + 3.4 - top
    _block(f, L, yc, 18, 9, "Slide overview")
    _arrow(f, L + 18.6, yc, 23.6)
    groups = [(24.0, 41.0, "Residual encoder"), (66.6, 10.8, "Context"), (79.0, 29.0, "U-Net decoder, head")]
    for gx, gw, gt in groups:
        f.rect(gx, top, gw, ph, fill="#f3f5f8", radius=1.2)
        f.text(gx + gw / 2, top + 2.0, gt, LAB, DARK, bold=True, align="center", valign="middle")
    dep = lambda ch: 1.0 + 2.2 * ch / 256.0                    # noqa: E731
    enc = [(32, 19.0), (64, 16.0), (128, 13.0), (192, 10.5), (256, 8.5), (256, 7.0)]
    x, ce = 25.6, []
    for ch, sz in enc:
        ce.append((slab(f, x, yc, dep(ch), sz, ENC_C), sz))
        f.text(ce[-1][0], yl, str(ch), SM_, DARK, align="center", valign="middle")
        x += dep(ch) * 1.6 + 2.0
    cx = slab(f, 68.6, yc, dep(256), 7.0, "#f1d9a8")
    f.text(cx, yl, "256", SM_, DARK, align="center", valign="middle")
    f.text(cx, yc - 6.0, "dilated", SM_, GREY, align="center", valign="middle")
    _arrow(f, x - 1.6, yc, 67.9)
    dec = [(256, 8.5), (192, 10.5), (128, 13.0), (64, 16.0)]
    x, cd = 80.6, []
    _arrow(f, 75.6, yc, 80.1)
    for ch, sz in dec:
        cd.append((slab(f, x, yc, dep(ch), sz, DEC_C), sz))
        f.text(cd[-1][0], yl, str(ch), SM_, DARK, align="center", valign="middle")
        x += dep(ch) * 1.6 + 1.9
    hx = slab(f, x + 0.4, yc, 1.1, 16.0, "#d9d2e9")
    f.text(hx, yl, "4", SM_, DARK, align="center", valign="middle")
    for (xe, se), (xd, sd) in zip(ce[1:5], cd[::-1]):          # 1/2 ... 1/16 to the decoder stage of that scale
        f.polyline([(xe, yc + se / 2), (xe, yl - 1.3)], LAT_C, 0.25, (2, 1.2))
        f.polyline([(xe, yl + 1.3), (xe, ylat), (xd, ylat), (xd, yl + 1.3)], LAT_C, 0.25, (2, 1.2))
        f.polyline([(xd, yl - 1.3), (xd, yc + sd / 2)], LAT_C, 0.25, (2, 1.2))
    f.text(L + 9, yl, "Channels", SM_, GREY, align="center", valign="middle")
    f.text(66.0, ylat + 1.8, "Skip connections, one per scale", SM_, LAT_C, align="center", valign="middle")
    _arrow(f, 108.4, yc, 111.0)
    for k, s_ in enumerate(("Tissue probability", "Centre heatmap", "Offset to centre, rows", "Offset to centre, columns")):
        f.rect(111.5, yc - 9.3 + k * 4.8, 25, 4.0, fill=BOX_F, stroke=BOX_S, width=0.25, radius=0.8)
        f.text(124.0, yc - 7.3 + k * 4.8, s_, SM_ + 0.4, DARK, align="center", valign="middle")
    _arrow(f, 137.0, yc, 139.4)
    _block(f, 140.0, yc, 18, 9, "Centre voting")
    _arrow(f, 158.6, yc, 159.4)
    _block(f, 160.0, yc, 18, 9, "Sections")
    y_maps = top + ph + 5.5
    # the model's maps on one lab slide
    out = np.load(SL.SM / "schematic_slide" / "slide_model_output.npz")
    img, o = out["image"], out["output"]
    tissue = 1 / (1 + np.exp(-o[0].astype(float))) >= 0.5
    heat = 1 / (1 + np.exp(-o[1].astype(float)))
    maps = [("Slide overview", np.repeat((255 * (1 - SL._grey(img))).astype(np.uint8)[..., None], 3, -1)),
            ("Section centres", SL._heat_rgb(heat, 0, 0.8, (213, 94, 0))),
            ("Offset to centre (hue, direction)", SL._offset_rgb(o, tissue)),
            ("Sections", SL._labels_rgb(out["sections"], img))]
    gap = 4.6
    mw = (R - L - 3 * gap) / 4
    mh = mw * img.shape[0] / img.shape[1]
    y = y_maps
    for i, (t, a) in enumerate(maps):
        x = L + i * (mw + gap)
        f.image(x, y, mw, mh, a)
        f.rect(x, y, mw, mh, stroke="#c8c8c8", width=0.2)
        f.text(x, y - 1.0, t, LAB, DARK)
        if i:
            _arrow(f, x - gap + 0.7, y + mh / 2, x - 0.7)
    return y + mh


# ------------------------------------------------------------------------------------------------ b
def _key(f, cx, y, stops, lo, hi):
    """A small colour bar centred on cx, its ends labelled."""
    w, h = 6.0, 1.0
    bar = colormap(np.linspace(0, 1, 64)[None, :], 0, 1, stops)
    f.image(cx - w / 2, y, w, h, np.ascontiguousarray(np.repeat(bar, 4, 0)))
    f.rect(cx - w / 2, y, w, h, stroke="#aaaaaa", width=0.1)
    f.text(cx - w / 2 - 0.6, y + h / 2, lo, SM_, DARK, align="right", valign="middle")
    f.text(cx + w / 2 + 0.6, y + h / 2, hi, SM_, DARK, valign="middle")


def panel_b(f, y0):
    f.label(0, y0, "b")
    f.text(5, y0 + 1.7, "DEPTH-section", T, DARK, bold=True, valign="middle")
    d = np.load(AS / "s1_pred.npz")
    cells, ccf = d["cells"], d["ccf"]
    top = y0 + 4.5
    yc = top + 18.0
    # input
    f.text(L + 13, top + 2.0, "Section, 25-µm canvas", LAB, DARK, align="center", valign="middle")
    f.image(L, yc - 13, 26, 26, A("s1_canvas.npy"))
    f.rect(L, yc - 13, 26, 26, stroke="#888888", width=0.25)
    f.text(L + 13, yc + 15.0, "512 × 512 px", SM_, GREY, align="center", valign="middle")
    _arrow(f, L + 26.6, yc, 31.8)
    # encoder, decoder
    f.rect(32.2, top, 34.0, 36.0, fill="#f3f5f8", radius=1.2)
    f.rect(70.0, top, 32.0, 36.0, fill="#f3f5f8", radius=1.2)
    f.text(49.2, top + 2.0, "ConvNeXt-T encoder", LAB, DARK, bold=True, align="center", valign="middle")
    f.text(49.2, top + 4.8, "DINOv3 pre-trained weights", SM_, GREY, align="center", valign="middle")   # Ryoma, 9 Dec 2026
    f.text(86.0, top + 2.0, "Feature-pyramid decoder", LAB, DARK, bold=True, align="center", valign="middle")
    enc = [(33.8, 1.5, 19.0, "96"), (40.4, 2.3, 13.5, "192"), (47.6, 3.3, 9.5, "384"), (56.2, 4.5, 6.5, "768")]
    dec = [(72.4, 2.2, 6.5), (79.0, 2.2, 9.5), (86.0, 2.2, 13.5), (93.4, 2.2, 19.0)]
    yl, ylat = yc + 12.2, yc + 14.6
    ce = []
    for x, dp, sz, ch in enc:
        cx = slab(f, x, yc, dp, sz, ENC_C)
        ce.append(cx)
        f.text(cx, yl, ch, SM_, DARK, align="center", valign="middle")
    cd = [slab(f, x, yc, dp, sz, DEC_C) for x, dp, sz in dec]
    for cx_ in cd:                                   # every level 1 x 1-mapped to 128 channels (stage_a.onnx)
        f.text(cx_, yl, "128", SM_, DARK, align="center", valign="middle")
    for xe, xd, (_, _, se, _), (_, _, sd) in zip(ce, cd[::-1], enc, dec[::-1]):
        f.polyline([(xe, yc + se / 2), (xe, yl - 1.3)], LAT_C, 0.25, (2, 1.2))
        f.polyline([(xe, yl + 1.3), (xe, ylat), (xd, ylat), (xd, yl + 1.3)], LAT_C, 0.25, (2, 1.2))
        f.polyline([(xd, yl - 1.3), (xd, yc + sd / 2)], LAT_C, 0.25, (2, 1.2))
    f.text(86.0, ylat + 1.7, "Lateral connections", SM_, LAT_C, align="center", valign="middle")
    _arrow(f, 64.6, yc, 71.8)
    # the three heads on the decoder's finest level (stage_a.onnx): main (5 outputs per 100-um cell), side (1), mask (1);
    # each set beside the maps it gives (main: the AP/DV/ML row; side and mask: the second row), fed by one bus
    hx, hw = 105.2, 13.6
    r1, r2 = top + 3.6 + 5.6, top + 18.4 + 3.6 + 5.6                # the two map rows' image centres
    heads = [("Main head", "5 outputs", HEAD_C[0], r1, 5.6),
             ("Side head", "1 output", HEAD_C[1], r2 - 3.1, 5.6),
             ("Mask head", "1 output", HEAD_C[2], r2 + 3.1, 5.6)]
    f.text(hx + hw / 2, top + 2.0, "Heads", LAB, DARK, bold=True, align="center", valign="middle")
    bx = 102.9
    f.line(101.0, yc, bx, yc, GREY, 0.3)
    f.line(bx, heads[0][3], bx, heads[2][3], GREY, 0.3)
    for t_, s_, c_, hc, hh in heads:
        f.arrow(bx, hc, hx - 0.25, hc, GREY, 0.3, 0.8)
        f.rect(hx, hc - hh / 2, hw, hh, fill=c_, alpha=0.13, radius=1.0)
        f.rect(hx, hc - hh / 2, hw, hh, stroke=c_, width=0.25, radius=1.0)
        f.text(hx + hw / 2, hc - 1.05, t_, SM_ + 0.3, DARK, bold=True, align="center", valign="middle")
        f.text(hx + hw / 2, hc + 1.35, s_, SM_ - 0.5, "#4a5160", align="center", valign="middle")
    # outputs
    mask = cells
    ap, dv, ml = ccf[0], ccf[1], ccf[2]
    lb = d["log_b"] / np.log(10)
    alo, ahi = np.percentile(ap[mask], [2, 98])
    blo, bhi = np.percentile(lb[mask], [2, 98])
    tf = 1 / (1 + np.exp(-d["tissue_fine"]))
    maps = [("AP", cmap_img(ap, mask, alo, ahi, TURBO), TURBO, f"{alo / 1000:.2f}", f"{ahi / 1000:.2f} mm"),
            ("DV", cmap_img(dv, mask, 1100, 6800, TURBO), TURBO, "1.1", "6.8 mm"),
            ("ML", cmap_img(ml, mask, 2100, 9300, DIVERGE), DIVERGE, "2.1", "9.3 mm"),
            ("Uncertainty b", cmap_img(lb, mask, blo, bhi, UNC), UNC, f"{10 ** blo:.0f}", f"{10 ** bhi:.0f} µm"),
            ("Side of midline", cmap_img(d["side"], mask, -8, 8, DIVERGE), DIVERGE, "Left", "Right"),
            ("Tissue mask", None, None, "", "")]
    gx, gap = 121.0, 0.7
    cw = (R - gx - 2 * gap) / 3
    ch_ = 17.6
    for k, (title, img, stops, lo, hi) in enumerate(maps):
        cx = gx + (k % 3) * (cw + gap)
        cy = top + (k // 3) * (ch_ + 0.8)
        if img is None:
            (t_,) = crop_to(tf > 0.5, (255 - tf * 255).astype(np.uint8), pad=8)
            img = np.repeat(t_[..., None], 3, -1)
        else:
            (img,) = crop_to(mask, img, pad=2)
            img = np.kron(img, np.ones((4, 4, 1), np.uint8))
        f.text(cx + cw / 2, cy + 2.0, title, LAB, DARK, align="center", valign="middle")
        fit_image(f, cx, cy + 3.6, cw, 11.2, img)
        f.circle(cx + 1.0, cy + 2.0, 0.75, fill=HEAD_C[0 if k < 4 else k - 3])    # which head gives the map
        if stops:
            _key(f, cx + cw / 2 - (1.6 if hi.endswith("m") else 0), cy + 15.5, stops, lo, hi)
    # pieces -> fits -> the section placed
    y2 = top + 39.5
    ym = y2 + 12.0
    pc = A("s1_piece_cells.npy")
    img = np.full(pc.shape + (3,), 255, np.uint8)
    for k in range(int(pc.max()) + 1):
        img[pc == k] = PIECE_C[k % len(PIECE_C)]
    (img,) = crop_to(pc >= 0, img, pad=2)
    img = np.kron(img, np.ones((4, 4, 1), np.uint8))
    f.text(L + 13, y2 + 2.0, "Pieces", LAB, DARK, align="center", valign="middle")
    fit_image(f, L, y2 + 4.0, 26, 18, img)
    bw, bh, st = 31.5, 11.0, 36.4
    xs = [33.0 + i * st for i in range(3)]
    for x, (t, s) in zip(xs, (("Plane fit", "per piece"), ("Series fit", "angle, AP curve"),
                               ("Outline fit", "after face check"))):
        _arrow(f, x - st + bw + 0.7 if x > xs[0] else L + 26.6, ym, x - 0.6)
        _block(f, x, ym, bw, bh, t, s)
    for x1, x2, s in ((xs[0], xs[1] + bw, "DEPTH"), (xs[2], xs[2] + bw, "FathomScan")):
        f.line(x1 + 0.5, ym - bh / 2 - 1.5, x2 - 0.5, ym - bh / 2 - 1.5, GREY, 0.25)
        f.text((x1 + x2) / 2, ym - bh / 2 - 3.3, s, LAB, GREY, align="center", valign="middle")
    # the section placed, the atlas outline fitted to the tissue (make_fig1_placed.py, 13 Nov 2026; 10.135 um per px)
    ex = np.asarray(__import__("PIL.Image", fromlist=["Image"]).open(str(AS / "s1_placed_snapped.png")).convert("RGB"))[40:740, 70:1030]
    hi_ = 23.0
    wi = hi_ * ex.shape[1] / ex.shape[0]
    xi = R - wi
    _arrow(f, xs[2] + bw + 0.7, ym, xi - 0.6)
    f.image(xi, ym - hi_ / 2, wi, hi_, ex)
    f.scalebar(R - 1.5, ym + hi_ / 2 - 1.6, 2000 / 10.135 / ex.shape[1] * wi, "2 mm", size=SM_)
    return ym + hi_ / 2


# ------------------------------------------------------------------------------------------------ c
def panel_c(f, y0):
    f.label(0, y0, "c")
    x0 = L
    f.text(5, y0 + 1.7, "Allen sections (25%)", LAB, REAL_C, bold=True, valign="middle")
    tw, th, ty = 14.0, 11.5, y0 + 4.4
    fit_image(f, x0, ty, tw, th, png("t_allen_ish.png"))
    fit_image(f, x0 + 15, ty, tw, th, png("t_allen_conn.png"))
    f.arrow(x0 + 30.2, ty + th / 2, x0 + 33.4, ty + th / 2, DARK, 0.3, 0.9)
    fit_image(f, x0 + 34.6, ty, tw, th, png("t_allen_target_rgb.png"))
    for cx, s in ((x0 + 7, "In situ"), (x0 + 22, "Connectivity"), (x0 + 41.6, "Target")):
        f.text(cx, ty + th + 1.8, s, LAB, DARK, align="center", valign="middle")
    f.lines(x0 + 50.4, ty + 5.0, ["Colour:", "ML, DV, AP"], SM_, GREY)
    y1 = y0 + 27.0
    f.text(x0, y1, "Synthetic sections (75%)", LAB, SYN_C, bold=True, valign="middle")
    ty = y1 + 2.6
    fit_image(f, x0, ty + 1.0, 17.5, th - 2.0, png("t_atlas_sagittal.png"))
    for k, name in enumerate(("t_synth_render.png", "t_synth_damaged.png", "t_synth_lab_ap.png")):
        x = x0 + 21.0 + 15.0 * k
        f.arrow(x - 3.0, ty + th / 2, x - 0.4, ty + th / 2, DARK, 0.3, 0.9)
        fit_image(f, x, ty, 12.0, th, png(name))
    for cx, s in ((x0 + 8.8, "Atlas cut"), (x0 + 27.0, "Rendered"), (x0 + 42.0, "Damaged"), (x0 + 57.0, "AP label")):
        f.text(cx, ty + th + 1.8, s, LAB, DARK, align="center", valign="middle")


# ------------------------------------------------------------------------------------------------ d
DEPTH_LAB = "DEPTH"   # figs_v12.fig3 sets "DEPTH, single plane" (5 Dec 2026: the network's plane per section)


def panel_d(f, x0, y0):
    """The draft-9 panel's boxes, points and brackets (same data, seeds and tests), on a shared y axis."""
    f.label(x0, y0, "d")
    sys.path.insert(0, str(Path(__file__).resolve().parent / "analysis"))
    from fig_stats import distance_to_experts
    te = distance_to_experts()
    order = [("other expert", EXP_C, "Other expert"), ("intermediates", NONEXP_C, "Intermediates"),
             ("novices", NONEXP_C, "Novices"), ("DEPTH", DEPTH_C, DEPTH_LAB),
             ("DeepSlice single", DS1_C, "DeepSlice, single"), ("DeepSlice ensemble", DS_C, "DeepSlice, ensemble")]
    names = [n for n, _, _ in order]
    iD = names.index("DEPTH") + 1
    aw = 43.0
    xa = R - 2 * aw - 5.0
    for j, e in enumerate(("expert1", "expert2")):
        ax = log_axes(f, xa + j * (aw + 5.0), y0 + 12.5, aw, 25, len(order), (20, 15000), size=LAB,
                      ylabel="Distance (µm)" if j == 0 else "", **({} if j == 0 else {"labels": [""] * 6}))
        f.text(ax.x + ax.w / 2, y0 + 1.7, f"To expert {e[-1]}", LAB, DARK, bold=True, align="center", valign="middle")
        ax.hline(float(np.median(te[e]["other expert"])), GREY, 0.25, dash=(3, 2))
        tops = {}
        for i, (name, col, lab) in enumerate(order, 1):
            tops[i] = box(ax, i, te[e][name], col, 4.2, seed=10 * j + i, r=0.11)
            f.text(ax.X(i) + 0.6, ax.y + ax.h + 2.2, lab, LAB, DARK, align="right", valign="middle", rotate=-40)
        st = lambda name: stars(STATS["4c"][f"to expert {e[-1]}, {name}"]["p_holm"])
        g = 0.35
        n = lambda i: names[i - 1]
        l1 = min(tops[iD - 1], tops[iD], tops[iD + 1])
        bracket(f, ax.X(iD - 1), ax.X(iD) - g, l1, st(n(iD - 1)))
        bracket(f, ax.X(iD) + g, ax.X(iD + 1), l1, st(n(iD + 1)))
        l2 = min(min(tops[i] for i in range(iD - 2, iD + 3)), l1 - 1.4 - 2.3)
        bracket(f, ax.X(iD - 2), ax.X(iD) - g, l2, st(n(iD - 2)))
        bracket(f, ax.X(iD) + g, ax.X(iD + 2), l2, st(n(iD + 2)))
        l3 = min(min(tops.values()), l2 - 1.4 - 2.3)
        bracket(f, ax.X(iD - 3), ax.X(iD) - g, l3, st(n(iD - 3)))


# ------------------------------------------------------------------------------------------------ e
def panel_e(f, y0):
    """The draft-9 panel's boxes (same data, seeds and tests), the two plots at one group pitch."""
    f.label(0, y0, "e")
    rows = _rows("per_section_errors_v050.csv")
    regions = [("olfactory_frontal", "Olfactory,\nfrontal"), ("forebrain", "Forebrain"), ("posterior", "Posterior")]
    series = sorted(STATS["4d_series"])
    pitch, w = 15.6, 4.2
    ya, ha = y0 + 6.0, 24.0    # 5 Dec: closer to the titles now the counts are gone

    def group(ax, i, sub, st, seed, name):
        ta = box(ax, i - 0.2, [float(r["err_depth_0_5_0"]) for r in sub], DEPTH_C, w, seed=seed)
        tb = box(ax, i + 0.2, [float(r["err_ds_ensemble_ai"]) for r in sub], DS_C, w, seed=seed + 50)
        stacked(f, [(ax.X(i - 0.2), ax.X(i + 0.2), min(ta, tb), stars(st["p_holm"]))])
        for j, s_ in enumerate(name.split("\n")):
            f.text(ax.X(i), ax.y + ax.h + 2.2 + j * 2.5, s_, LAB, DARK, align="center", valign="middle")
        pass   # the a_better/n counts are no longer printed (5 Dec 2026)

    xr = 14.0
    ax = log_axes(f, xr, ya, 3 * pitch, ha, 3, (20, 40000), ylabel="Error (µm)", size=LAB)
    f.text(ax.x + ax.w / 2, y0 + 1.7, "By region", LAB, DARK, bold=True, align="center", valign="middle")
    for i, (g, name) in enumerate(regions, 1):
        group(ax, i, [r for r in rows if r["region_group"] == g], STATS["4d_region"][g], i, name)
    xs = xr + 3 * pitch + 8.0
    ax = log_axes(f, xs, ya, len(series) * pitch, ha, len(series), (20, 40000), ylabel="", size=LAB,
                  labels=[""] * 6)
    f.text(ax.x + ax.w / 2, y0 + 1.7, "By series", LAB, DARK, bold=True, align="center", valign="middle")
    for i, s_ in enumerate(series, 1):
        group(ax, i, [r for r in rows if r["series_id"] == s_], STATS["4d_series"][s_], 10 + i, s_)
    xk = R
    yk = y0 + 1.7 if DEPTH_LAB == "DEPTH" else y0 + 4.6      # the longer label: below the title
    for c, s in ((DS_C, "DeepSlice, ensemble"), (DEPTH_C, DEPTH_LAB)):
        xk -= f.text_width(s, LAB)
        f.text(xk, yk, s, LAB, DARK, valign="middle")
        f.rect(xk - 2.8, yk - 1.0, 2.0, 2.0, fill=c)
        xk -= 6.5


def draw(f):
    ya = panel_a(f, 0.0)
    yb = panel_b(f, ya + 3.5)
    yc = yb + 4.0
    panel_c(f, yc)
    panel_d(f, 69.0, yc)
    panel_e(f, yc + 56.0)
