"""Draft 10 restyle (13 Nov 2026) of two Extended Data figures, for Nature Methods ("tiny verbose texts"):
old Extended Data Fig. 11 (new 6; how DEPTH places a section, and a series) and old Extended Data Fig. 15 (new 10;
DEPTH-slide in detail). Same panels, images and numbers as figs_v9_depthdata.ed11 and figs_v9_slide.ed15, redrawn with
5-7 pt labels only: numbered steps without paragraphs, the network in the style of Fig. 4a, and the two text tables as
a clean table (d) and a bar chart (e). The shared helpers are used unchanged; nothing here is used by another figure."""
from __future__ import annotations

import csv
import json

import numpy as np

import figs_v9_slide as SL
from figlib import BLUE, DARK, GREY, LIGHT, VERMILLION
from figs_v9_depthdata import DATA, FS_C, SYN_C, png, twin_lobes
from schem_v9 import fit_image

L, R = 2.0, 178.0
T, LAB, SM_ = 7.0, 6.0, 5.0
BOX_F, BOX_S = "#f4f6f9", "#9aa5b4"
PIPE_C = "#555555"
ED11_H, ED15_H = 93.0, 165.0   # ED15 165 since 5 Dec 2026 (10d dropped; was 218, then 207)


def _arrow(f, x1, y, x2):
    f.arrow(x1, y, x2, y, DARK, 0.3, 0.9)


# ------------------------------------------------------------------------------------------ old Extended Data Fig. 11
def _step(f, x, y, n, title, color):
    f.circle(x + 1.7, y + 1.7, 1.7, fill=color)
    f.text(x + 1.7, y + 1.75, str(n), LAB, "#ffffff", bold=True, align="center", valign="middle")
    f.text(x + 4.4, y + 1.75, title, T, DARK, bold=True, valign="middle")


def ed11(f):
    PUR = SYN_C
    # ---------------------------------------------------------------- each section
    f.text(L, 2.0, "Each section", T, PUR, bold=True, valign="middle")
    ys = 5.0                    # step titles
    yi = 11.0                   # top of the images
    ya = yi + 16.0              # the arrows' line
    _step(f, L, ys, 1, "Section on canvas", PUR)
    fit_image(f, L, yi, 26, 15, png("p_input.png"))
    f.arrow(L + 13, yi + 15.3, L + 13, yi + 17.0, DARK, 0.3, 0.9)
    fit_image(f, L, yi + 17.4, 26, 15, png("p_canvas.png"))
    f.text(L + 13, yi + 34.6, "512 × 512 px", SM_, GREY, align="center", valign="middle")
    _arrow(f, 29.4, ya, 32.2)
    _step(f, 33.5, ys, 2, "Network reading", PUR)
    maps = [("p_ap.png", "AP"), ("p_dv.png", "DV"), ("p_ml.png", "ML"), ("p_b.png", "Error scale b"),
            ("p_side.png", "Side of midline")]
    for k, (name, lab) in enumerate(maps):
        cx, cy = 33.5 + (k % 3) * 15.6, yi + (k // 3) * 17.4
        fit_image(f, cx, cy, 14.6, 12.4, png(name))
        f.text(cx + 7.3, cy + 14.0, lab, LAB, DARK, align="center", valign="middle")
    _arrow(f, 81.0, ya, 83.8)
    _step(f, 85.0, ys, 3, "Pieces", PUR)
    fit_image(f, 85.0, ya - 11, 26, 22, png("p_pieces.png"))
    _arrow(f, 112.4, ya, 115.2)
    _step(f, 116.5, ys, 4, "Plane per piece", PUR)
    fit_image(f, 116.5, ya - 12.5, 37, 23, png("p_place_pieces.png"))
    f.text(135.0, ya + 13.0, "Per piece", LAB, PUR, bold=True, align="center", valign="middle")
    fit_image(f, 155.0, ya - 8.5, 23, 15, png("p_place_whole.png"))
    f.text(166.5, ya + 13.0, "One plane", LAB, DARK, align="center", valign="middle")
    # ---------------------------------------------------------------- the series, and FathomScan
    y = 49.5
    f.text(L, y + 2.0, "The series", T, PUR, bold=True, valign="middle")
    if not ALL_DEPTH:
        f.text(116.5, y + 2.0, "FathomScan", T, FS_C, bold=True, valign="middle")
    fs_c = PUR if ALL_DEPTH else FS_C
    ys = y + 5.0
    yc = ys + 18.5              # the schematics' centre line
    _step(f, L, ys, 5, "Series fit", PUR)
    d = json.load(open(DATA / "series.json", encoding="utf-8"))
    pts = sorted((v["nr"], v["own_ap"] / 1000, v["series_ap"] / 1000, v["outlier"]) for k, v in d.items()
                 if k.startswith("CamKII"))
    ax = f.axes(12, ys + 6.5, 40, 24, (100, 600), (14, 1), xticks=(123, 348, 573), yticks=(2, 6, 10, 13),
                xlabel="Section number", ylabel="AP (mm)", size=LAB)
    ax.plot([p[0] for p in pts], [p[2] for p in pts], PUR, 0.5)
    for nr, own, ser, out in pts:
        if out:
            f.circle(ax.X(nr), ax.Y(own), 0.7, stroke=DARK, width=0.45)
        else:
            f.circle(ax.X(nr), ax.Y(own), 0.45, fill="#ffffff", stroke=DARK, width=0.2)
    kx, ky = 57.5, ys + 9.0
    f.circle(kx + 1.5, ky, 0.45, fill="#ffffff", stroke=DARK, width=0.2)
    f.text(kx + 4.2, ky, "Own reading", LAB, DARK, valign="middle")
    f.line(kx, ky + 3.4, kx + 3.0, ky + 3.4, PUR, 0.5)
    f.text(kx + 4.2, ky + 3.4, "After series fit", LAB, DARK, valign="middle")
    f.circle(kx + 1.5, ky + 6.8, 0.7, stroke=DARK, width=0.45)
    f.text(kx + 4.2, ky + 6.8, "Flagged", LAB, DARK, valign="middle")
    _arrow(f, 81.0, yc, 83.8)
    _step(f, 85.0, ys, 6, "Linear outline fit", PUR)
    r = 4.5
    twin_lobes(f, 91.0, yc + 0.6, r)
    twin_lobes(f, 92.5, yc - 0.6, r, fill=None, stroke=PUR)
    _arrow(f, 98.4, yc, 100.6)
    twin_lobes(f, 106.3, yc, r)
    twin_lobes(f, 106.3, yc, r, fill=None, stroke=PUR)
    f.text(91.7, yc + 8.6, "Before", LAB, DARK, align="center", valign="middle")
    f.text(106.3, yc + 8.6, "After", LAB, DARK, align="center", valign="middle")
    _arrow(f, 112.4, yc, 115.2)
    _step(f, 116.5, ys, 7, "Face-down check", fs_c)
    for k, (lab, mark) in enumerate((("n − 1", GREY), ("n", VERMILLION), ("n + 1", GREY))):
        cx = 121.5 + k * 10.0
        twin_lobes(f, cx, yc, 2.9, stroke="#8a8f98", width=0.25)
        f.circle(cx + (1.4 if k == 1 else -1.4), yc - 0.6, 0.6, fill=mark)
        f.text(cx, yc + 8.6, lab, LAB, DARK, align="center", valign="middle")
    f.text(131.5, yc - 6.4, "Mirrored", LAB, VERMILLION, bold=True, align="center", valign="middle")
    _arrow(f, 147.0, yc, 149.8)
    _step(f, 151.0, ys, 8, "Bent outline fit", fs_c)
    twin_lobes(f, 164.5, yc, r)
    f.p.save()
    f.p.translate(164.5, yc)
    f.p.scale(1.05, 0.95)
    twin_lobes(f, 0, 0, r, fill=None, stroke=fs_c)
    f.p.restore()


ALL_DEPTH = True   # 5 Dec 2026: all eight steps are DEPTH's (no "FathomScan" header over 7-8; text PC)


# ------------------------------------------------------------------------------------------ old Extended Data Fig. 15
STEM_F, STEM_S = "#e4e7ec", "#8a93a0"
ENC_F, ENC_S = "#cfe2f3", "#7d9bbd"
CTX_F, CTX_S = "#f4e3c3", "#b98d3c"
DEC_F, DEC_S = "#d9ead3", "#7fa874"
HEAD_F, HEAD_S = "#e6dcef", "#8e74a8"


def _arch(f, y0):
    """DEPTH-slide's network (2 Dec 2026: every block's kind shown and keyed, as read from slide_seg.onnx): a 3 x 3 stem,
    five encoder stages of two residual blocks (the first strided), two dilated residual blocks, four decoder stages
    (bilinear x2, the encoder's same-scale features concatenated, one residual block) and a head to four maps."""
    yc = y0 + 13.0
    f.box(L, yc - 4.5, 20, 9, "Slide overview", fill=BOX_F, stroke=BOX_S, size=LAB)
    _arrow(f, L + 20.6, yc, 25.4)
    blocks = [("1", 32, 9.0, STEM_F, STEM_S, "Stem")]
    blocks += [(sc, c, 16 - k * 1.8, ENC_F, ENC_S, None) for k, (sc, c) in
               enumerate((("1/2", 64), ("1/4", 128), ("1/8", 192), ("1/16", 256), ("1/32", 256)))]
    blocks += [("1/32", 256, 8.0, CTX_F, CTX_S, None)]
    blocks += [(sc, c, 7 + k * 2.2, DEC_F, DEC_S, None) for k, (sc, c) in
               enumerate((("1/16", 256), ("1/8", 192), ("1/4", 128), ("1/2", 64)))]
    blocks += [("1/2", 4, 9.0, HEAD_F, HEAD_S, None)]
    x, xs = 26.5, []
    for k, (sc, c, hh, fill, stroke, _) in enumerate(blocks):
        w = 4.2
        f.rect(x, yc - hh / 2, w, hh, fill=fill, stroke=stroke, width=0.2)
        f.text(x + w / 2, yc + 10.4, sc, SM_, DARK, align="center", valign="middle")
        f.text(x + w / 2, yc + 12.7, str(c), SM_, GREY, align="center", valign="middle")
        xs.append(x + w / 2)
        x += w + (2.4 if k in (0, 5, 6, 10) else 1.6)
    f.text(L + 10, yc + 10.4, "Scale", SM_, DARK, align="center", valign="middle")
    f.text(L + 10, yc + 12.7, "Channels", SM_, GREY, align="center", valign="middle")
    for cx, s_ in (((xs[1] + xs[5]) / 2, "Encoder"), (xs[6], "Context"), ((xs[7] + xs[10]) / 2, "Decoder"),
                   (xs[11], "Head")):
        f.text(cx, yc - 10.4, s_, LAB, DARK, align="center", valign="middle")
    f.text(xs[0], yc - 10.4, "Stem", LAB, DARK, align="center", valign="middle")
    # skips: each encoder stage (1/2-1/16) to the decoder stage of its scale
    f.polyline([(xs[1], yc + 14.4), (xs[1], yc + 15.6), (xs[10], yc + 15.6), (xs[10], yc + 14.4)], GREY, 0.25, (2, 1.2))
    f.text((xs[1] + xs[10]) / 2, yc + 17.3, "Skip connections: each encoder stage to the decoder stage of its scale",
           SM_, GREY, align="center", valign="middle")
    xh = x + 1.4
    _arrow(f, x - 1.2, yc, xh - 0.6)
    for k, s_ in enumerate(("Tissue probability", "Centre heatmap", "Offset to centre, rows", "Offset to centre, columns")):
        f.rect(xh, yc - 9.3 + k * 4.8, 29, 4.0, fill=BOX_F, stroke=BOX_S, width=0.25, radius=0.8)
        f.text(xh + 14.5, yc - 7.3 + k * 4.8, s_, LAB, DARK, align="center", valign="middle")
    xv = xh + 32.4
    _arrow(f, xh + 29.6, yc, xv - 0.6)
    wv = (R - xv - 3.0) / 2
    f.box(xv, yc - 4.5, wv, 9, "Centre voting", fill=BOX_F, stroke=BOX_S, size=LAB)
    _arrow(f, xv + wv + 0.5, yc, xv + wv + 2.5)
    f.box(R - wv, yc - 4.5, wv, 9, "Sections", fill=BOX_F, stroke=BOX_S, size=LAB)
    # the key: what each kind of block is
    yk = yc + 21.5
    key = [(STEM_F, STEM_S, "Stem", "3 × 3 convolution, ReLU (full resolution)"),
           (ENC_F, ENC_S, "Encoder stage", "2 residual blocks; the first with stride 2 (halves the scale)"),
           (CTX_F, CTX_S, "Context", "2 residual blocks of 3 × 3 convolutions dilated 2 and 4"),
           (DEC_F, DEC_S, "Decoder stage", "bilinear upsampling × 2, skip concatenated, 1 residual block"),
           (HEAD_F, HEAD_S, "Head", "3 × 3 convolution, ReLU, 1 × 1 convolution to 4 maps; bilinear × 2 to full size")]
    for k, (fill, stroke, name, what) in enumerate(key):
        yy = yk + k * 2.9
        f.rect(L + 1, yy - 1.0, 2.4, 2.0, fill=fill, stroke=stroke, width=0.2)
        f.text(L + 4.4, yy, name, SM_, DARK, bold=True, valign="middle")
        f.text(L + 21.0, yy, what, SM_, DARK, valign="middle")
    # the residual block
    xr, yr = 112.0, yk + 1.8
    f.text(xr, yk - 1.0, "Residual block", SM_, DARK, bold=True, valign="middle")
    steps = ["3 × 3 conv", "ReLU", "3 × 3 conv", "+", "ReLU"]
    ws = [11.5, 6.0, 11.5, 3.0, 6.0]
    xx = xr + 4.0
    f.text(xr + 1.0, yr + 3.0, "x", SM_, DARK, valign="middle")
    _arrow(f, xr + 2.2, yr + 3.0, xx - 0.3)
    cx_plus = None
    for k, (s_, w) in enumerate(zip(steps, ws)):
        if s_ == "+":
            f.circle(xx + w / 2, yr + 3.0, 1.3, fill="#ffffff", stroke=DARK, width=0.25)
            f.text(xx + w / 2, yr + 3.05, "+", SM_, DARK, bold=True, align="center", valign="middle")
            cx_plus = xx + w / 2
        else:
            f.rect(xx, yr + 1.6, w, 2.8, fill=BOX_F, stroke=BOX_S, width=0.2, radius=0.5)
            f.text(xx + w / 2, yr + 3.0, s_, SM_, DARK, align="center", valign="middle")
        if k < len(steps) - 1:
            _arrow(f, xx + w + 0.2, yr + 3.0, xx + w + 1.6)
        xx += w + 1.8
    f.polyline([(xr + 3.0, yr + 3.0), (xr + 3.0, yr + 7.6), (cx_plus, yr + 7.6), (cx_plus, yr + 4.4)], DARK, 0.25)
    f.text((xr + 3.0 + cx_plus) / 2, yr + 9.2, "shortcut: identity, or 1 × 1 conv where scale or channels change",
           SM_, GREY, align="center", valign="middle")
    return yk + 4 * 2.9 + 3.0


def _table_d(f, x0, y0):
    if NONUM:
        return _bars_d(f, x0, y0)
    return _table_d_numbers(f, x0, y0)


DROP_D = True   # ED 10d (grouping scores) not drawn for the first submission
NONUM = True    # draft 12 (5 Dec 2026): ED 10d as bars, no printed counts (they go to the legend)


def _grouping_scores():
    sm = SL.SM
    sc = {(r["set"], r["method"]): r for r in csv.DictReader(open(sm / "grouping_scores.csv", encoding="utf-8"))}
    fin = {(r["set"], r["method"]): r for r in csv.DictReader(open(SL.FINAL / "grouping_scores.csv", encoding="utf-8"))}
    sc.update({(s, "final"): fin[(s, "stray_joins 39a171e")] for s, m in fin if m == "fathomscan_model (item 11)"})
    now = SL.DATA / "24_grouping_e35bd90" / "grouping_scores.csv"
    for r in csv.DictReader(open(now, encoding="utf-8")):
        sc[(r["set"], {"fathomscan_model": "fathomscan_model",
                       "fathomscan_model_stray_joins": "final"}[r["method"]])] = r
    return sc


def _per_slide():
    """Per-slide counts behind _grouping_scores (item 11 for the model map and the synthetic set's pieces, item 24
    for FathomScan's pieces and + joins); their sums equal the table's totals (checked 5 Dec 2026)."""
    out = {}
    for r in csv.DictReader(open(SL.SM / "grouping_per_slide.csv", encoding="utf-8")):
        if r["method"] in ("model_pixels", "fathomscan_model"):
            out.setdefault((r["set"], r["method"]), []).append(r)
    now = {}
    for r in csv.DictReader(open(SL.DATA / "24_grouping_e35bd90" / "grouping_per_slide.csv", encoding="utf-8")):
        k = (r["set"], {"fathomscan_model": "fathomscan_model", "fathomscan_model_stray_joins": "final"}[r["method"]])
        now.setdefault(k, []).append(r)
    out.update(now)
    return out


def _slide_ci(rows, key, n_boot=4000, seed=20261205):
    """95% CI of sum(key) / sum(true) in %, slides resampled with replacement."""
    k = np.array([int(r[key]) for r in rows], float)
    t = np.array([int(r["true"]) for r in rows], float)
    idx = np.random.default_rng(seed).integers(0, len(rows), (n_boot, len(rows)))
    v = 100 * k[idx].sum(1) / np.maximum(t[idx].sum(1), 1)
    return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


def _bars_d(f, x0, y0):
    """ED 10d (5 Dec 2026, Ryoma): the Allen test slides only (80 slides, 751 sections). DEPTH's grouping (FathomScan's
    found pieces grouped by the slide model, then stray_joins, which changes no score; item 24, e35bd90) against the
    slide model's own map. Bars: share of true sections; one-sided error bars: upper end of the 95% CI, slides
    resampled. No printed values (they go to the legend)."""
    sc = _grouping_scores()
    ps = _per_slide()
    st = "allen_test_v3"
    meths = [("final", "DEPTH", VERMILLION), ("model_pixels", "Slide network's own map", "#b8b8b8")]
    yt, h = y0 + 7.0, 26.0
    bw, gap = 3.2, 0.6

    def bars(ax, keys):
        for g, k in enumerate(keys):
            for mi, (m, _lab, col) in enumerate(meths):
                r = sc[(st, m)]
                v = 100 * int(r[k]) / int(r["true"])
                hi = _slide_ci(ps[(st, m)], k)[1]
                xc = ax.X(g) + (mi - 0.5) * (bw + gap)
                f.rect(xc - bw / 2, ax.Y(v), bw, ax.Y(0) - ax.Y(v), fill=col)
                if hi > v + 1e-9:
                    f.line(xc, ax.Y(v), xc, ax.Y(hi), DARK, 0.3)
                    f.line(xc - 0.6, ax.Y(hi), xc + 0.6, ax.Y(hi), DARK, 0.3)

    a1 = f.axes(x0 + 10.0, yt, 14.0, h, (-0.6, 0.6), (0, 100), yticks=(0, 50, 100), xticks=[],
                ylabel="Sections (%)", size=LAB)
    bars(a1, ["exact"])
    f.text(a1.X(0), yt + h + 1.6, "Found", LAB, DARK, align="center", valign="top")
    f.text(a1.X(0), yt + h + 4.0, "exactly", LAB, DARK, align="center", valign="top")
    a2 = f.axes(x0 + 36.0, yt, 42.0, h, (-0.6, 2.6), (0, 5), yticks=(0, 1, 2, 3, 4, 5), xticks=[],
                ylabel="Sections (%)", size=LAB)
    bars(a2, ["false_joins", "missed_joins", "missed"])
    for g, (l1, l2) in enumerate((("Two", "merged"), ("One", "split"), ("Not", "found"))):
        f.text(a2.X(g), yt + h + 1.6, l1, LAB, DARK, align="center", valign="top")
        f.text(a2.X(g), yt + h + 4.0, l2, LAB, DARK, align="center", valign="top")
    kx, ky = x0 + 84.0, yt + 2.0
    for mi, (_m, lab, col) in enumerate(meths):
        f.rect(kx, ky + mi * 3.2 - 0.9, 1.8, 1.8, fill=col)
        f.text(kx + 2.6, ky + mi * 3.2, lab, LAB, DARK, valign="middle")
    f.text(x0 + 0.0, y0 + 2.5, "Allen test slides", LAB, DARK, valign="middle")
    return yt + h + 8.0


def _table_d_numbers(f, x0, y0):
    """Grouping scores: per set and grouping, the four counts and the exact share as a bar."""
    sm = SL.SM
    sc = {(r["set"], r["method"]): r for r in csv.DictReader(open(sm / "grouping_scores.csv", encoding="utf-8"))}
    fin = {(r["set"], r["method"]): r for r in csv.DictReader(open(SL.FINAL / "grouping_scores.csv", encoding="utf-8"))}
    sc.update({(s, "final"): fin[(s, "stray_joins 39a171e")] for s, m in fin if m == "fathomscan_model (item 11)"})
    # FathomScan's pieces and the pipeline's grouping as main finds them now (item 24, 4 Dec 2026, on e35bd90;
    # e0f56e4 changes face decisions only), on the three sets FathomScan was run on
    now = SL.DATA / "24_grouping_e35bd90" / "grouping_scores.csv"
    for r in csv.DictReader(open(now, encoding="utf-8")):
        sc[(r["set"], {"fathomscan_model": "fathomscan_model",
                       "fathomscan_model_stray_joins": "final"}[r["method"]])] = r
    sets = [("real_held_out", "Our slides, held out", 4), ("allen_test_v3", "Allen test", 80),
            ("synth_v8c", "Synthetic validation", 40), ("real_tuning", "Our slides, tuning", 8)]
    meths = [("fathomscan_model", "FathomScan pieces"), ("final", "+ joins"), ("model_pixels", "Model map")]
    xm = x0 + 28.0
    cols = [("exact", "Exact"), ("false_joins", "False joins"), ("missed_joins", "Missed joins"), ("missed", "Missed")]
    xr = [xm + 28.0 + j * 9.5 for j in range(4)]           # right edges of the number columns
    xb, wb = xr[-1] + 3.5, 16.0
    yh = y0 + 4.5
    f.text(x0, yh, "Slides", LAB, GREY, valign="middle")
    f.text(xm, yh, "Grouping", LAB, GREY, valign="middle")
    for (k, lab), x in zip(cols, xr):
        words = lab.split()
        if len(words) == 2:
            f.text(x, yh - 1.25, words[0], LAB, GREY, align="right", valign="middle")
            f.text(x, yh + 1.25, words[1], LAB, GREY, align="right", valign="middle")
        else:
            f.text(x, yh, lab, LAB, GREY, align="right", valign="middle")
    f.text(xb, yh, "Exact (%)", LAB, GREY, valign="middle")
    f.line(x0, yh + 3.0, xb + wb, yh + 3.0, DARK, 0.25)
    pitch, gap = 2.9, 1.5
    y = yh + 5.2
    for si, (st, lab, ns) in enumerate(sets):
        true = sc[(st, "model_pixels")]["true"]
        f.text(x0, y, lab, LAB, DARK, valign="middle")
        f.text(x0, y + pitch, f"{ns} slides, {true} sections", LAB, GREY, valign="middle")
        for mi, (m, mlab) in enumerate(meths):
            yy = y + mi * pitch
            r = sc.get((st, m))
            bold = m == "final"
            f.text(xm, yy, mlab, LAB, DARK, bold=bold, valign="middle")
            if r is None:
                f.text(xr[0], yy, "–", LAB, DARK, align="right", valign="middle")
                continue
            for (k, _), x in zip(cols, xr):
                f.text(x, yy, r[k], LAB, DARK, bold=bold, align="right", valign="middle")
            frac = int(r["exact"]) / int(r["true"])
            f.rect(xb, yy - 0.9, wb, 1.8, fill=LIGHT)
            f.rect(xb, yy - 0.9, wb * frac, 1.8, fill=VERMILLION if bold else "#b8b8b8")   # colour rule 4 Dec: the pipeline vermilion, others grey
        y += 3 * pitch + gap
        if si < len(sets) - 1:
            f.line(x0, y - gap / 2 - pitch / 2, xb + wb, y - gap / 2 - pitch / 2, LIGHT, 0.2)
    yb = y - gap - pitch / 2 + 0.6
    f.line(x0, yb, xb + wb, yb, DARK, 0.25)
    for v in (0, 50, 100):
        X = xb + wb * v / 100
        f.line(X, yb, X, yb + 0.8, DARK, 0.25)
        f.text(X, yb + 1.3, str(v), LAB, DARK, align="center", valign="top")
    return yb + 4.0


def ed15(f):
    f.label(0, 0, "a")
    yb = _arch(f, 1.0) + 1.0
    # b: the model's maps on one of our slides
    f.label(0, yb, "b")
    out = np.load(SL.SM / "schematic_slide" / "slide_model_output.npz")
    img, o = out["image"], out["output"]
    tissue_p = 1 / (1 + np.exp(-o[0].astype(float)))
    heat = 1 / (1 + np.exp(-o[1].astype(float)))
    tissue = tissue_p >= 0.5
    maps = [("Slide overview", (255 * (1 - SL._grey(img))).astype(np.uint8)),
            ("Tissue probability", SL._heat_rgb(tissue_p, 0, 1, (40, 40, 40))),
            ("Section centres", SL._heat_rgb(heat, 0, 0.8, (213, 94, 0))),
            ("Offset to centre (hue, direction)", SL._offset_rgb(o, tissue)),
            ("Sections after voting", SL._labels_rgb(out["sections"], img)),
            ("Truth", SL._labels_rgb(out["truth"], img))]
    gap = 4.0
    mw = (R - L - 2 * gap) / 3
    mh = mw * img.shape[0] / img.shape[1]
    for i, (t, a) in enumerate(maps):
        x = L + (i % 3) * (mw + gap)
        y = yb + 6.5 + (i // 3) * (mh + 4.6)
        if a.ndim == 2:
            a = np.repeat(a[..., None], 3, -1)
        f.image(x, y, mw, mh, a)
        f.rect(x, y, mw, mh, stroke="#c8c8c8", width=0.2)
        f.text(x, y - 1.0, t, LAB, DARK)
    # c: training slides and Allen validation slides
    yc = yb + 6.5 + 2 * (mh + 4.6) - 1.6
    f.label(0, yc, "c")
    ex = [("synthetic_v8_1", "Synthetic"), ("synthetic_v8_2", "Synthetic"), ("synthetic_v8_3", "Synthetic"),
          ("synthetic_v8_4", "Synthetic"), ("allen_val_slide_003", "Allen validation"),
          ("allen_val_slide_017", "Allen validation")]
    ch = 22.0
    for i, (stem, t) in enumerate(ex):
        d = np.load(SL.SM / "training_examples" / f"{stem}.npz")
        rgb = SL._labels_rgb(d["section"], d["image_normalised"])
        x = L + (i % 3) * (mw + gap)
        y = yc + 6.5 + (i // 3) * (ch + 4.6)
        fit_image(f, x, y, mw, ch, rgb, frame="#c8c8c8")
        n = len(np.unique(d["section"][d["section"] >= 0]))
        f.text(x, y - 1.0, f"{t}, {n} sections", LAB, DARK)
    # d: grouping scores; e: the damage benchmark with the slide model
    yd = yc + 6.5 + 2 * (ch + 4.6) - 1.6
    if DROP_D:          # 5 Dec 2026 (Ryoma): the grouping scores left out of the first submission; _bars_d kept
        print("  ed15 content ends at", round(yd, 1), "mm (d dropped)")
        return yd
    f.label(0, yd, "d")
    b1 = _table_d(f, L + 3.0, yd)
    b2 = b1
    print("  ed15 content ends at", round(b1, 1), round(b2, 1), "mm")
    return max(b1, b2)
