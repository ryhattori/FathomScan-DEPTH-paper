"""Draft 9, 5 Nov 2026: the slide model (DEPTH 0.5.0, slide_v8), from the training PC's item 11
(figures/v9/assets/depth_paper_data/11_slide_model): Fig. 5d (one real slide and its sections from the slide model, and the
per-section outcomes on held-out lab slides and Allen test slides; user, 5 Nov: no comparison with FathomScan's old rules) and Extended Data Fig. 15
(architecture, the model's maps on that slide, training slides, evaluation tables). Also the good placements of
Extended Data Fig. 13c,d (item 12)."""
from __future__ import annotations

import colorsys
import csv
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

from figlib import BLUE, DARK, GREY, ORANGE, VERMILLION, GREEN
from schem_v9 import fit_image

DATA = Path(__file__).resolve().parent / "figures" / "v9" / "assets" / "depth_paper_data"
SM = DATA / "11_slide_model"
GOOD = DATA / "13_depth_0_5_0" / "item12"     # DEPTH 0.5.0 alone
PIPE = DATA / "15_pipeline_overlays"            # the full pipeline, drawn over the whole placed atlas
FINAL = DATA / "18_stray_joins_39a171e"        # the grouping as the pipeline leaves it: + atlas.stray_joins, FathomScan 39a171e
OK_COLS = [(120, 165, 214), (128, 196, 160), (176, 150, 210), (96, 182, 196), (150, 178, 120), (140, 140, 205)]
JOIN_C, SPLIT_C, DROP_C = (213, 94, 0), (230, 159, 0), (190, 190, 190)
# colour rule 4 Dec 2026: DEPTH's exact grouping vermilion, the failures greys (blue/orange are DeepSlice/DEPTH-before)
OUTCOMES = [("exact", "#d55e00", "exact"), ("joined", "#3d3d3d", "joined to another"),
            ("split", "#7a7a7a", "split in two"), ("partial", "#b0b0b0", "partly found"), ("missed", "#d6d6d6", "missed")]


def _hex(c):
    return "#%02x%02x%02x" % tuple(int(v) for v in c)


def _grey(img, lo=-0.2, hi=2.0):
    """The normalised overview (glass 0, bright tissue 1) as 0..1, bright tissue dark-on-white for print."""
    return np.clip((np.asarray(img, float) - lo) / (hi - lo), 0, 1)


def classify(found, truth, ignore):
    """Each found section: 'exact', 'joined' (holds >=20% of two true sections), 'split' (its true section lies >=20%
    in another found section too) - the definitions of item 11."""
    ok = (truth >= 0) & ~ignore
    tsize = {t: int(n) for t, n in zip(*np.unique(truth[ok], return_counts=True))}
    share = {}
    for fs in np.unique(found[found >= 0]):
        m = (found == fs) & ok
        ts, n = np.unique(truth[m], return_counts=True)
        share[int(fs)] = {int(t): k / tsize[int(t)] for t, k in zip(ts, n)}
    holders = {}
    for fs, d in share.items():
        for t, fr in d.items():
            if fr >= 0.2:
                holders.setdefault(t, []).append(fs)
    cat = {}
    for fs, d in share.items():
        big = [t for t, fr in d.items() if fr >= 0.2]
        if len(big) >= 2:
            cat[fs] = "joined"
        elif not d:
            cat[fs] = "exact"
        else:
            t = max(d, key=d.get)
            cat[fs] = "split" if len(holders.get(t, [])) >= 2 else "exact"
    return cat


def group_map(found, truth, ignore, image):
    """RGB: each found section in its category's colour (exact sections in turning pale colours), shaded by the tissue
    signal; tissue no section holds, light grey; true sections outlined."""
    cat = classify(found, truth, ignore)
    h, w = found.shape
    col = np.full((h, w, 3), 255.0)
    g = _grey(image)
    tissue = g > 0.12
    col[tissue] = 255 - 70 * g[tissue, None]
    k = 0
    for fs in sorted(cat):
        c = {"joined": JOIN_C, "split": SPLIT_C}.get(cat[fs])
        if c is None:
            c = OK_COLS[k % len(OK_COLS)]
            k += 1
        m = found == fs
        shade = 0.55 + 0.45 * np.clip(g[m], 0, 1)
        col[m] = 255 - (255 - np.array(c, float)) * shade[:, None]
    edge = np.zeros((h, w), bool)
    for t in np.unique(truth[truth >= 0]):
        m = truth == t
        edge |= m & ~ndi.binary_erosion(m, iterations=2)
    col[edge] = (40, 40, 40)
    return col.astype(np.uint8), cat


def _counts(cat):
    return {c: sum(v == c for v in cat.values()) for c in ("exact", "joined", "split")}


def true_counts(found, truth, ignore):
    """Per true section, item 11's rules: exact (one found section holds >=80% of it and is >=80% it); false joins
    (found sections holding >=20% of two true ones); missed joins (true sections >=20% in each of two found ones)."""
    ok = (truth >= 0) & ~ignore
    ts = np.unique(truth[ok])
    exact = split = 0
    for t in ts:
        m = (truth == t) & ok
        fs, n = np.unique(found[m], return_counts=True)
        fr = {int(a): k / m.sum() for a, k in zip(fs, n) if a >= 0}
        if sum(v >= 0.2 for v in fr.values()) >= 2:
            split += 1
        if fr:
            best = max(fr, key=fr.get)
            purity = ((found == best) & m).sum() / max(((found == best) & ok).sum(), 1)
            exact += fr[best] >= 0.8 and purity >= 0.8
    joins = 0
    for a in np.unique(found[found >= 0]):
        m = (found == a) & ok
        tt, n = np.unique(truth[m], return_counts=True)
        joins += sum(k / ((truth == b) & ok).sum() >= 0.2 for b, k in zip(tt, n)) >= 2
    return {"n": len(ts), "exact": int(exact), "joins": int(joins), "split": int(split)}


# ------------------------------------------------------------------------------------------------ Fig. 5d
def fig5d_bars(f, x0, y0, x1=177.0):
    """Fig. 5d since 6 Nov 2026: the outcome of every true section, per set, as the pipeline leaves it - the slide
    and its sections moved to Fig. 4a (DEPTH-slide's schematic). Returns the bottom."""
    rows = list(csv.DictReader(open(FINAL / "grouping_per_section.csv", encoding="utf-8")))
    bx, bw = x0, x1 - x0
    sets = [("real_held_out", "lab slides, held out", "76 sections, 4 slides"),
            ("allen_test_v3", "Allen test slides", "751 sections, 80 slides"),
            ("real_tuning", "lab slides, tuning (trained on)", "153 sections, 8 slides")]
    f.text(bx, y0 + 3.0, "DEPTH-slide: each true section, as the pipeline leaves it", 5.0, DARK, bold=True)
    by = 5.5
    for si, (st, title, sub) in enumerate(sets):
        yy = y0 + 9.5 + si * 11.5
        f.text(bx, yy - 1.0, title, 4.8, DARK)
        f.text(bx + bw, yy - 1.0, sub, 4.4, GREY, align="right")
        sub_rows = [r for r in rows if r["set"] == st and r["method"] == "fathomscan_model_stray_joins"]
        k_n = len(sub_rows)
        yb = yy + 0.8
        xx = bx
        for oc, c, _ in OUTCOMES:
            k = sum(r["outcome"] == oc for r in sub_rows)
            if k:
                ww = bw * k / k_n
                f.rect(xx, yb, ww, by, fill=c)
                if oc == "exact":
                    f.text(xx + 1.0, yb + by / 2, f"{k}/{k_n} exact", 4.6, "#ffffff", bold=True, valign="middle")
                xx += ww
    ly = y0 + 9.5 + 3 * 11.5 - 0.5
    xx = bx
    for oc, c, lab in OUTCOMES:
        wl = 3.0 + f.text_width(lab, 4.3) + 1.6
        if xx + wl > x1 + 1:
            xx, ly = bx, ly + 2.6
        f.rect(xx, ly, 1.8, 1.6, fill=c)
        f.text(xx + 2.4, ly + 0.8, lab, 4.3, DARK, valign="middle")
        xx += wl
    f.text(bx, ly + 4.2, "found pieces grouped by the model, then FathomScan's joins", 4.2, GREY)
    return ly + 5.5


def fig5d(f, x0, y0, mw=70.0):
    g = np.load(SM / "schematic_slide" / "slide_groupings_25um.npz")
    out = np.load(SM / "schematic_slide" / "slide_model_output.npz")
    truth, ign, img = g["truth"], g["ignore"], out["image"]
    mh = mw * truth.shape[0] / truth.shape[1]
    y = y0 + 6
    # top: the slide as the model reads it; bottom: FathomScan's found pieces grouped by the slide model
    f.text(x0, y - 1.2, "the slide (overview)", 5.0, DARK, bold=True)
    gimg = (255 * (1 - 0.85 * _grey(img))).astype(np.uint8)
    f.image(x0, y, mw, mh, np.repeat(gimg[..., None], 3, -1))
    top = y + mh + 6.5
    rgb, cat = group_map(g["fathomscan_model"], truth, ign, img)
    f.image(x0, top, mw, mh, rgb)
    n = true_counts(g["fathomscan_model"], truth, ign)
    f.text(x0, top - 1.2, "sections, DEPTH-slide", 5.0, DARK, bold=True)
    f.text(x0 + mw, top - 1.2, f"{n['exact']}/{n['n']} exact", 4.6, GREY, align="right")
    f.text(x0, y + 2 * mh + 9.0, "one lab slide, 19 sections (split hemispheres, bulbs apart, flaps); colours, the "
                                 "sections found; lines, true sections", 4.2, GREY)
    # outcome of every true section as the pipeline leaves it (user, 5 Nov): the model's grouping, then FathomScan's
    # stray joins (item 17; on the schematic slide the joins change nothing)
    rows = list(csv.DictReader(open(FINAL / "grouping_per_section.csv", encoding="utf-8")))
    bx, bw = x0 + mw + 8, 180 - (x0 + mw + 8) - 3
    sets = [("real_held_out", "lab slides, held out", "76 sections, 4 slides"),
            ("allen_test_v3", "Allen test slides", "751 sections, 80 slides"),
            ("real_tuning", "lab slides, tuning (trained on)", "153 sections, 8 slides")]
    by = 6.0
    for si, (st, title, sub) in enumerate(sets):
        yy = y0 + 9 + si * 12.5
        f.text(bx, yy - 1.0, title, 5.0, DARK, bold=True)
        f.text(bx + bw, yy - 1.0, sub, 4.4, GREY, align="right")
        sub_rows = [r for r in rows if r["set"] == st and r["method"] == "fathomscan_model_stray_joins"]
        k_n = len(sub_rows)
        yb = yy + 0.8
        xx = bx
        for oc, c, _ in OUTCOMES:
            k = sum(r["outcome"] == oc for r in sub_rows)
            if k:
                ww = bw * k / k_n
                f.rect(xx, yb, ww, by, fill=c)
                if oc == "exact":
                    f.text(xx + 1.0, yb + by / 2, f"{k}/{k_n} exact", 4.6, "#ffffff", bold=True, valign="middle")
                xx += ww
    ly = y0 + 9 + 3 * 12.5 - 1.0
    xx = bx
    for oc, c, lab in OUTCOMES:
        wl = 3.0 + f.text_width(lab, 4.3) + 1.6
        if xx + wl > 179:
            xx, ly = bx, ly + 2.6
        f.rect(xx, ly, 1.8, 1.6, fill=c)
        f.text(xx + 2.4, ly + 0.8, lab, 4.3, DARK, valign="middle")
        xx += wl
    f.text(bx, ly + 4.2, "as placed: found pieces grouped by the model, then FathomScan's joins", 4.2, GREY)
    return y + 2 * mh + 11


def fig4a(f, y0):
    """Fig. 4a (6 Nov 2026; user: the main figures should show DEPTH-slide's schematic, before its results in Fig. 5d):
    the slide model's network (as Extended Data Fig. 15a), then its maps on one lab slide, left to right, to the
    sections it groups. Returns the height used."""
    f.text(4, y0 + 1.2, "DEPTH-slide: a slide into its sections", 5.2, DARK, bold=True, valign="middle")
    _arch(f, 3, y0 + 2.5)
    out = np.load(SM / "schematic_slide" / "slide_model_output.npz")
    img, o = out["image"], out["output"]
    tissue = 1 / (1 + np.exp(-o[0].astype(float))) >= 0.5
    heat = 1 / (1 + np.exp(-o[1].astype(float)))
    maps = [("the slide's overview", np.repeat((255 * (1 - _grey(img))).astype(np.uint8)[..., None], 3, -1)),
            ("section centres (heatmap)", _heat_rgb(heat, 0, 0.8, (213, 94, 0))),
            ("offset to the centre (direction as hue)", _offset_rgb(o, tissue)),
            ("sections, after voting", _labels_rgb(out["sections"], img))]
    mw, gap = 40.5, 4.6
    mh = mw * img.shape[0] / img.shape[1]
    y = y0 + 33.5
    for i, (t, a) in enumerate(maps):
        x = 2 + i * (mw + gap)
        f.image(x, y, mw, mh, a)
        f.rect(x, y, mw, mh, stroke="#c8c8c8", width=0.15)
        f.text(x, y - 0.9, t, 4.5, DARK)
        if i:
            f.arrow(x - gap + 0.6, y + mh / 2, x - 0.6, y + mh / 2, GREY, 0.3)
    f.text(2, y + mh + 2.6, "one lab slide (a tuning slide), 19 sections: split hemispheres, olfactory bulbs apart, "
                            "flaps; DEPTH-slide groups all 19 exactly (its results on held-out slides, Fig. 5d)",
           4.3, GREY)
    return y + mh + 4.5 - y0


# ------------------------------------------------------------------------------------------ Extended Data Fig. 15
def _arch(f, x0, y0):
    """The slide model's network and how its maps become sections (item 11 README; the draft SVG redrawn)."""
    f.box(x0, y0 + 6, 20, 14, "slide overview", "1 channel, 25 µm/px", size=5.0)
    xs = x0 + 25
    chans = [("stem", 32), ("1/2", 64), ("1/4", 128), ("1/8", 192), ("1/16", 256), ("1/32", 256)]
    for i, (s, c) in enumerate(chans):
        hh = 16 - i * 1.8
        f.rect(xs + i * 6.2, y0 + 13 - hh / 2, 4.6, hh, fill="#cfe2f3", stroke="#7d9bbd", width=0.2)
        f.text(xs + i * 6.2 + 2.3, y0 + 23.2, s, 3.9, GREY, align="center")
        f.text(xs + i * 6.2 + 2.3, y0 + 25.4, str(c), 3.9, GREY, align="center")
    f.text(xs + 15.5, y0 + 2.5, "residual encoder", 4.6, DARK, align="center")
    xc = xs + 6 * 6.2 + 1
    f.rect(xc, y0 + 9, 7, 8, fill="#f4e3c3", stroke="#b98d3c", width=0.2)
    f.text(xc + 3.5, y0 + 2.5, "context", 4.6, DARK, align="center")
    f.text(xc + 3.5, y0 + 20.6, "dilated", 3.9, GREY, align="center")
    f.text(xc + 3.5, y0 + 22.8, "2, 4", 3.9, GREY, align="center")
    xd = xc + 10
    for i in range(5):
        hh = 6 + i * 2.2
        f.rect(xd + i * 5.0, y0 + 13 - hh / 2, 3.6, hh, fill="#d9ead3", stroke="#7fa874", width=0.2)
    f.text(xd + 11, y0 + 2.5, "decoder to 1/2, skips", 4.6, DARK, align="center")
    f.text(xd + 11, y0 + 25.4, "12.8 M parameters, from scratch", 3.9, GREY, align="center")
    xh = xd + 27
    heads = ["tissue", "centre heatmap", "offset to centre (rows)", "offset to centre (columns)"]
    for i, s in enumerate(heads):
        f.rect(xh, y0 + 4.5 + i * 4.6, 25, 3.6, fill="#f4f6f9", stroke="#9aa5b4", width=0.2)
        f.text(xh + 12.5, y0 + 6.3 + i * 4.6, s, 4.2, DARK, align="center", valign="middle")
    f.arrow(x0 + 20.5, y0 + 13, xs - 0.6, y0 + 13, GREY, 0.3)
    f.arrow(xh - 3.6, y0 + 13, xh - 0.4, y0 + 13, GREY, 0.3)
    xi = xh + 30
    f.arrow(xh + 25.5, y0 + 13, xi - 0.5, y0 + 13, GREY, 0.3)
    f.lines(xi, y0 + 5, ["to sections (centre voting):", "1  centres: heatmap peaks",
                         "2  each tissue pixel to the centre", "    its offset points at",
                         "3  each connected piece to the", "    section most of it voted for",
                         "4  a section inside another joins it", "5  under 0.375 mm², debris"], 4.3, DARK)


def _offset_rgb(out, tissue):
    dy, dx = out[2].astype(float), out[3].astype(float)
    ang = (np.arctan2(dy, dx) + np.pi) / (2 * np.pi)
    mag = np.clip(np.hypot(dy, dx) / 2.0, 0, 1)
    h, w = dy.shape
    rgb = np.full((h, w, 3), 255, np.uint8)
    hs = np.stack([ang, 0.15 + 0.85 * mag], -1)[tissue]
    rgb[tissue] = np.array([colorsys.hsv_to_rgb(a, s, 0.92) for a, s in hs[::1]]) * 255
    return rgb


def _labels_rgb(lab, image=None):
    h, w = lab.shape
    rgb = np.full((h, w, 3), 255.0)
    if image is not None:
        g = _grey(image)
        t = g > 0.12
        rgb[t] = 255 - 70 * g[t, None]
    for i, t in enumerate(np.unique(lab[lab >= 0])):
        m = lab == t
        c = np.array(OK_COLS[i % len(OK_COLS)], float)
        if image is not None:
            shade = 0.55 + 0.45 * _grey(image)[m]
            rgb[m] = 255 - (255 - c) * shade[:, None]
        else:
            rgb[m] = c
    return rgb.astype(np.uint8)


def _heat_rgb(v, lo, hi, color=(20, 60, 140)):
    t = np.clip((v - lo) / (hi - lo), 0, 1)[..., None]
    return (255 - t * (255 - np.array(color, float))).astype(np.uint8)


def ed15(f):
    f.label(0, 0, "a")
    _arch(f, 3, 1)
    # b: the model's maps on the lab slide
    yb = 31
    f.label(0, yb, "b")
    out = np.load(SM / "schematic_slide" / "slide_model_output.npz")
    img, o = out["image"], out["output"]
    tissue_p = 1 / (1 + np.exp(-o[0].astype(float)))
    heat = 1 / (1 + np.exp(-o[1].astype(float)))
    tissue = tissue_p >= 0.5
    maps = [("input: the overview at 25 µm/px", (255 * (1 - _grey(img))).astype(np.uint8)),
            ("tissue (probability)", _heat_rgb(tissue_p, 0, 1, (40, 40, 40))),
            ("section centres (heatmap)", _heat_rgb(heat, 0, 0.8, (213, 94, 0))),
            ("offset to the centre (direction as hue)", _offset_rgb(o, tissue)),
            ("sections, after voting", _labels_rgb(out["sections"], img)),
            ("truth", _labels_rgb(out["truth"], img))]
    mw = 57.0
    mh = mw * img.shape[0] / img.shape[1]
    for i, (t, a) in enumerate(maps):
        x = 2 + (i % 3) * (mw + 3)
        y = yb + 5 + (i // 3) * (mh + 5.5)
        if a.ndim == 2:
            a = np.repeat(a[..., None], 3, -1)
        f.image(x, y, mw, mh, a)
        f.rect(x, y, mw, mh, stroke="#c8c8c8", width=0.15)
        f.text(x, y - 0.9, t, 4.5, DARK)
    f.text(2, yb + 5 + 2 * (mh + 5.5) - 2.3, "a lab slide (a tuning slide), 19 sections; "
                                             "DEPTH-slide groups all 19 exactly", 4.3, GREY)
    # c: training slides and Allen validation slides
    yc = yb + 5 + 2 * (mh + 5.5) + 2
    f.label(0, yc, "c")
    ex = [("synthetic_v8_1", "synthetic (training)"), ("synthetic_v8_2", "synthetic (training)"),
          ("synthetic_v8_3", "synthetic (training)"), ("synthetic_v8_4", "synthetic (training)"),
          ("allen_val_slide_003", "Allen validation (not trained on)"),
          ("allen_val_slide_017", "Allen validation (not trained on)")]
    cw, ch = 57.0, 27.0
    for i, (stem, t) in enumerate(ex):
        d = np.load(SM / "training_examples" / f"{stem}.npz")
        rgb = _labels_rgb(d["section"], d["image_normalised"])
        x = 2 + (i % 3) * (cw + 3)
        y = yc + 5 + (i // 3) * (ch + 5)
        X, Y, W, H = fit_image(f, x, y, cw, ch, rgb, frame="#c8c8c8")
        n = len(np.unique(d["section"][d["section"] >= 0]))
        f.text(x, y - 0.9, f"{t}, {n} sections", 4.5, DARK)
    # d: grouping scores; e: the damage benchmark with the slide model
    yd = yc + 5 + 2 * (ch + 5) + 1
    f.label(0, yd, "d")
    sc = {(r["set"], r["method"]): r for r in csv.DictReader(open(SM / "grouping_scores.csv", encoding="utf-8"))}
    sets = [("real_held_out", "lab, held out (4 slides)"), ("allen_test_v3", "Allen test (80 slides)"),
            ("synth_v8c", "synthetic validation (40)"), ("real_tuning", "lab, tuning (8; trained on)")]
    fin = {(r["set"], r["method"]): r for r in csv.DictReader(open(FINAL / "grouping_scores.csv", encoding="utf-8"))}
    sc.update({(s, "final"): fin[(s, "stray_joins 39a171e")] for s, m in fin if m == "fathomscan_model (item 11)"})
    meths = [("fathomscan_model", "FathomScan's pieces"), ("final", "+ its joins"), ("model_pixels", "model's own map")]
    cx = [3, 44, 68, 92]
    y = yd + 5
    f.text(cx[0], y, "set (true sections)", 4.4, GREY)
    for j, (_, lab) in enumerate(meths):
        f.text(cx[j + 1], y, lab, 4.4, GREY)
    f.text(3, y + 2.2, "exact / joins / splits / missed", 4.0, GREY)
    for i, (st, lab) in enumerate(sets):
        yy = y + 5.6 + i * 3.6
        f.text(cx[0], yy, f"{lab}, {sc[(st, 'model_pixels')]['true']}", 4.4, DARK)
        for j, (m, _) in enumerate(meths):
            r = sc.get((st, m))
            s = "–" if r is None else f"{r['exact']} / {r['false_joins']} / {r['missed_joins']} / {r['missed']}"
            f.text(cx[j + 1], yy, s, 4.4, DARK, bold=(m == "final"))
    f.lines(3, y + 5.6 + 4 * 3.6 + 0.6,
            ["FathomScan's pieces: its found pieces grouped by the model; + its joins: then its joins of small sections read off",
             "the series, the pipeline's outcome. Allen: the finder misses 61 of 83 near-invisible sections. Synthetic: it merges",
             "neighbours laid 25-50 µm apart before grouping."],
            4.0, GREY)
    return y + 5.6 + 4 * 3.6 + 0.6 + 3 * 4.0


# ------------------------------------------------------------------------------------ Extended Data Fig. 13c,d
def good_rows():
    rows = list(csv.DictReader(open(GOOD / "good_examples.csv", encoding="utf-8")))
    pipe = {r["section_id"]: r for r in csv.DictReader(open(PIPE / "good_examples_pipeline.csv", encoding="utf-8"))}
    for r in rows:
        r["pipe"] = pipe[r["section_id"]]
        r["stem"] = next(p.name[:-len("_outlines.npz")] for p in GOOD.glob(f"good{int(r['rank']):02d}_*_outlines.npz")
                         if "_pipeline_" not in p.name)
    return rows


MAIN27 = DATA / "27_testset_on_main"            # the test set placed with FathomScan main (e0f56e4)
DS_RUN1 = DATA / "28_ed4c_deepslice_run1"   # DeepSlice predict(ensemble) + propagate_angles(), as in the Methods
MAIN27_RGB = {"main": (213, 94, 0), "deepslice": (0, 114, 178),   # DEPTH vermilion, DeepSlice blue (colour rule)
              "experts": (0, 158, 115)}                             # experts' mean green (black reads as tissue edge)
MAIN27_EXP_RGB = (190, 0, 150)   # experts' mean in ED 9 d/e: magenta (user 5 Dec: black reads as the tissue's own edge)
DEPTH_RGB, PIPE_RGB, EXP_RGB = (230, 159, 0), (213, 94, 0), (25, 25, 25)   # colour rule 4 Dec 2026: DEPTH alone orange, the pipeline (final) vermilion, experts black


def overlay(stem, which="depth", target=900):
    """The released image (grey) with the experts' mean in green and DEPTH (red) or the full pipeline (blue), cropped
    to the brains, at about `target` px wide, lines kept about 2 px."""
    im = Image.open(next(GOOD.glob(f"{stem}_image.*"))).convert("L")
    d = np.load(GOOD / f"{stem}_outlines.npz")
    alone = which in ("main", "deepslice", "experts")
    if alone:     # item 27 (5 Dec 2026): DEPTH = FathomScan main e0f56e4, DeepSlice, the experts' mean - one set of lines
        # per panel (user: two colours on one section were hard to tell apart), all three cropped alike
        pm = np.load(MAIN27 / f"{stem}_pipeline_outlines.npz")
        pd_ = np.load(DS_RUN1 / f"{stem}_deepslice_outlines.npz")   # DeepSlice run 1 (item 28)
        mine = {"main": pm["pipeline_boundary"], "deepslice": pd_["deepslice_boundary"],
                "experts": d["experts_boundary"]}[which]
        brain = pm["pipeline_brain"] | pd_["deepslice_brain"] | d["experts_brain"]
        col = MAIN27_RGB[which]
    elif which == "pipeline":
        p = np.load(PIPE / f"{stem}_pipeline_outlines.npz")
        mine, brain = p["pipeline_boundary"], p["pipeline_brain"] | d["experts_brain"]
        col = PIPE_RGB
    else:
        mine, brain = d["depth_boundary"], d["depth_brain"] | d["experts_brain"]
        col = DEPTH_RGB
    exp = d["experts_boundary"]
    if alone:
        exp = (pm["pipeline_boundary"] | pd_["deepslice_boundary"] | exp)   # for the crop only
    rr, cc = np.nonzero(brain | mine | exp)
    pad = 12
    r0, r1 = max(rr.min() - pad, 0), min(rr.max() + pad + 1, brain.shape[0])
    c0, c1 = max(cc.min() - pad, 0), min(cc.max() + pad + 1, brain.shape[1])
    g = np.asarray(im, float)[r0:r1, c0:c1]
    s = target / (c1 - c0)
    size = (target, max(1, int(round((r1 - r0) * s))))

    def shrink(m):
        m = np.asarray(Image.fromarray((m[r0:r1, c0:c1] * 255).astype(np.uint8)).resize(size, Image.BOX)) > 20
        return ndi.binary_dilation(m, iterations=1)

    g = np.asarray(Image.fromarray(g.astype(np.uint8)).resize(size, Image.LANCZOS), float)
    lo, hi = np.percentile(g, [1, 99.7])
    g = np.clip((g - lo) / max(hi - lo, 1) * 255, 0, 255)
    rgb = np.repeat(g[..., None], 3, -1)
    rgb = 255 - 0.55 * (255 - rgb)                      # lighten so the lines carry
    e, m = shrink(exp), shrink(mine)
    rgb[m] = col                                         # the method's boundaries, then the experts' over them:
    if not alone:
        rgb[e] = EXP_RGB                                     # where both agree, black; where the method differs, colour
    return rgb.astype(np.uint8)


def short_name(r):
    sec = r["section_id"]
    num = int(r["section_number"])
    return f"{r['series_id']} s{num}"


def ed13cd(f, yc):
    """d: DEPTH alone on the ten good sections; e: the same ten after the full pipeline, at the same size (user, 5 Nov:
    the small tiles could not show the differences, and green and blue were hard to tell apart)."""
    rows = good_rows()
    cw, ch = 34.4, 26.0

    def grid(y0, which, sub=None):
        gap = 5.0 if sub is None else 7.3
        for i, r in enumerate(rows):
            x = 2 + (i % 5) * (cw + 1.5)
            y = y0 + 4 + (i // 5) * (ch + gap)
            fit_image(f, x, y, cw, ch, overlay(r["stem"], which))
            kind = ("typical" if r["selection"] == "typical" else "best, " + {2: "2nd", 5: "5th", 9: "9th"}.get(
                round(float(r["percentile_rank"])), "") + " percentile")
            f.text(x, y + ch + 2.0, f"{short_name(r)} · {kind}", 4.3, DARK, bold=True)
            if sub is not None:
                f.text(x, y + ch + 4.3, sub(r), 4.1, GREY)
        return y0 + 4 + 2 * (ch + gap) - 1.0

    def legend(y, c, lab):
        f.rect(2, y, 2.2, 1.6, fill="#%02x%02x%02x" % c)
        f.text(4.8, y + 0.8, lab, 4.4, DARK, valign="middle")
        x = 6.0 + f.text_width(lab, 4.4) + 4
        f.rect(x, y, 2.2, 1.6, fill="#%02x%02x%02x" % EXP_RGB)
        f.text(x + 2.8, y + 0.8, "experts' mean (black over the colour where they agree)", 4.4, DARK, valign="middle")

    f.label(0, yc, "d")
    yl = grid(yc, "depth", lambda r: f"DEPTH {float(r['err_depth_0_5_0']):.0f} µm; experts apart "
                                     f"{float(r['err_expert1_vs_expert2']):.0f} µm")
    legend(yl, DEPTH_RGB, "DEPTH alone")
    yd = yl + 4.5
    f.label(0, yd, "e")
    # e: no error line (user, 5 Nov: the pipeline's outline warp is scored against experts who did not warp)
    yl = grid(yd, "pipeline")
    legend(yl, PIPE_RGB, "full pipeline, with the outline fit")
    return yl + 3.5
