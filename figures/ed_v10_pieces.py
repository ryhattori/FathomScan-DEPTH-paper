"""Draft 10 (13 Nov 2026): Extended Data Figs. 10, 12, 13 and 14 (draft-9 numbers) redrawn in Nature Methods style:
5-7 pt text, no sentences inside the figure, one grid. Same data, numbers and panels as figs_v9_ed.ed10/ed12/ed13/ed14
(and figs_v9_slide.ed13cd, figs_v9_oct29.ed14b/c), which stay as they were."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

import figs_v9_boxes as B
import figs_v9_ed as E
from figlib import BLUE, DARK, GREY, ORANGE, VERMILLION, YELLOW
D_DROP = set()        # routes left out of the focus-tick row (draft 12 ED 6 drops the one-height Launcher run)
from schem_v9 import TURBO, cmap_img, fit_image

T, L, S5 = 7.0, 6.0, 5.0                 # in-panel titles, labels, smallest text (pt)
XL, XR = 0.0, 178.0
NONUM = True     # draft 12 (5 Dec 2026): no printed counts / percentages / r in ED 7b
DATA = E.DATA
DEPTH_C, DS_C, EXP_C = E.DEPTH_C, E.DS_C, E.EXP_C

H10, H12, H13, H14 = 49.0, 207.0, 174.0, 88.0


def _key(f, x, y, color, label, size=L):
    """A colour square and its label; returns the x after it."""
    f.rect(x, y - 0.9, 1.8, 1.8, fill=color)
    f.text(x + 2.6, y, label, size, DARK, valign="middle")
    return x + 2.6 + f.text_width(label, size)


def _ap_bar(f, x, y, w, h=1.4):
    n = 64
    for i in range(n):
        t = i / (n - 1)
        rgb = cmap_img(np.array([[E.AP_LO + t * (E.AP_HI - E.AP_LO)]]), np.array([[True]]), E.AP_LO, E.AP_HI,
                       TURBO)[0, 0]
        f.rect(x + i * w / n, y, w / n + 0.02, h, fill="#%02x%02x%02x" % tuple(int(c) for c in rgb))
    f.text(x, y + h + 0.8, "0", L, DARK, align="center", valign="top")
    f.text(x + w, y + h + 0.8, "13.2", L, DARK, align="center", valign="top")
    f.text(x + w / 2, y + h + 0.8, "Atlas AP (mm)", L, DARK, align="center", valign="top")


# ------------------------------------------------------------------------------------------ old Extended Data Fig. 10
def ed10(f):
    import figs_v7 as v7
    A = v7.A
    ASSETS = Path(__file__).resolve().parent / "figures" / "assets"
    names = {"spot detector": "Spot detector", "Cellpose, tuned": "Cellpose, tuned",
             "Cellpose, defaults": "Cellpose, defaults"}
    dets = [(json.loads((A / n).read_text()), names[lab], col) for n, lab, col in E.CELLS_DETS]
    ce = np.load(ASSETS / "cells_examples.npz")
    cej = json.loads((ASSETS / "cells_examples.json").read_text())
    h2h = v7.load("headtohead_summary.json")["tools"]

    # a
    f.label(XL, 0, "a")
    lo, hi = cej["range"]
    cw, gap, x0, y0 = 18.6, 0.8, 7.0, 7.0
    for r, (key, lab, col) in enumerate((("cent", "Cellpose", DARK), ("spot", "Spot detector", GREY))):
        y = y0 + r * (cw + gap)
        f.text(x0 - 1.4, y + cw / 2, lab, L, col, bold=True, rotate=-90, align="center")
        for i, pl in enumerate(cej["planes"]):
            x = x0 + i * (cw + gap)
            t = pl["target_um"]
            full_ = ce[f"img|{t}"]
            S0, SN = (full_.shape[0] - 64) // 2, 64
            im = np.clip((full_[S0:S0 + SN, S0:S0 + SN] - lo) / (hi - lo), 0, 1)
            f.image(x, y, cw, cw, (np.repeat(im[..., None], 3, -1) * 255).astype(np.uint8))
            k = cw / SN
            for cy, cx in ce[f"{key}|{t}"]:
                if S0 <= cy < S0 + SN and S0 <= cx < S0 + SN:
                    f.circle(x + (cx - S0 + 0.5) * k, y + (cy - S0 + 0.5) * k, 0.5, stroke=YELLOW, width=0.16)
            if r == 0:
                f.text(x + cw / 2, y - 1.3, "In focus" if abs(pl["offset_um"]) < 3 else f"{pl['offset_um']:+.0f} µm",
                       L, DARK, align="center")
    bar = 25 / (64 * 1.69) * cw
    f.rect(x0 + cw - 1.0 - bar, y0 + 2 * cw + gap - 1.6, bar, 0.6, fill="#ffffff")
    f.text(x0 + cw - 1.0 - bar / 2, y0 + 2 * cw + gap - 2.4, "25 µm", L, "#ffffff", bold=True, align="center")

    # b
    xb = 90.0
    f.label(xb, 0, "b")
    ax = f.axes(xb + 13, 12.5, 50, 28, (0, 60), (0, 1.05), xticks=[0, 10, 20, 30, 40, 50, 60], yticks=[0, 0.5, 1],
                xlabel="Distance from focus (µm)", ylabel="Fraction of in-focus nuclei", size=L)
    for d, lab, col in dets:
        cv = [c for c in d["curve"] if c["abs_offset_um"] <= 51]
        xs = [c["abs_offset_um"] for c in cv]
        ax.plot(xs, [c["recall_median"] for c in cv], col, 0.6)
        ax.plot(xs, E._count_curve(d, xs), col, 0.45, dash=(3, 2))
    # each route's median focus error: a tick on the top edge, its name above (two rows, so that none overlap)
    for tool, lab, row, al in (("FathomScan", "FathomScan", 0, "left"),
                               ("Zaber Launcher, no AF", "Launcher, 1 height", 1, "center"),
                               ("Zaber Launcher + AF", "Launcher + AF", 0, "center"),
                               ("Micro-Manager + AF", "Micro-Manager + AF", 0, "center")):
        if tool in D_DROP:
            continue
        xm = ax.X(h2h[tool]["median_abs_um"])
        yt = ax.y - 1.8 - row * 2.9
        f.line(xm, ax.y + 1.8, xm, yt + 0.9, DARK, 0.35)
        f.text(xm - (0.6 if al == "left" else 0), yt, lab, L, DARK, align=al)
    lx = ax.x + ax.w + 4.5
    for i, (d, lab, col) in enumerate(dets):
        _key(f, lx, ax.y + 2.0 + i * 3.2, col, lab)
    yk = ax.y + 2.0 + 3 * 3.2 + 2.0
    f.line(lx, yk, lx + 4, yk, DARK, 0.6)
    f.text(lx + 5.2, yk, "Found again", L, DARK, valign="middle")
    f.line(lx, yk + 3.2, lx + 4, yk + 3.2, DARK, 0.45, dash=(3, 2))
    f.text(lx + 5.2, yk + 3.2, "Number found", L, DARK, valign="middle")


# ------------------------------------------------------------------------------------------ old Extended Data Fig. 12
SHOWN = {k: v[0].upper() + v[1:] for k, v in E.SHOWN.items()}


def ed12(f):
    f.label(XL, 0, "a")
    tiles = E._tiles()
    gap, pgap = 0.6, 2.4
    tw = (XR - 2.0 - 3 * pgap - 4 * gap) / 8
    pitch = tw + 4.2
    for n, t in enumerate(tiles):
        x, y = 2 + (n % 4) * (2 * tw + gap + pgap), 5 + (n // 4) * pitch
        f.image(x, y, tw, tw, E.grey_png(DATA / "04" / f"{t['tile']}_image.png"))
        lab, _mask = E.ap_map(DATA / "04" / f"{t['tile']}_coords.npz")
        f.image(x + tw + gap, y, tw, tw, lab)
        f.rect(x + tw + gap, y, tw, tw, stroke="#c9ced6", width=0.2)
        tag = SHOWN.get(t["shown_for"], t["shown_for"].replace("_", " ").capitalize())
        f.text(x + tw + gap / 2, y + tw + 0.7, f"{tag} · AP {float(t['plane_ap_um']) / 1000:.1f} mm", L, DARK,
               align="center", valign="top")
    yb = 5 + 6 * pitch + 1.0
    # b: 2 x 2 pairs, rendered beside damaged; the AP colour scale of a's labels below
    f.label(XL, yb, "b")
    rend = list(csv.DictReader(open(DATA / "04" / "render_only" / "tiles.csv", encoding="utf-8")))
    sw, g2 = 17.0, 0.6
    for n, t in enumerate(rend):
        x = 2 + (n % 2) * (2 * sw + g2 + pgap)
        y = yb + 7 + (n // 2) * (sw + 1.2)
        f.image(x, y, sw, sw, E.grey_png(DATA / "04" / "render_only" / f"{t['tile']}_image.png"))
        f.image(x + sw + g2, y, sw, sw, E.grey_png(DATA / "04" / f"{t['tile']}_image.png"))
        if n < 2:
            f.text(x + sw / 2, y - 1.2, "Rendered", L, DARK, align="center")
            f.text(x + sw * 1.5 + g2, y - 1.2, "Damaged", L, DARK, align="center")
    wb = 4 * sw + 2 * g2 + pgap
    _ap_bar(f, 2 + (wb - 40) / 2, yb + 7 + 2 * sw + 1.2 + 2.6, 40)
    # c
    xc = 84.0
    f.label(xc, yb, "c")
    rows = list(csv.DictReader(open(DATA / "08" / "validation_curve.csv", encoding="utf-8")))
    st = [int(r["step"]) for r in rows]
    ax = f.axes(xc + 14, yb + 9, 62, 30, (0, 62000), (80, 300), xticks=(0, 20000, 40000, 60000),
                xticklabels=["0", "20", "40", "60"], yticks=(100, 150, 200, 250, 300),
                xlabel="Training step (×1,000)", ylabel="Validation error (µm)", size=L, grid=True)
    ax.vband(20000, 60000, GREY, 0.12)
    for key, col, name in (("synth_val_plane_med", DEPTH_C, "Synthetic"), ("allen_val_plane_med", GREY, "Allen")):
        v = [float(r[key]) for r in rows]
        ax.plot(st, v, col, 0.5)
        ax.scatter(st, v, col, 0.45, 1.0)
        f.text(ax.X(st[-1]) + 2.6, ax.Y(v[-1]), name, L, col, valign="middle")
    for r in rows:
        if r["in_average"] == "True":
            X = ax.X(int(r["step"]))
            f.polygon([(X - 0.75, ax.y + 0.5), (X + 0.75, ax.y + 0.5), (X, ax.y + 1.8)], fill=DARK)
    f.text(ax.X(40000), ax.y - 1.2, "Averaged checkpoints", L, DARK, align="center")


# ------------------------------------------------------------------------------------------ old Extended Data Fig. 13
def _examples(f, y0, which, sub=None):
    """The ten representative sections, 5 x 2 (figs_v9_slide.ed13cd's grid); returns the y below it."""
    import figs_v9_slide as S
    rows = S.good_rows()
    gapx = 1.5
    cw, ch = (XR - 2.0 - 4 * gapx) / 5, 25.5
    pitch = ch + (6.4 if sub else 1.5)
    for i, r in enumerate(rows):
        x = 2 + (i % 5) * (cw + gapx)
        y = y0 + (i // 5) * pitch
        fit_image(f, x, y, cw, ch, S.overlay(r["stem"], which))
        if sub:
            kind = ("typical" if r["selection"] == "typical" else {2: "2nd", 5: "5th", 9: "9th"}.get(
                round(float(r["percentile_rank"])), "") + " percentile")
            f.text(x + cw / 2, y + ch + 0.5, f"{S.short_name(r)}, {kind}", L, DARK, align="center", valign="top")
            f.text(x + cw / 2, y + ch + 3.1, sub(r), L, GREY, align="center", valign="top")
    return y0 + 2 * pitch


MAIN27 = True    # 5 Dec 2026 (item 27): ED 9 = DEPTH (FathomScan main e0f56e4) against DeepSlice and the experts


def _wilcoxon_holm(pairs):
    """Two-sided paired Wilcoxon signed-rank per pair of arrays, Holm-corrected over the pairs."""
    from scipy.stats import wilcoxon
    p = np.array([wilcoxon(a, b).pvalue for a, b in pairs])
    order = np.argsort(p)
    adj = np.empty_like(p)
    run = 0.0
    for k, i in enumerate(order):
        run = max(run, min(1.0, p[i] * (len(p) - k)))
        adj[i] = run
    return adj


def ed13_main(f):
    """ED 9 from item 27: a, per series, DEPTH (main) and DeepSlice against the experts' mean, beside the experts'
    disagreement, brackets DEPTH vs DeepSlice (paired Wilcoxon, Holm over series); b, DEPTH's error against its
    in-plane error; c, pixel size against the experts'; d, DEPTH on the ten examples; e, DeepSlice on the same ten."""
    import figs_v9_slide as S
    from stats_marks import bracket, stars
    rows = list(csv.DictReader(open(S.MAIN27 / "testset_per_section.csv", encoding="utf-8")))
    fl = lambda r, k: float(r[k]) if r[k] not in ("", "nan", "NaN") else np.nan   # noqa: E731
    DS_RUN1 = {(r["series_id"], r["section_id"]): fl(r, "err_ds_ensemble_ai")
               for r in csv.DictReader(open(S.DATA / "per_section_errors_v050.csv", encoding="utf-8"))}
    top, h = 11.0, 29.0
    # a
    f.label(XL, 0, "a")
    series = sorted({r["series_id"] for r in rows})
    ax = B.log_axes(f, 14, top, 100, h, len(series), (20, 12000), ylabel="Error (µm)", size=L)
    pairs, tops = [], []
    for i, s in enumerate(series, 1):
        sub = [r for r in rows if r["series_id"] == s]
        dm = np.array([fl(r, "err_main") for r in sub])
        # DeepSlice as published and as the Methods give it: predict(ensemble) + propagate_angles() (err_ds_ensemble_ai)
        ds = np.array([DS_RUN1[(r["series_id"], r["section_id"])] for r in sub])
        ok = np.isfinite(dm) & np.isfinite(ds)
        pairs.append((dm[ok], ds[ok]))
        t1 = B.box(ax, i - 0.2, dm[np.isfinite(dm)], DEPTH_C, 2.6, seed=i, front=True)   # experts' boxes dropped (user)
        t2 = B.box(ax, i + 0.2, ds[np.isfinite(ds)], DS_C, 2.6, seed=10 + i, front=True)
        tops.append(min(t1, t2))
        f.text(ax.X(i), ax.y + ax.h + 1.2, s, L, DARK, align="center", valign="top")
    for i, p_ in enumerate(_wilcoxon_holm(pairs), 1):
        bracket(f, ax.X(i - 0.2), ax.X(i + 0.2), tops[i - 1] - 0.4, stars(p_))
    x = _key(f, 14, 3.0, DEPTH_C, "DEPTH vs experts' mean")
    _key(f, x + 4, 3.0, DS_C, "DeepSlice vs experts' mean")
    # b
    xb = 128.0
    f.label(xb, 0, "b")
    ax = f.axes(xb + 14, top, h, h, (20, 3000), (20, 3000), xlog=True, ylog=True, xticks=(100, 1000),
                xticklabels=["100", "1,000"], yticks=(100, 1000), yticklabels=["100", "1,000"],
                xlabel="Error (µm)", ylabel="In-plane error (µm)", size=L, grid=True)
    a = np.array([fl(r, "err_main") for r in rows])
    b = np.array([fl(r, "err_main_inplane_only") for r in rows])
    ok = np.isfinite(a) & np.isfinite(b)
    ax.plot([20, 3000], [20, 3000], GREY, 0.3, (3, 2))
    ax.scatter(a[ok], b[ok], DEPTH_C, 0.3, 0.55)

    # c, d: one set of lines per panel (user, 5 Dec): DeepSlice, DEPTH (experts' gallery and the pixel-size panel dropped)
    y = 50.0
    for letter, which, name in (("c", "deepslice", "DeepSlice"), ("d", "main", "DEPTH")):
        f.label(XL, y, letter)
        _key(f, 8, y + 1.6, "#%02x%02x%02x" % S.MAIN27_RGB[which], name)
        y = _examples(f, y + 5, which) + 0.5
    return y


def ed13(f):
    if MAIN27:
        return ed13_main(f)
    import figs_v9_slide as S
    rows = E._gt_rows()
    top, h = 8.0, 29.0
    # a
    f.label(XL, 0, "a")
    series = sorted({r["series_id"] for r in rows})
    ax = B.log_axes(f, 14, top, 64, h, len(series), (20, 12000), ylabel="Error (µm)", size=L)
    for i, s in enumerate(series, 1):
        sub = [r for r in rows if r["series_id"] == s]
        B.box(ax, i - 0.2, [float(r["err_depth_0_5_0"]) for r in sub], DEPTH_C, 3.0, seed=i)
        B.box(ax, i + 0.2, [float(r["err_expert1_vs_expert2"]) for r in sub], EXP_C, 3.0, seed=20 + i)
        f.text(ax.X(i), ax.y + ax.h + 1.2, s, L, DARK, align="center", valign="top")
    x = _key(f, 14, 3.0, DEPTH_C, "DEPTH vs experts' mean")
    _key(f, x + 4, 3.0, EXP_C, "Expert 1 vs expert 2")
    # b
    xb = 85.0
    f.label(xb, 0, "b")
    ax = f.axes(xb + 14, top, h, h, (20, 3000), (20, 3000), xlog=True, ylog=True, xticks=(100, 1000),
                xticklabels=["100", "1,000"], yticks=(100, 1000), yticklabels=["100", "1,000"],
                xlabel="Error (µm)", ylabel="In-plane error (µm)", size=L, grid=True)
    a = np.array([float(r["err_depth_0_5_0"]) for r in rows])
    b = np.array([float(r["err_depth_inplane_only"]) for r in rows])
    ax.plot([20, 3000], [20, 3000], GREY, 0.3, (3, 2))
    ax.scatter(a, b, DEPTH_C, 0.3, 0.55)
    if not NONUM:
        f.text(ax.x + 1.2, ax.y + 0.4, f"{np.median(a):.0f} → {np.median(b):.0f} µm", L, DARK, valign="top")
    # c
    xc = 134.0
    f.label(xc, 0, "c")
    ax = f.axes(xc + 13, top, h, h, (1, 12), (1, 12), xlog=True, ylog=True, xticks=(1, 3, 10),
                xticklabels=["1", "3", "10"], yticks=(1, 3, 10), yticklabels=["1", "3", "10"],
                xlabel="Experts' pixel size (µm)", ylabel="Estimated pixel size (µm)", size=L, grid=True)
    ax.plot([1, 12], [1, 12], GREY, 0.3, (3, 2))
    ref = np.array([float(r["px_um_experts_mean"]) for r in rows])
    for n, (key, col, lab) in enumerate((("px_um_deepslice_ensemble", DS_C, "DeepSlice"),
                                         ("px_um_depth_0_5_0", DEPTH_C, "DEPTH"))):
        ax.scatter(ref, np.array([float(r[key]) for r in rows]), col, 0.3, 0.6)
        _key(f, ax.x + 1.6, ax.y + 4.2 + (1 - n) * 3.0, col, lab)
    # d, e
    yd = 47.0
    f.label(XL, yd, "d")
    # 5 Dec 2026 (NONUM): no image IDs or errors under the examples; DEPTH in its colour of a-c (vermilion), the full
    # pipeline in FathomScan blue (no amber)
    d_rgb = tuple(int(DEPTH_C[i:i + 2], 16) for i in (1, 3, 5)) if NONUM else S.DEPTH_RGB
    p_rgb = (0, 114, 178) if NONUM else S.PIPE_RGB
    keep_rgb = (S.DEPTH_RGB, S.PIPE_RGB)
    S.DEPTH_RGB, S.PIPE_RGB = d_rgb, p_rgb
    x = _key(f, 8, yd + 1.6, "#%02x%02x%02x" % S.DEPTH_RGB, "DEPTH")
    _key(f, x + 4, yd + 1.6, "#%02x%02x%02x" % S.EXP_RGB, "Experts' mean")
    ye = _examples(f, yd + 5, "depth", None if NONUM else (lambda r: f"DEPTH {float(r['err_depth_0_5_0']):.0f} µm · experts "
                                                  f"{float(r['err_expert1_vs_expert2']):.0f} µm")) + 0.5
    f.label(XL, ye, "e")
    x = _key(f, 8, ye + 1.6, "#%02x%02x%02x" % S.PIPE_RGB, "Full pipeline")
    _key(f, x + 4, ye + 1.6, "#%02x%02x%02x" % S.EXP_RGB, "Experts' mean")
    try:
        return _examples(f, ye + 5, "pipeline")
    finally:
        S.DEPTH_RGB, S.PIPE_RGB = keep_rgb


# ------------------------------------------------------------------------------------------ old Extended Data Fig. 14
def _confusion(f, x, y, sw, sh, truth, pred, cats, labels, title, color=VERMILLION):
    n = len(cats)
    m = np.zeros((n, n), int)
    for t, p in zip(truth, pred):
        if t in cats and p in cats:
            m[cats.index(t), cats.index(p)] += 1
    f.text(x + n * sw / 2, y - 1.6, title, T, DARK, align="center")
    lw = 0.0
    for i in range(n):
        tot = max(m[i].sum(), 1)
        for j in range(n):
            frac = m[i, j] / tot
            f.rect(x + j * sw, y + i * sh, sw, sh, fill=color, alpha=0.08 + 0.8 * frac, stroke="#ffffff", width=0.3)
            if not NONUM:
                f.text(x + j * sw + sw / 2, y + i * sh + sh / 2, f"{m[i, j]}", L, "#ffffff" if frac > 0.5 else DARK,
                       align="center", valign="middle")
        f.text(x - 1.0, y + i * sh + sh / 2, labels[i], L, DARK, align="right", valign="middle")
        f.text(x + i * sw + sw / 2, y + n * sh + 0.8, labels[i], L, DARK, align="center", valign="top")
        lw = max(lw, f.text_width(labels[i], L))
    f.text(x + n * sw / 2, y + n * sh + 3.6, "DEPTH", L, DARK, align="center", valign="top")
    f.text(x - 2.2 - lw, y + n * sh / 2, "Truth", L, DARK, align="center", valign="bottom", rotate=-90)
    right = np.trace(m) / max(m.sum(), 1)
    return right


def _series_axes(f, x, y, w, h):
    """figs_v9_oct29.series_axes(gaps=True) with the house style's labels."""
    import figs_v9_oct29 as O
    n = len(O.SERIES)
    ax = f.axes(x, y, w, h, (0, n + 1), (-0.5, 11), xticks=(1, 16, 32, 48, 64), yticks=(0, 2, 4, 6, 8, 10),
                xlabel="Section number", ylabel="AP position (mm)", size=L)
    first = {}
    for s in O.SERIES:
        first.setdefault(s["slide"], s["n"])
    ends = sorted(first.items())
    for k, (_sl, a) in enumerate(ends):
        b = ends[k + 1][1] - 1 if k + 1 < len(ends) else n
        if k % 2 == 0:
            ax.vband(a - 0.5, b + 0.5, "#9aa5b4", alpha=0.12)
    ax.plot([s["n"] for s in O.SERIES], [s["line"] / 1000 for s in O.SERIES], DARK, 0.45)
    on = [s for s in O.SERIES if not s["off"]]
    ax.scatter([s["n"] for s in on], [s["own"] / 1000 for s in on], DEPTH_C, r=0.42, alpha=0.9)
    for s in O.SERIES:
        if s["off"]:
            f.circle(ax.X(s["n"]), ax.Y(s["own"] / 1000), 0.55, fill="#ffffff", stroke=DARK, width=0.35)
        if s["face_down"]:
            O._cross(f, ax.X(s["n"]), ax.Y(s["line"] / 1000) + 1.6, 0.55, DARK)
    for g in O.NUM["series"]["gaps"]:
        X = ax.X(g["after"] + 0.5)
        f.line(X, ax.Y(10.6), X, ax.Y(-0.4), GREY, 0.35, dash=(2, 1.5))
    return ax


def ed14(f):
    import figs_v9_oct29 as O
    src = DATA / "13_depth_0_5_0" / "item06" / "piece_outputs.csv"
    allrows = list(csv.DictReader(open(src, encoding="utf-8")))
    rows = [r for r in allrows if r["matched"] == "True"]
    # a
    f.label(XL, 0, "a")
    y0, hh = 8.0, 25.5

    def pct(x, n, sw, right):
        if NONUM:                                  # 5 Dec 2026: counts, % correct and r go to the legend
            return
        f.text(x + n * sw / 2, y0 + hh + 6.6, f"{100 * right:.1f}% correct", L, DARK, align="center", valign="top")

    x = 13.0
    r_ = _confusion(f, x, y0, 9.5, hh / 3, [r["true_side"] for r in rows], [r["pred_side"] for r in rows],
                    ["left", "both", "right"], ["Left", "Both", "Right"], "Side of brain")
    pct(x, 3, 9.5, r_)
    x = 61.0
    r_ = _confusion(f, x, y0, 9.5, hh / 3, [r["true_part"] for r in rows], [r["pred_part"] for r in rows],
                    ["olfactory", "both", "brain"], ["Olfactory", "Both", "Brain"], "Olfactory part or brain")
    pct(x, 3, 9.5, r_)
    ax = f.axes(105, y0, hh, hh, (0, 1.1), (0, 1.1), xticks=(0, 0.5, 1), yticks=(0, 0.5, 1),
                xlabel="True completeness", ylabel="DEPTH completeness", size=L, grid=True)
    f.text(ax.x + ax.w / 2, y0 - 1.6, "Completeness", T, DARK, align="center")
    tc = np.array([float(r["true_completeness"]) for r in rows])
    pc = np.array([float(r["pred_completeness"]) for r in rows])
    ax.plot([0, 1.1], [0, 1.1], GREY, 0.3, (3, 2))
    ax.scatter(tc, pc, DEPTH_C, 0.25, 0.5)
    if not NONUM:
        f.text(ax.x + ax.w - 0.3, ax.Y(0.05), f"r = {np.corrcoef(tc, pc)[0, 1]:.3f}", L, DARK, align="right")
    imgs = {}
    for r in allrows:
        imgs[r["image"]] = (int(r["image_true_pieces"]), int(r["image_pred_pieces"]))
    cats = [str(i) for i in range(1, 6)]
    x = 148.0
    r_ = _confusion(f, x, y0, 5.6, hh / 5, [str(min(v[0], 5)) for v in imgs.values()],
                    [str(min(v[1], 5)) for v in imgs.values()], cats, ["1", "2", "3", "4", "≥5"], "Pieces per image")
    pct(x, 5, 5.6, r_)
    if NONUM:                                      # the shading key, once, under the first matrix
        kx, ky, kw = 13.0 + 1.0, y0 + hh + 7.4, 26.5
        for k in range(40):
            fr = (k + 0.5) / 40
            f.rect(kx + k * kw / 40, ky, kw / 40 + 0.02, 1.6, fill=VERMILLION, alpha=0.08 + 0.8 * fr)
        f.text(kx, ky + 2.4, "0", L, DARK, align="center", valign="top")
        f.text(kx + kw, ky + 2.4, "1", L, DARK, align="center", valign="top")
        f.text(kx + kw / 2, ky + 2.4, "Fraction of truth row", L, DARK, align="center", valign="top")
    # b
    yb = 47.0
    f.label(XL, yb, "b")
    top, ih_max = yb + 8.0, 31.0
    _ih, iw = O._img(f, 2, top, 40.0, "ed14b_cut.png", h=ih_max)
    _ih2, iw2 = O._img(f, 2 + iw + 3, top, 86.0 - iw - 3, "ed14b_placed.png", h=ih_max)
    f.text(2 + iw / 2, top - 1.6, "Cut apart", T, DARK, align="center")
    f.text(2 + iw + 3 + iw2 / 2, top - 1.6, "Placed", T, DARK, align="center")
    # c
    xc = 92.0
    f.label(xc, yb, "c")
    _ih3, iw3 = O._img(f, xc + 2, top, 30.0, "ed14c_halves.png", h=ih_max)
    f.text(xc + 2 + iw3 / 2, top - 1.6, "Two halves joined", T, DARK, align="center")
    ax = _series_axes(f, xc + 2 + iw3 + 13, top, XR - (xc + 2 + iw3 + 13) - 2, 24.0)
    f.line(ax.x + 1.5, ax.y + 1.2, ax.x + 5.5, ax.y + 1.2, GREY, 0.35, dash=(2, 1.5))
    f.text(ax.x + 6.7, ax.y + 1.2, "Section missing", L, DARK, valign="middle")
