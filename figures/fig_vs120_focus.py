"""Focus error of FathomScan and the Olympus VS120 on the same four slides at 10x, in the style of Extended Data
Fig. 10d (8 Dec 2026). Both against their own z-stacks with the same truth (analysis/tenx_vs120_stacks.py;
analysis/vs120/vs120_truth.py): the consensus of four focus measures, Brenner contrast >= 1.5, three measures within
6 um. The VS120's stacks span +-12 um about its own focus, so errors beyond 12 um are counted at the ends for both.
Left, histograms (1-um bins, each scaled to its tallest bin); shaded, each objective's depth of field. Right, median
|error| with bootstrap 95% CI. Bracket, two-sided Mann-Whitney U.
    python fig_vs120_focus.py   -> figures/v12/src/ExtDataFig10e.png, .pdf (180 x 30 mm) and its data JSON"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

from figlib import DARK, GREY, PURPLE, render

HERE = Path(__file__).resolve().parent
FS_JSON = HERE / "analysis" / "tenx_vs120_stacks.json"
VS_JSON = HERE / "analysis" / "vs120" / "results" / "vs120_truth.json"
OUT_JSON = HERE / "analysis" / "vs120" / "results" / "focus_likeforlike.json"
LIM, CMIN = 12.0, 1.5
DOF = {"FathomScan": 1.9, "VS120": 2.24}
COL = {"FathomScan": PURPLE, "VS120": DARK}
BAND = "#d9efe9"


def hier_boot(a, groups, rng, n=5000):
    """Hierarchical bootstrap of the median: slides with replacement, then fields within each drawn slide (as the
    paper's Statistics, 'slides, then fields')."""
    by = [a[groups == g] for g in np.unique(groups)]
    out = np.empty(n)
    for b in range(n):
        pick = rng.integers(0, len(by), len(by))
        out[b] = np.median(np.concatenate([rng.choice(by[k], by[k].size) for k in pick]))
    return out


def data():
    fs = json.loads(FS_JSON.read_text())
    rf = [r for r in fs["rows"] if r["confident"] and r["contrast_brenner"] >= CMIN]
    e_fs = np.array([r["err_um"] for r in rf], float)
    e_fs = np.where(np.abs(e_fs) > LIM, np.sign(e_fs) * np.inf, e_fs)
    g_fs = np.array([r["slide"] for r in rf])
    vs = json.loads(VS_JSON.read_text())
    ok = [q for q in vs["rows"] if q["contrast_brenner"] >= CMIN]
    ins = [q for q in ok if q["confident"] and q["brenner_end"] == 0]
    bey = [q for q in ok if q["brenner_end"] != 0]
    e_vs = np.array([q["err_um"] for q in ins] + [-q["brenner_end"] * np.inf for q in bey], float)
    g_vs = np.array([q["slide"] for q in ins + bey])
    rng = np.random.default_rng(20261208)
    out = {"ci_method": "hierarchical bootstrap, slides then fields (blocks), 5000 resamples"}
    for name, e, g in (("FathomScan", e_fs, g_fs), ("VS120", e_vs, g_vs)):
        a = np.abs(e)
        boot = hier_boot(a, g, rng)
        hi = float(np.percentile(boot, 97.5))
        out[name] = {"n": int(e.size), "slides": int(np.unique(g).size), "beyond": int(np.isinf(e).sum()),
                     "median_abs_um": float(np.median(a)),
                     "ci95": [float(np.percentile(boot, 2.5)), hi if np.isfinite(hi) else None],
                     "in_dof": float(np.mean(a <= DOF[name])), "dof_um": DOF[name],
                     "signed_inside_median_um": float(np.median(e[np.isfinite(e)])),
                     "by_slide": {str(k): {"n": int((g == k).sum()), "median_abs_um": float(np.median(a[g == k]))}
                                  for k in np.unique(g)},
                     "err_um": [None if not np.isfinite(v) else round(float(v), 3) for v in e],
                     "beyond_sign": [int(np.sign(v)) for v in e if not np.isfinite(v)]}
    a1, a2 = np.abs(e_fs), np.abs(e_vs)
    out["p_mannwhitney"] = float(mannwhitneyu(a1, a2, alternative="two-sided").pvalue)
    OUT_JSON.write_text(json.dumps(out))
    return out, e_fs, e_vs


def stars(p):
    return "****" if p < 1e-4 else "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def focus_panel(f, y, x0=0.0, letter=None):
    """Extended Data Fig. 9e (manuscript numbering; file ExtDataFig6), drawn as 9d (fig_h2h: Okabe blue for FathomScan, slate grey for the other route,
    green depth-of-field band, 5-pt axes, median |error| with 95% CI on a log axis, bracket at the right)."""
    from figlib import BLUE, GREEN
    OTHER = "#8a96a6"
    col = {"FathomScan": BLUE, "VS120": OTHER}
    names = {"FathomScan": "FathomScan", "VS120": "Olympus VS120\n(its autofocus)"}
    d, e_fs, e_vs = data()
    if letter:
        f.label(x0 + 89.0, y, letter)       # 8 Dec 2026: above e, as d's letter
        f.text(x0 + 89.0 + 4.5, y + 2.05, "10× objective", 6.0, DARK)   # 8 Dec 2026 (Ryoma): as d's "4× objective"
    top, rowh = y + 4.0, 7.2
    hh = rowh - 1.6
    hx, hw = x0 + 119.8, 30.4       # 8 Dec 2026: on panel d's histogram axes (x 119.8-150.2 mm in the rendered figure)
    edges = np.arange(-LIM, LIM + 1e-9, 1.0)
    mx = f.axes(x0 + 154.9, top, 16.3, rowh + hh, (0.3, 30), (0, 1), xlog=True, size=5.0, frame="B",
                xticks=[1, 10], xticklabels=["1", "10"], xlabel="Median |error| (µm)")
    f.line(mx.x, mx.y + mx.h, mx.x + mx.w, mx.y + mx.h, DARK, 0.3)
    ys = []
    for k, (name, e) in enumerate((("FathomScan", e_fs), ("VS120", e_vs))):
        yt = top + k * rowh
        fin = e[np.isfinite(e)]
        cnt, _ = np.histogram(fin, edges)
        lo, hi = int(np.sum(e == -np.inf)), int(np.sum(e == np.inf))
        tall = max(cnt.max(), lo, hi)
        ax = f.axes(hx, yt, hw, hh, (-LIM - 2.6, LIM + 2.6), (0, 1.0), size=5.0, frame="L",
                    xticks=([-10, -5, 0, 5, 10] if k == 1 else ()), xlabel=("Focus error (µm)" if k == 1 else ""))
        ax.vband(-DOF[name], DOF[name], GREEN, 0.16)
        for c, a, b in zip(cnt, edges[:-1], edges[1:]):
            if c:
                f.rect(ax.X(a), ax.Y(c / tall), ax.X(b) - ax.X(a), ax.Y(0) - ax.Y(c / tall), fill=col[name])
        for c, a, b in ((lo, -LIM - 2.4, -LIM - 0.8), (hi, LIM + 0.8, LIM + 2.4)):   # beyond the stack: end bins
            if c:
                f.rect(ax.X(a), ax.Y(c / tall), ax.X(b) - ax.X(a), ax.Y(0) - ax.Y(c / tall), fill=col[name],
                       alpha=0.45)
        if k == 1:
            for v, lab in ((-LIM - 1.6, "<−12"), (LIM + 1.6, ">12")):
                f.text(ax.X(v), yt + hh + 1.2, lab, 5.0, "#666666", align="center", valign="top")
        lines = names[name].split("\n")
        for i, s_ in enumerate(lines):
            f.text(hx - 4.0, yt + hh / 2 + (i - (len(lines) - 1) / 2) * 2.3, s_, 5.0, DARK, align="right",
                   valign="middle")
        yc = yt + hh / 2
        ys.append(yc)
        m = d[name]
        lo_, hi_ = m["ci95"]
        f.line(mx.X(lo_), yc, mx.X(hi_ if hi_ is not None else LIM), yc, col[name], 0.45)
        if hi_ is None:                                     # upper limit beyond the stack: open-ended
            f.arrow(mx.X(lo_), yc, mx.X(LIM) + 1.0, yc, col[name], 0.45, head=0.8)
        f.circle(mx.X(m["median_abs_um"]), yc, 0.75, fill=col[name])
    xb = mx.x + mx.w + 2.0
    f.line(xb - 0.8, ys[0], xb, ys[0], DARK, 0.25)
    f.line(xb, ys[0], xb, ys[1], DARK, 0.25)
    f.line(xb - 0.8, ys[1], xb, ys[1], DARK, 0.25)
    f.text(xb + 0.8, (ys[0] + ys[1]) / 2, stars(d["p_mannwhitney"]), 5.0, DARK, valign="middle")
    return top + rowh + hh + 8.0


if __name__ == "__main__":
    out = HERE / "figures" / "v12" / "src"
    out.mkdir(parents=True, exist_ok=True)
    render(lambda f: focus_panel(f, 0.0, letter="e"), 180.0, 26.0, out / "ExtDataFig10e")
    d = json.loads(OUT_JSON.read_text())
    for k in ("FathomScan", "VS120"):
        print(k, {q: d[k][q] for q in ("n", "beyond", "median_abs_um", "ci95", "in_dof", "signed_inside_median_um")})
    print("P", d["p_mannwhitney"])
