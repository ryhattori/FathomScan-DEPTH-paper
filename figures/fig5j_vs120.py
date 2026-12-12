"""Fig. 5j (8 Dec 2026): the Olympus VS120 on the same four slides at 10x, drawn in the style of Fig. 5h,i (figlib only;
no make_figures, so it also renders on the training PC). Data: analysis/vs120/results/fig5j_data.json (analysis/vs120,
README.md). Four plots in one row:
  time    - time to a stitched three-channel image per slide, FathomScan against the VS120 (lines join a slide)
  focus   - sharpness kept, each field's (FathomScan) or tissue block's (VS120) share of the best in its own z-stack
  bright  - signed brightness step in each instrument's delivered image, at seams (S) and at lines midway between
            them (M, no seam), per channel; FathomScan (pink) beside the VS120 (dark)
  place   - VS120 seam placement error against the method's floor (midway lines); dashed, FathomScan's median (Fig. 5h)

    python fig5j_vs120.py      -> figures/v12/src/Fig5j.png, .pdf (the row alone, 180 x 41 mm, for a check)
In figs_v12.fig5: vs120_row(f, y) draws the row with its letter at (0, y)."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from figlib import CH, DARK, GREY, PURPLE, render

HERE = Path(__file__).resolve().parent
DATA = HERE / "analysis" / "vs120" / "results" / "fig5j_data.json"
FS_COL, VS_COL = PURPLE, DARK          # FathomScan pink as in Fig. 5h; the VS120 dark grey
NOSEAM = "#E69F00"                     # Okabe-Ito orange: the median at lines midway between seams (no seam)
FS_SEAM_UM = 0.21                      # FathomScan's median seam placement error (Fig. 5h)


def stars(p):
    return "****" if p < 1e-4 else "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def dotbox(f, ax, xc, vals, col, width=4.0, r=0.28, seed=0, q=None, clip=None, log=False):
    """Jittered dots under a quartile box with a thick median, as Fig. 5i."""
    v = np.asarray(vals, float)
    if clip is not None:
        v = np.clip(v, *clip)
    rng = np.random.default_rng(seed)
    half = width / 2 / (ax.w / (ax.xlim[1] - ax.xlim[0]))  # data units
    xs = xc + rng.uniform(-half * 0.85, half * 0.85, v.size)
    ax.scatter(list(xs), list(v), col, r=r, alpha=0.55)
    q1, q2, q3 = q if q is not None else np.percentile(v, [25, 50, 75])
    X0, X1 = ax.X(xc) - width / 2, ax.X(xc) + width / 2
    f.rect(X0, ax.Y(q3), width, ax.Y(q1) - ax.Y(q3), stroke=DARK, width=0.3)
    f.line(X0, ax.Y(q2), X1, ax.Y(q2), DARK, 0.7)


def diamond(f, x, y, col, r=1.0):
    f.polygon([(x, y - r), (x + r, y), (x, y + r), (x - r, y)], fill="#ffffff", stroke=col, width=0.45)


def bracket(f, xa, xb, ytop, p, size=5.5):
    f.line(xa, ytop + 0.8, xa, ytop, DARK, 0.25)
    f.line(xa, ytop, xb, ytop, DARK, 0.25)
    f.line(xb, ytop, xb, ytop + 0.8, DARK, 0.25)
    f.text((xa + xb) / 2, ytop - 0.3, stars(p), size, DARK, align="center", valign="bottom")


def vs120_row(f, y, x0=0.0):
    d = json.loads(DATA.read_text())
    P = d["p_mannwhitney"]
    # the row's title over all four; each plot its own letter (Ryoma, 9 Dec 2026: j-m, was one j for the row)
    f.text(x0, y + 1.7, "Olympus VS120, same four slides at 10×", 7.0, DARK, bold=True, valign="middle")
    for xl, s in ((x0, "j"), (x0 + 44.5, "k"), (x0 + 86.5, "l"), (x0 + 148.0, "m")):
        f.label(xl, y + 4.4, s)
    top, h = y + 9.0, 24.0

    # -- time per slide
    ax = f.axes(x0 + 13.0, top, 25.0, h, (0, 2), (0, 30), yticks=[0, 10, 20, 30], xticks=[0.5, 1.5],
                xticklabels=["", ""], ylabel="Time per slide (min)", size=6.0)
    fs, vs = np.array(d["time_s"]["FathomScan"]) / 60, np.array(d["time_s"]["VS120"]) / 60
    for a, b in zip(fs, vs):
        f.line(ax.X(0.5), ax.Y(a), ax.X(1.5), ax.Y(b), "#c8c8c8", 0.25)
    ax.scatter([0.5] * 4, list(fs), FS_COL, r=0.55, alpha=0.95)
    ax.scatter([1.5] * 4, list(vs), VS_COL, r=0.55, alpha=0.95)
    for xc, lab, col in ((0.5, "FathomScan", FS_COL), (1.5, "VS120", VS_COL)):
        f.text(ax.X(xc), ax.y + h + 1.6, lab, 5.5, col, align="center", valign="top", bold=True)
    f.text(ax.X(1.0), ax.Y(30) - 0.2, f"{vs.sum() / fs.sum():.1f}-fold", 5.5, DARK, align="center", valign="bottom")

    # -- focus: sharpness kept
    ax = f.axes(x0 + 55.0, top, 25.0, h, (0, 2), (0, 100), yticks=[0, 25, 50, 75, 100], xticks=[0.5, 1.5],
                xticklabels=["", ""], ylabel="Sharpness kept (%)", size=6.0)
    f.rect(ax.x, ax.Y(100), ax.w, ax.Y(95) - ax.Y(100), fill="#e4e8ee")     # >=95% sharp, as Fig. 5e
    for k, (name, col) in enumerate((("FathomScan", FS_COL), ("VS120", VS_COL))):
        v = np.asarray(d["sharpness_pct"][name])
        dotbox(f, ax, 0.5 + k, v, col, width=6.0, r=0.22, seed=k, clip=(0, 100))
        f.text(ax.X(0.5 + k), ax.y + h + 1.6, name, 5.5, col, align="center", valign="top", bold=True)
    bracket(f, ax.X(0.5), ax.X(1.5), ax.Y(100) - 2.2, P["sharpness"])

    # -- seam brightness in each instrument's delivered image, |step| per channel: FathomScan beside the VS120; dashed,
    #    the same instrument's lines midway between seams, where there is no seam (8 Dec 2026)
    YMAX = 15.0
    ax = f.axes(x0 + 96.0, top, 44.0, h, (0, 6.6), (0, YMAX), yticks=[0, 5, 10, 15], xticks=[],
                ylabel="Brightness step (%)", size=6.0)
    for i, c in enumerate(("385", "473", "568")):
        g = i * 2.3
        for k, (inst, col) in enumerate((("fs_", FS_COL), ("", VS_COL))):
            st, ct = d["step"][f"{c}_{inst}seam"], d["step"][f"{c}_{inst}control"]
            xc = g + 0.55 + k * 1.0
            dots = np.abs(st["dots"])
            dotbox(f, ax, xc, dots[dots <= YMAX], col, width=4.0, r=0.18, seed=10 * i + k, q=st["q_abs"])
            mid = ct["q_abs"][1]
            f.line(ax.X(xc) - 2.6, ax.Y(mid), ax.X(xc) + 2.6, ax.Y(mid), NOSEAM, 0.45)   # no-seam median
        f.text(ax.X(g + 1.15), ax.y + h + 1.6, f"{c} nm", 5.5, CH[c], align="center", valign="top", bold=True)
        bracket(f, ax.X(g + 0.55), ax.X(g + 1.55), ax.Y(YMAX) - 0.4, P[f"step_fs_vs_{c}"])
    # key under the channel names (the instruments' colours as in the two plots on the left)
    kx, ky = ax.x + 2.0, ax.y + h + 6.2
    for lab, col in (("FathomScan", FS_COL), ("VS120", VS_COL)):
        f.rect(kx, ky - 0.8, 1.6, 1.6, fill=col)
        f.text(kx + 2.3, ky, lab, 5.5, col, bold=True, valign="middle")
        kx += 2.3 + f.text_width(lab, 5.5, bold=True) + 3.5
    f.line(kx, ky, kx + 3.0, ky, NOSEAM, 0.45)
    f.text(kx + 3.8, ky, "no seam (midway lines)", 5.5, DARK, valign="middle")

    # -- seam placement, VS120 seams vs the method's floor (log, as Fig. 5h)
    ax = f.axes(x0 + 162.0, top, 17.0, h, (0, 2), (0.05, 30), yticks=[0.1, 1, 10], ylog=True,
                yticklabels=["0.1", "1", "10"], xticks=[0.5, 1.5], xticklabels=["", ""],
                ylabel="Seam placement error (µm)", size=6.0)
    for k, (kind, col, lab) in enumerate((("seam", VS_COL, "Seam"), ("control", "#b0b0b0", "Mid"))):
        v = np.asarray(d["placement_um"][kind])
        dotbox(f, ax, 0.5 + k, v, col, width=6.0, r=0.25, seed=20 + k, clip=(0.05, 30))
        f.text(ax.X(0.5 + k), ax.y + h + 1.6, lab, 5.5, DARK, align="center", valign="top")
    ax.hline(FS_SEAM_UM, FS_COL, 0.4, (3, 2))
    lw = f.text_width("FathomScan, h", 5.0)
    f.rect(ax.X(1.0) - lw / 2 - 0.4, ax.Y(FS_SEAM_UM) + 0.45, lw + 0.8, 2.2, fill="#ffffff")
    f.text(ax.X(1.0), ax.Y(FS_SEAM_UM) + 0.6, "FathomScan, h", 5.0, FS_COL, align="center", valign="top")
    bracket(f, ax.X(0.5), ax.X(1.5), ax.Y(30) + 0.6, P["placement"])
    return top + h + 8.5


if __name__ == "__main__":
    out = HERE / "figures" / "v12" / "src"
    out.mkdir(parents=True, exist_ok=True)
    render(lambda f: vs120_row(f, 0.0), 180.0, 41.0, out / "Fig5j")
    print("ok", out / "Fig5j.png")
