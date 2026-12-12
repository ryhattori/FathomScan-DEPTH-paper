"""Draft 10 (13 Nov 2026) restyle of three older Extended Data figures, for Nature Methods: no notes inside the figure,
5-7 pt text, a common grid. The data and what each panel shows are unchanged.

    python figs_v9.py ED4   # ablation + the twelve sections (was figs_v6/figs_v7.ed_ablation_sections)
    python figs_v9.py ED8   # the whole slide beside Launcher (was analysis/wholeslide_side_by_side.py)
    python figs_v9.py ED9   # flatness and appearance of each route's image (was fig_h2h.fig_h2h panels e, f)

The drawing code is copied from those functions; they are left as they were.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import make_figures as mf
from figlib import BLUE, DARK, GREEN, GREY, ORANGE, PURPLE, SKY, VERMILLION, YELLOW, colormap

HERE = Path(__file__).resolve().parent
load = mf.load
INK2 = "#555555"                     # secondary text
OTHER = "#8a96a6"


def _hexrgb(rgb):
    return "#%02x%02x%02x" % tuple(int(v) for v in rgb)


def _p_text(p):
    """A P value as it would be typeset: 1, 0.07, 1 x 10^-7."""
    if p >= 0.995:
        return "1"
    if p >= 0.001:
        return f"{p:.1g}" if p < 0.01 else f"{p:.2f}"
    m, e = f"{p:.0e}".split("e")
    sup = str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m} × 10{sup}"


# ====================================================================== ED4: ablation, sections as replicates
def ed4(f):
    ab = load("focus_ablation.json")["rows"]
    ps = load("per_section.json")
    secj = load("sections.json")

    # ---- a: the controller with one part taken away at a time (replay)
    f.label(0, 0, "a")
    n = len(ab)
    pitch = 4.8
    y0 = 7.0
    ax = f.axes(30, y0, 30, pitch * n, (50, 100), (0, n), xticks=[50, 75, 100], yticks=[],
                xlabel="Fields in focus (%)", size=6.0)
    ax2 = f.axes(67, y0, 24, pitch * n, (0, 0.3), (0, n), xticks=[0, 0.1, 0.2, 0.3], yticks=[],
                 xlabel="Focus time per field (s)", size=6.0)
    # 5 Dec 2026: no printed numbers - the paired McNemar test against the full controller as stars;
    # the lost/gained counts and P values go to the legend
    xs_ = 101.0
    f.text(xs_, y0 - 1.4, "vs full", 6.0, INK2, align="center")
    for i, r in enumerate(ab):
        yc = n - 0.5 - i
        col = BLUE if i == 0 else (VERMILLION if r["within_dof"] < ab[0]["within_dof"] - 0.02 else GREY)
        name = r["ablation"][0].upper() + r["ablation"][1:]
        f.text(28.5, ax.Y(yc), name, 6.0, DARK, align="right", valign="middle")
        lo, hi = r["within_dof_ci"]
        f.line(ax.X(100 * lo), ax.Y(yc), ax.X(100 * hi), ax.Y(yc), col, 0.45)
        f.circle(ax.X(100 * r["within_dof"]), ax.Y(yc), 0.75, fill=col)
        f.rect(ax2.x, ax2.Y(yc + 0.3), ax2.X(r["focus_s_per_field"]) - ax2.x, ax2.Y(yc - 0.3) - ax2.Y(yc + 0.3),
               fill=col, alpha=0.8)
        if "vs_full" in r:
            pv = r["vs_full"]["mcnemar_p"]
            st_ = "****" if pv < 1e-4 else "***" if pv < 1e-3 else "**" if pv < 0.01 else "*" if pv < 0.05 else "ns"
            f.text(xs_, ax.Y(yc), st_, 6.0, DARK if st_ != "ns" else "#9a9a9a", align="center", valign="middle")

    # ---- b: the twelve sections
    xb = 130.0
    f.label(xb - 3, 0, "b")
    s = mf.slide_assets(mf.WS_SCAN, "wholeslide_final", (0.388, 0.493, 0.40), hi_pct={"568": 99.95},
                        patch_hi_pct=99.8)
    slide = s["slide"]
    w = 180.0 - xb - 1.0
    h = w * slide.shape[0] / slide.shape[1]
    yb = y0 + (pitch * n - h) / 2
    f.image(xb, yb, w, h, slide)
    for i, (cy, cx) in enumerate(secj["section_centres_frac"], 1):
        f.text(xb + cx * w, yb + cy * h, str(i), 6.0, "#ffffff", bold=True, align="center", valign="middle")

    # ---- c: focus per section, every tool
    top = 54.0
    f.label(0, top, "c")
    tools = [("FathomScan", ["FathomScan"], BLUE), ("verify every field", ["Verify all"], SKY),
             ("full sweep every field", ["Full sweep", "all"], PURPLE),
             ("Launcher, one height", ["Launcher,", "one height"], GREY),
             ("Launcher + AF", ["Launcher", "+ AF"], GREY), ("Micro-Manager + AF", ["Micro-Manager", "+ AF"], GREY)]
    ax = f.axes(14, top + 6, 80, 32, (0, len(tools)), (0, 100), xticks=[i + 0.5 for i in range(len(tools))],
                xticklabels=[""] * len(tools), yticks=[0, 25, 50, 75, 100], ylabel="Tissue fields in focus (%)",
                size=6.0)
    for i, (key, lab, col) in enumerate(tools):
        vals = [100 * v["in_dof"] for v in ps["focus"][key].values()]
        jit = np.random.default_rng(i).uniform(-0.25, 0.25, len(vals))
        for j, v in zip(jit, vals):
            f.circle(ax.X(i + 0.5 + j), ax.Y(v), 0.45, fill=col)
        m = float(np.mean(vals))
        f.line(ax.X(i + 0.2), ax.Y(m), ax.X(i + 0.8), ax.Y(m), DARK, 0.6)
        for q, sline in enumerate(lab):
            f.text(ax.X(i + 0.5), ax.y + ax.h + 1.6 + q * 2.6, sline, 6.0, DARK, align="center", valign="top")

    # ---- d: seam error per section, every method
    f.label(100, top, "d")
    meths = [("FathomScan, online", PURPLE), ("Fiji", GREEN), ("BigStitcher", ORANGE), ("ASHLAR", SKY),
             ("MIST", YELLOW), ("recalibrated lattice", BLUE)]
    names = {"FathomScan, online": ["FathomScan"], "recalibrated lattice": ["Stage", "lattice"]}
    ax = f.axes(112, top + 6, 66, 32, (0, len(meths)), (0, 1.4), xticks=[i + 0.5 for i in range(len(meths))],
                xticklabels=[""] * len(meths), yticks=[0, 0.5, 1.0], ylabel="Median seam error (µm)", size=6.0)
    secs = sorted(ps["seams"]["FathomScan, online"], key=int)
    for s_ in secs:
        ys = [ps["seams"][m][s_]["median_um"] for m, _ in meths if s_ in ps["seams"][m]]
        if len(ys) == len(meths):
            ax.plot([i + 0.5 for i in range(len(meths))], ys, "#d0d0d0", 0.25)
    for i, (m, col) in enumerate(meths):
        vals = [v["median_um"] for v in ps["seams"][m].values()]
        for v in vals:
            f.circle(ax.X(i + 0.5), ax.Y(v), 0.45, fill=col)
        for q, sline in enumerate(names.get(m, [m])):
            f.text(ax.X(i + 0.5), ax.y + ax.h + 1.6 + q * 2.6, sline, 6.0, DARK, align="center", valign="top")


ED4_SIZE = (180, 100)


# ====================================================================== ED9: flatness and appearance
TOOLS = [("FathomScan", "FathomScan"), ("Micro-Manager + AF", "Micro-Manager\n+ HL04 autofocus"),
         ("Zaber Launcher + AF", "Zaber Launcher\n+ HL04 autofocus"),
         ("Zaber Launcher, no AF", "Zaber Launcher,\none focus height")]


def _jload(name):
    p = HERE / "analysis" / name
    return json.loads(p.read_text()) if p.exists() else None


# Draft 12 (4 Dec 2026, user): the HL04 laser spot is not shown. True greys the map cells the spot lights (more than
# 1.08 x the median of their 3 x 3 neighbourhood, autofocus routes only) like missing data, and starts the profiles at
# the second bin (0.25 mm), so the spot's off-axis marks go. False draws draft 10's panel.
NO_SPOT = False
RAW_ROW = False   # 5 Dec 2026 (user/text PC): old ED 4c, the uncorrected field, as the first row of ED 6a


def _spot_cells(pat):
    from scipy.ndimage import median_filter
    return pat / median_filter(pat, size=3, mode="nearest") > 1.08


def ed9(f):
    summ = _jload("headtohead_summary.json") or {"runs": []}
    flat = (_jload("headtohead_flat.json") or {}).get("tools", {})
    present = {r["tool"] for r in summ["runs"]}
    tools = [(k, lab) for k, lab in TOOLS if k in present]
    n = len(tools)

    def name_col(x, yc, lab):
        lines = lab.split("\n")
        for i, s in enumerate(lines):
            f.text(x, yc + (i - (len(lines) - 1) / 2) * 2.6, s, 6.0, DARK, align="right", valign="middle")

    # ---- a: brightness across a field, absolute (fig_h2h panel e)
    flat_self = _jload("headtohead_flat_self.json") or {}
    f.label(0, 0, "a")
    chans = ("385", "473", "568")
    cw, chh = 13.0, 9.75
    pitch = chh + 4.4
    gx = 30.0
    gy = 7.0
    lo, hi = 0.4, 1.2
    for j, ch in enumerate(chans):
        f.text(gx + j * (cw + 2.2) + cw / 2, gy - 1.5, f"{ch} nm", 6.0, DARK, align="center")

    def absolute(k, ch):
        own = flat_self.get(ch)
        if own is None:
            return None
        pself = np.array(own["pattern"], float)
        if k == "FathomScan":
            cur = (flat_self.get("current") or {}).get(ch)
            return np.array(cur["pattern"], float) if cur else pself
        d = flat.get(k, {}).get(ch)
        return None if d is None else np.array(d["pattern"], float) * pself

    def corner_centre(pat):
        ny, nx = pat.shape
        cen = np.nanmedian(pat[ny // 2 - 2:ny // 2 + 2, nx // 2 - 2:nx // 2 + 2])
        return float(np.nanmean([pat[0, 0], pat[0, -1], pat[-1, 0], pat[-1, -1]]) / cen)

    rows = ([("__raw__", "No correction")] if RAW_ROW else []) + tools

    def raw(ch):
        import make_figures as mf
        pat = np.load(mf.CALDIR / f"flat_reference_4x_ch{ch}.npy").astype(float)
        ny, nx = pat.shape
        return pat / np.median(pat[ny // 2 - 20:ny // 2 + 20, nx // 2 - 20:nx // 2 + 20])

    for i, (k, lab) in enumerate(rows):
        y = gy + i * pitch
        name_col(gx - 2, y + chh / 2, lab)
        for j, ch in enumerate(chans):
            x = gx + j * (cw + 2.2)
            if k == "__raw__":
                f.image(x, y, cw, chh, colormap(raw(ch), lo, hi))
                continue
            pat = absolute(k, ch)
            if pat is None:
                f.rect(x, y, cw, chh, fill="#f4f4f4", stroke="#dddddd", width=0.1)
                continue
            if NO_SPOT and k != "FathomScan" and "no AF" not in k:
                pat = np.where(_spot_cells(pat), np.nan, pat)
            ny, nx = pat.shape
            for a in range(ny):
                for b in range(nx):
                    val = pat[a, b]
                    col = "#dddddd" if not np.isfinite(val) else _hexrgb(colormap(np.array([val]), lo, hi)[0])
                    f.rect(x + b * cw / nx, y + a * chh / ny, cw / nx + 0.02, chh / ny + 0.02, fill=col)
            pass   # corner/centre value removed (5 Dec 2026, no printed numbers; values in the legend)
    bx = gx + 3 * (cw + 2.2) + 0.5
    hgt = (len(rows) - 1) * pitch + chh
    for q in range(40):
        v = lo + (hi - lo) * q / 39
        f.rect(bx, gy + hgt - (q + 1) * hgt / 40, 1.4, hgt / 40 + 0.02,
               fill=_hexrgb(colormap(np.array([v]), lo, hi)[0]))
    f.text(bx + 2.2, gy, f"{hi:.1f}", 6.0, DARK, valign="top")
    f.text(bx + 2.2, gy + hgt, f"{lo:.1f}", 6.0, DARK)
    f.text(bx + 2.4, gy + hgt / 2, "Brightness / centre", 6.0, DARK, align="center", valign="top", rotate=-90)

    # brightness against distance from the field centre, per channel: lines with 95% CIs
    radial = _jload("headtohead_radial.json") or {}
    if radial:
        edges = np.array(radial["bins_mm"])
        mids = 0.5 * (edges[:-1] + edges[1:])
        style = {"FathomScan": (BLUE, 0.6, None), "Micro-Manager + AF": ("#55606e", 0.45, None),
                 "Zaber Launcher + AF": ("#8a96a6", 0.45, (3, 2)), "Zaber Launcher, no AF": ("#b4bcc6", 0.45, (1, 1.5))}
        for j, ch in enumerate(chans):
            px = 102 + j * 27.0
            ax = f.axes(px, gy, 22, 34, (0, 2.0), (0.5, 1.3), xticks=[0, 1, 2], yticks=[0.6, 0.8, 1.0, 1.2],
                        size=6.0, grid=True, xlabel="From centre (mm)",
                        ylabel="Brightness / centre" if j == 0 else "")
            f.text(px + 11, gy - 1.5, f"{ch} nm", 6.0, DARK, align="center")
            off = []                                              # the HL04 spot, off the axis
            for k, _ in tools:
                d = radial["tools"].get(k, {}).get(ch)
                if not d:
                    continue
                col, wdt, dash = style.get(k, (OTHER, 0.45, None))
                med = np.array(d["median"], float)
                lo_, hi_ = np.array(d["ci_lo"], float), np.array(d["ci_hi"], float)
                ok = np.isfinite(med)
                if NO_SPOT:
                    ok[0] = False                                 # 0-0.25 mm: the spot's bin
                xs_, ys_ = mids[ok], np.clip(med[ok], 0.5, 1.3)
                ax.plot(list(xs_), list(ys_), col, wdt, dash)
                for xm, m, l1, h1 in zip(mids[ok], med[ok], lo_[ok], hi_[ok]):
                    if m > 1.3:
                        s = f"×{m:.1f}"
                        if s not in [o[1] for o in off]:
                            off.append((xm, s, col))
                        continue
                    f.line(ax.X(xm), ax.Y(max(l1, 0.5)), ax.X(xm), ax.Y(min(h1, 1.3)), col, 0.35)
                    f.circle(ax.X(xm), ax.Y(m), 0.32, fill=col)
            for q, (xm, s, col) in enumerate(off):
                f.text(ax.X(xm) + 2.2, ax.Y(1.3) + 0.2 + q * 2.4, s, 5.5, "#55606e", valign="top")
        lx, ly = 96.0, gy + 34 + 12.5
        for i, (k, lab) in enumerate(tools):
            col, wdt, dash = style.get(k, (OTHER, 0.45, None))
            x = lx + (i % 2) * 41
            yv = ly + (i // 2) * 3.4
            f.line(x, yv, x + 5, yv, col, wdt + 0.15, dash)
            f.text(x + 6, yv, lab.replace(chr(10), " "), 6.0, DARK, valign="middle")

    # ---- b: the same tissue from every tool (fig_h2h panel f)
    ftop = gy + (n - 1) * pitch + chh + 5.5
    ftop = max(ftop, gy + 34 + 12.5 + ((n + 1) // 2) * 3.4 + 3.5)   # below a's legend when a has fewer rows (5 Dec)
    f.label(0, ftop, "b")
    ex_p = HERE / "figures" / "assets" / "headtohead_examples.npz"
    if ex_p.exists():
        ex = np.load(ex_p)
        have = [(k, lab) for k, lab in TOOLS if f"{k}|385" in ex.files]
        x0 = 4.0
        # panels no wider than four across (5 Dec 2026: ED 6 shows three; spread over the width at the same size)
        wpanel = (176 - x0 - 2 * (max(len(have), 4) - 1)) / max(len(have), 4)
        step_ = (176 - x0 - wpanel) / max(len(have) - 1, 1) if len(have) < 4 else wpanel + 2
        for j, (k, lab) in enumerate(have):
            chs = [ex[f"{k}|{c}"].astype(np.float32) for c in ("568", "473", "385")]
            hgt_ = min(c.shape[0] for c in chs)
            wid = min(c.shape[1] for c in chs)
            rgb = []
            for c in chs:
                c = c[:hgt_, :wid]
                lo_ = np.percentile(c, 1)
                hi_ = max(np.percentile(c, 99.7), lo_ + (np.median(c) - lo_) / 0.35)
                rgb.append(np.clip((c - lo_) / max(hi_ - lo_, 1e-6), 0, 1))
            img = (np.dstack(rgb) * 255).astype(np.uint8)
            x = x0 + j * step_
            hp = wpanel * hgt_ / wid
            y = ftop + 5.5
            f.image(x, y, wpanel, hp, img)
            f.text(x + wpanel / 2, y - 1.3, lab.replace(chr(10), " "), 6.0, DARK, align="center")


ED9_SIZE = (180, 103)


# ====================================================================== ED8: the whole slide beside Launcher
# The computation of analysis/wholeslide_side_by_side.py (2 Oct 2026), unchanged, run once and kept in
# figures/v10/assets/ed8_wholeslide.npz; the page is drawn from that file.
WS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\wholeslide_2026-10-02")
ED8_CACHE = HERE / "figures" / "v10" / "assets" / "ed8_wholeslide.npz"
TW, TH = 2048, 1500
CHANNELS = ("385", "473", "568")
LEVELS = {"385": (20.0, 99.6, 0.95), "473": (20.0, 99.95, 0.55), "568": (20.0, 99.2, 1.0)}
DOF = 10.0
STEP = 8                 # overview sampling
INSET = 800              # inset size, full-resolution pixels (1.35 mm)
UPP = 1.6894             # um per pixel, both mosaics


def _ws_compute():
    import glob
    import re
    import sys

    import tifffile
    from scipy import ndimage

    sys.path.insert(0, r"C:\Users\USER\FathomScan")
    from fathomscan.mosaic import display_colour

    LAUNCH = WS / "launcher_ws"
    FS = Path(glob.glob(str(WS / "fathomscan_runs" / "ws_fs1" / "scans" / "scan_*" / "area1"))[0])

    def positions(path):
        out = {}
        for line in Path(path).read_text().splitlines():
            m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)\)", line.strip())
            if m:
                out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))
        return out

    def affine(stage, px):
        keys = sorted(stage)
        a = np.array([[stage[k][0], stage[k][1], 1.0] for k in keys])
        b = np.array([[px[k][0] + TW / 2, px[k][1] + TH / 2] for k in keys])
        m, *_ = np.linalg.lstsq(a, b, rcond=None)
        return m, float(np.abs(a @ m - b).max())

    def to_stage(m, x, y):
        return (np.array([x, y]) - m[2]) @ np.linalg.inv(m[:2])

    def to_px(m, X, Y):
        return np.array([X, Y, 1.0]) @ m

    L_recs = json.loads((LAUNCH / "tiles" / "records.json").read_text())
    L_stage = {(r["row"], r["col"]): (r["x"], r["y"]) for r in L_recs["records"] if r["channel"] == "385"}
    L_z = {(r["row"], r["col"]): r["z"] for r in L_recs["records"] if r["channel"] == "385"}
    L_skipped = {(s["row"], s["col"]) for s in L_recs["skipped"]}
    reg = positions(LAUNCH / "tiles" / "TileConfiguration_385.txt")
    mx, my = min(p[0] for p in reg.values()), min(p[1] for p in reg.values())
    L_pos = {k: (p[0] - mx, p[1] - my) for k, p in reg.items()}
    M_L, res_L = affine(L_stage, L_pos)
    L_img = {ch: tifffile.imread(str(LAUNCH / "fiji_stage" / f"ch{ch}" / "img_t1_z1_c1")) for ch in CHANNELS}
    LH = min(a.shape[0] for a in L_img.values())
    LW = min(a.shape[1] for a in L_img.values())
    L_img = {ch: a[:LH, :LW] for ch, a in L_img.items()}

    acq = json.loads((FS / "acquisition.json").read_text())
    F_stage = {(r["row"], r["col"]): (r["actual_x_um"], r["actual_y_um"]) for r in acq["records"]
               if r["channel"] == "385"}
    F_z = {(r["row"], r["col"]): r["actual_z_um"] for r in acq["records"] if r["channel"] == "385"}
    F_pos = positions(FS / "TileConfiguration_ch385.txt")
    M_F, res_F = affine(F_stage, F_pos)
    F_img = {ch: tifffile.memmap(str(FS / f"stitched_ch{ch}.tif")) for ch in CHANNELS}
    H, W = F_img["385"].shape
    truth = {(t["row"], t["col"]): t for t in json.loads((WS / "truth_ws_385.json").read_text())["fields"]}

    def focus_errors(z):
        out = {}
        for k, v in z.items():
            t = truth.get(k)
            ok = t is not None and not t["edge"]["brenner"] and t["contrast"]["brenner"] >= 1.2
            out[k] = v - t["best"]["brenner"] if ok else None
        return out

    L_err, F_err = focus_errors(L_z), focus_errors(F_z)

    def window(a, ya, yb, xa, xb, step=1):
        out = np.zeros(((yb - ya + step - 1) // step, (xb - xa + step - 1) // step), np.float32)
        sy, sx = max(0, -ya), max(0, -xa)
        sy, sx = -(-sy // step) * step, -(-sx // step) * step
        part = np.asarray(a[ya + sy:yb:step, xa + sx:xb:step], np.float32)
        out[sy // step:sy // step + part.shape[0], sx // step:sx // step + part.shape[1]] = part
        return out

    def highpass(a, valid):
        v = np.log1p(np.maximum(a, 0))
        v = v - ndimage.gaussian_filter(v, 6)
        v[~valid] = 0
        return v

    def phase_shift(a, b):
        win = np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1]))
        fa, fb = np.fft.fft2(a * win), np.fft.fft2(b * win)
        r = fa * np.conj(fb)
        c = np.real(np.fft.ifft2(r / np.maximum(np.abs(r), 1e-9)))
        i = np.unravel_index(np.argmax(c), c.shape)
        s = [i[d] if i[d] <= c.shape[d] // 2 else i[d] - c.shape[d] for d in (0, 1)]
        return s, float(c.max() / c.std())

    ox, oy = (int(round(v)) for v in to_px(M_F, *to_stage(M_L, 0.0, 0.0)))
    Fo = {ch: window(a, 0, H, 0, W, STEP) for ch, a in F_img.items()}
    for _ in range(2):
        Lo = {ch: window(a, -oy, H - oy, -ox, W - ox, STEP) for ch, a in L_img.items()}
        valid = Lo["385"] > 0
        s, snr = phase_shift(highpass(Lo["385"], valid), highpass(Fo["385"], valid))
        ox, oy = ox - s[1] * STEP, oy - s[0] * STEP
    Lo = {ch: window(a, -oy, H - oy, -ox, W - ox, STEP) for ch, a in L_img.items()}
    L_valid = Lo["385"] > 0

    def levels_of(parts):
        out = {}
        for ch, a in parts.items():
            tissue = a[a > 0]
            lo_p, hi_p, w = LEVELS[ch]
            out[ch] = (float(np.percentile(tissue, lo_p)), float(np.percentile(tissue, hi_p)), w)
        return out

    def merge(parts, levels):
        rgb = None
        for i, (ch, a) in enumerate(parts.items()):
            lo, hi, w = levels[ch]
            v = np.clip((a - lo) / max(hi - lo, 1.0), 0.0, 1.0) * w
            part = v[..., None] * (np.asarray(display_colour(ch, i), np.float32) / 255.0)
            rgb = part if rgb is None else rgb + part
        return (np.clip(rgb, 0, 1) * 255).astype(np.uint8)

    def turn(a):
        return np.ascontiguousarray(np.rot90(a, -1))

    def matched(levels, f_parts, l_parts, valid):
        out = {}
        for ch in CHANNELS:
            fp = f_parts[ch][(f_parts[ch] > 0) & valid]
            g = l_parts[ch][(l_parts[ch] > 0) & valid]
            f20, f90 = np.percentile(fp, [20, 90])
            l20, l90 = np.percentile(g, [20, 90])
            lo, hi, w = levels[ch]
            k = (l90 - l20) / max(f90 - f20, 1.0)
            out[ch] = (l20 + (lo - f20) * k, l20 + (hi - f20) * k, w)
        return out

    lev_F = levels_of(Fo)
    lev_L = matched(lev_F, Fo, Lo, L_valid)
    ov_F, ov_L = turn(merge(Fo, lev_F)), turn(merge(Lo, lev_L))

    both = {k: v for k, v in L_err.items() if v is not None and F_err.get(k) is not None}
    worst = max(both, key=lambda k: abs(both[k]))
    best = min(both, key=lambda k: abs(both[k]))

    def richest(field):
        px, py = (int(round(v)) for v in F_pos[field])
        xa, xb, ya, yb = px + 200, px + TW - 200 - INSET, py + 150, py + TH - 150 - INSET
        sub = np.asarray(F_img["385"][ya:yb + INSET:4, xa:xb + INSET:4], np.float32)
        e = ndimage.uniform_filter(highpass(sub, np.ones_like(sub, bool)) ** 2, INSET // 4)
        e = e[INSET // 8:INSET // 8 + (yb - ya) // 4 + 1, INSET // 8:INSET // 8 + (xb - xa) // 4 + 1]
        iy, ix = np.unravel_index(np.argmax(e), e.shape)
        return int(ya + iy * 4 + INSET // 2), int(xa + ix * 4 + INSET // 2)

    def cut(img, cy, cx, oy_=0, ox_=0, n=INSET):
        return {ch: window(a, cy - oy_ - n // 2, cy - oy_ + n // 2, cx - ox_ - n // 2, cx - ox_ + n // 2)
                for ch, a in img.items()}

    out = {"ov_F": ov_F, "ov_L": ov_L}
    insets = []
    for letter, k in (("c", worst), ("d", best)):
        cy, cx = richest(k)
        fc, lc = cut(F_img, cy, cx), cut(L_img, cy, cx, oy, ox)
        keep = lc["385"] > 0
        s, snr = phase_shift(highpass(fc["385"], np.ones_like(keep)), highpass(lc["385"], keep))
        if max(map(abs, s)) <= 40 and snr > 8:
            fc = cut(F_img, cy + s[0], cx + s[1])
        out[f"inset_{letter}_F"] = turn(merge(fc, lev_F))
        out[f"inset_{letter}_L"] = turn(merge(lc, lev_L))
        insets.append({"letter": letter, "field": list(k), "centre": [cy, cx],
                       "F_err": F_err[k], "L_err": L_err[k]})

    def summary(err_map):
        e = np.array([abs(v) for v in err_map.values() if v is not None])
        return {"scored": len(e), "median_um": float(np.median(e)), "within": int(np.sum(e <= DOF))}

    fields = []
    for k, (px, py) in F_pos.items():
        fields.append({"row": k[0], "col": k[1], "cx": (px + TW / 2) / STEP, "cy": (py + TH / 2) / STEP,
                       "F_err": F_err.get(k), "L_err": L_err.get(k), "L_imaged": k in L_z,
                       "L_skipped": k in L_skipped})
    meta = {"H": int(H), "W": int(W), "fields": fields, "insets": insets,
            "F_imaged": len(F_z), "L_imaged": len(L_z), "L_skipped": len(L_skipped),
            "F_summary": summary(F_err), "L_summary": summary(L_err),
            "F_on_L_summary": summary({k: F_err.get(k) for k in L_err}),
            "L_acq_s": float(L_recs["seconds"]), "L_wall_s": float(L_recs["wall_s_this_call"]),
            "L_runs": int(L_recs["runs"]), "affine_residual_px": [res_L, res_F]}
    out["meta"] = np.array(json.dumps(meta))
    ED8_CACHE.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(ED8_CACHE, **out)


ELIM = 50
DIVERGING = ["#2166ac", "#67a9cf", "#d1e5f0", "#f7f7f7", "#fddbc7", "#ef8a62", "#b2182b"]
_WS = {}


def _ws():
    if not _WS:
        if not ED8_CACHE.exists():
            _ws_compute()
        z = np.load(ED8_CACHE)
        _WS.update({k: z[k] for k in z.files if k != "meta"})
        _WS["meta"] = json.loads(str(z["meta"]))
    return _WS


ED8_PW = 174.0
ED8_IW = 41.0
ED8_SIZE = (180, 244.3)          # ed8_size() for the 2 Oct overview


def ed8_size():
    ws = _ws()
    hv, wv = ws["ov_F"].shape[:2]
    ph = ED8_PW * hv / wv
    return 180, round(7.0 + ph + 8.5 + ph + 9.0 + ED8_IW + 1.0, 1)


def ed8(f):
    ws = _ws()
    meta = ws["meta"]
    PW = ED8_PW
    hv, wv = ws["ov_F"].shape[:2]
    PH = PW * hv / wv
    MM = PW / wv                                  # page mm per overview px
    H_UN = meta["H"] / STEP
    x0 = 3.0

    def page(cx, cy):
        """Unturned overview px -> turned page offsets (mm) inside a panel."""
        return (H_UN - 1 - cy) * MM, cx * MM

    def chip(x, y, s, colour):
        """A sample of a field's number, as on the image; returns its width."""
        wtxt = f.text_width(s, 5.0, bold=True)
        f.rect(x, y - 1.25, wtxt + 0.9, 2.5, fill="#000000", alpha=0.75, radius=0.4)
        f.text(x + 0.45 + wtxt / 2, y, s, 5.0, colour, bold=True, align="center", valign="middle")
        return wtxt + 0.9

    def key(y, with_skip):
        """Colour key at the right of a panel's title line."""
        # 5 Dec 2026: no printed numbers - each field a dot coloured by its signed error (clipped at ±ELIM µm)
        x = x0 + PW
        if with_skip:
            lab = "Skipped (autofocus fault)"
            x -= f.text_width(lab, 6.0)
            f.text(x, y, lab, 6.0, DARK, valign="middle")
            x -= 3.6
            f.rect(x, y - 1.3, 2.6, 2.6, fill="#000000", stroke="#777777", width=0.25, dash=(2, 2))
            f.text(x + 1.3, y, "×", 5.0, "#aaaaaa", align="center", valign="middle")
            x -= 6.0
        bw, bh = 22.0, 1.6
        x -= bw + 6.0
        for k in range(60):
            v = -ELIM + 2 * ELIM * (k + 0.5) / 60
            f.rect(x + k * bw / 60, y - bh / 2 - 0.6, bw / 60 + 0.02, bh, fill=_hexrgb(colormap(np.array([v]), -ELIM, ELIM, DIVERGING)[0]))
        for t in (-ELIM, 0, ELIM):
            tx_ = x + (t + ELIM) / (2 * ELIM) * bw
            f.text(tx_, y + 2.3, (f"{t:+d}" if t else "0").replace("-", "−"), 5.0, DARK, align="center", valign="middle")
        f.text(x - 1.5, y - 0.6, "Focus error (µm)", 6.0, INK2, align="right", valign="middle")

    tops = (7.0, 7.0 + PH + 8.5)
    panels = [("a", "FathomScan", ws["ov_F"], "F_err", False),
              ("b", "Zaber Launcher + Fiji", ws["ov_L"], "L_err", True)]
    for (letter, name, ov, ek, launcher), top in zip(panels, tops):
        f.label(0, top - 6.0, letter)
        f.text(x0 + 1.5, top - 3.0, name, 7.0, DARK, valign="middle")
        key(top - 3.0, launcher)
        f.image(x0, top, PW, PH, ov)
        for ins in meta["insets"]:
            cy, cx = ins["centre"]
            bx, by = page((cx + INSET / 2) / STEP, (cy + INSET / 2) / STEP)
            side = INSET / STEP * MM
            f.rect(x0 + bx, top + by - side, side, side, stroke="#ffffff", width=0.35)
            f.text(x0 + bx - 0.6, top + by - side + 1.2, ins["letter"], 6.0, "#ffffff", bold=True, align="right",
                   valign="middle")
        for fl in meta["fields"]:
            tx, ty = page(fl["cx"], fl["cy"])
            tx, ty = x0 + tx, top + ty
            if launcher and fl["L_skipped"]:
                hw, hh = TH / 2 / STEP * MM * 0.93, TW / 2 / STEP * MM * 0.93
                f.rect(tx - hw, ty - hh, 2 * hw, 2 * hh, stroke="#777777", width=0.25, dash=(2, 2))
                f.text(tx, ty, "×", 5.0, "#888888", align="center", valign="middle")
                continue
            e = fl[ek]
            if e is None:
                continue
            f.circle(tx, ty, 1.0, fill=_hexrgb(colormap(np.array([e]), -ELIM, ELIM, DIVERGING)[0]), stroke="#000000",
                     width=0.3)
        f.scalebar(x0 + PW - 2.0, top + PH - 2.5, 5000 / (STEP * UPP) * MM, "5 mm", size=6.0)

    iy = tops[1] + PH + 3.0
    iw, gap = ED8_IW, 2.0
    titles = {"c": "Launcher field furthest from focus", "d": "Launcher field nearest focus"}
    for j, ins in enumerate(meta["insets"]):
        lx = x0 + j * (2 * iw + gap + 6.0)
        f.label(lx - 3.0, iy, ins["letter"])
        f.text(lx + 1.5, iy + 3.0, titles[ins["letter"]], 7.0, DARK, valign="middle")
        for i, (img, nm, e) in enumerate(((ws[f"inset_{ins['letter']}_F"], "FathomScan", ins["F_err"]),
                                          (ws[f"inset_{ins['letter']}_L"], "Launcher", ins["L_err"]))):
            left = lx + i * (iw + gap)
            f.image(left, iy + 6.0, iw, iw, img)
            s = nm                                    # the two errors go to the legend (5 Dec 2026)
            wtxt = f.text_width(s, 6.0, bold=True)
            f.rect(left + 0.8, iy + 6.8, wtxt + 1.6, 3.2, fill="#000000", alpha=0.6, radius=0.5)
            f.text(left + 1.6, iy + 8.4, s, 6.0, "#ffffff", bold=True, valign="middle")
        f.scalebar(lx + iw - 1.5, iy + 6.0 + iw - 2.0, 200 / UPP * iw / INSET, "200 µm", size=6.0)



# ====================================================================== ED3a (draft 12): ablation with brackets
def ablation_panel(f, x0=0.0, y0=0.0):
    """ED 3a, 5 Dec 2026: the four rows that change a field (the three that change none are left out), drawn
    natively with no printed numbers. Fields in focus with 95% bootstrap CI over fields; focus time per field with
    its 95% CI; brackets from the full controller to each ablation: exact McNemar (fields in focus) and Wilcoxon
    signed-rank (paired focus time per field). Values go to the legend."""
    ab = [r for i, r in enumerate(load("focus_ablation.json")["rows"])
          if i == 0 or r["vs_full"]["lost"] + r["vs_full"]["gained"] > 0]
    n, pitch = len(ab), 4.8
    ya = y0 + 7.0
    ax = f.axes(x0 + 30, ya, 30, pitch * n, (50, 100), (0, n), xticks=[50, 75, 100], yticks=[],
                xlabel="Fields in focus (%)", size=6.0)
    ax2 = f.axes(x0 + 82, ya, 26, pitch * n, (0, 0.3), (0, n), xticks=[0, 0.1, 0.2, 0.3], yticks=[],
                 xlabel="Focus time per field (s)", size=6.0)

    def stars(p):
        return "****" if p < 1e-4 else "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"

    def brackets(xb, key):
        ytop = ax.Y(n - 0.5)
        for lev, (i, r) in enumerate(list(enumerate(ab))[1:]):
            xl = xb + 5.0 * lev
            yb = ax.Y(n - 0.5 - i)
            f.line(xl - 0.8, ytop, xl, ytop, DARK, 0.25)
            f.line(xl, ytop, xl, yb, DARK, 0.25)
            f.line(xl - 0.8, yb, xl, yb, DARK, 0.25)
            st_ = stars(r["vs_full"][key])
            f.text(xl + 0.5, (ytop + yb) / 2 + (0.0 if st_ == "ns" else 0.9), st_, 6.0, DARK, align="left",
                   valign="middle")

    for i, r in enumerate(ab):
        yc = n - 0.5 - i
        col = BLUE if i == 0 else (VERMILLION if r["within_dof"] < ab[0]["within_dof"] - 0.02 else GREY)
        name = r["ablation"][0].upper() + r["ablation"][1:]
        f.text(x0 + 28.5, ax.Y(yc), name, 6.0, DARK, align="right", valign="middle")
        lo, hi = r["within_dof_ci"]
        f.line(ax.X(100 * lo), ax.Y(yc), ax.X(100 * hi), ax.Y(yc), col, 0.45)
        f.circle(ax.X(100 * r["within_dof"]), ax.Y(yc), 0.75, fill=col)
        f.rect(ax2.x, ax2.Y(yc + 0.3), ax2.X(r["focus_s_per_field"]) - ax2.x, ax2.Y(yc - 0.3) - ax2.Y(yc + 0.3),
               fill=col, alpha=0.8)
        tlo, thi = r["focus_s_ci"]
        f.line(ax2.X(tlo), ax.Y(yc), ax2.X(thi), ax.Y(yc), DARK, 0.3)
        for xx in (tlo, thi):
            f.line(ax2.X(xx), ax.Y(yc) - 0.6, ax2.X(xx), ax.Y(yc) + 0.6, DARK, 0.3)
    brackets(ax.X(100) + 2.0, "mcnemar_p")
    brackets(ax2.X(0.3) + 2.0, "time_wilcoxon_p")
    return ax2.X(0.3) + 2.0 + 5.0 * (n - 2) + 4.0
