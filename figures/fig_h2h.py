"""The three tools on one whole slide, 3 October 2026: time, focus, seams and flatness.

Imported by make_figures.py. Reads analysis/headtohead_summary.json (time and focus per
run), analysis/headtohead_seams.json (seam placement against seam-straddling reference
frames), analysis/headtohead_flat.json (each tool's image over FathomScan's, block by block)
and figures/assets/headtohead_examples.{npz,json} (the same tissue from every tool).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from figlib import BLUE, DARK, GREEN, GREY, ORANGE, SKY, VERMILLION, colormap

HERE = Path(__file__).resolve().parent
DOF = 10.0
TOOLS = [("FathomScan", "FathomScan"), ("Micro-Manager + AF", "Micro-Manager\n+ HL04 autofocus"),
         ("Zaber Launcher + AF", "Zaber Launcher\n+ HL04 autofocus"),
         ("Zaber Launcher, no AF", "Zaber Launcher,\none focus height")]
OTHER = "#8a96a6"
FIJI_C = "#c3b1dc"     # Fiji stitching under NONUM (light purple: no amber beside the salmon restarts)
HIST_W = 44.0          # width of panel b's histograms; draft 9's Fig. 3i narrows it for its brackets
NUM_X = 179.0          # right edge of panel b's numbers; draft 9's Fig. 3i moves them left of its brackets


NONUM = False         # True (draft 12, 5 Dec 2026): no printed numbers; run dots in a, median + CI dots in b
NOTES = True          # False: no in-figure notes (draft 10, in the legend instead)

def _hexrgb(rgb):
    return "#%02x%02x%02x" % tuple(int(v) for v in rgb)


def _load(name):
    p = HERE / "analysis" / name
    return json.loads(p.read_text()) if p.exists() else None


def _mmss(s):
    return f"{int(s // 60)}:{int(round(s % 60)):02d}"


MODE_KEYS = [("FathomScan, trust (default)", "trust"), ("FathomScan, verify every field", "verify every field"),
             ("FathomScan, full sweep every field", "full sweep every field")]


def tool_minutes(rs):
    """Start to stitched images, minutes, median over a tool's runs (Fiji and restarts included)."""
    out = []
    for r in rs:
        t = r["time"]
        if t.get("to_files_s"):
            out.append(t["to_files_s"])
        else:
            wall = t.get("wall_s") or t["acquisition_s"] or 0
            out.append(max(wall, t["acquisition_s"] or 0) + (t.get("fiji_s") or 0))
    return float(np.median(out)) / 60.0


def speed_accuracy(f, x, y, w, h, summ, runs):
    """Time to stitched images against median |focus error| (fields with tissue), log-log."""
    st = summ.get("tools", {})
    ax = f.axes(x, y, w, h, (1, 40), (1, 100), xticks=[1, 2, 5, 10, 20], yticks=[1, 2, 5, 10, 20, 50, 100],
                xlog=True, ylog=True, xlabel="Time to stitched images (min)",
                ylabel="median |focus error| (µm)", size=5.0, grid=True)
    pts = []
    for key, lab in MODE_KEYS:
        if key in st and key in runs:
            pts.append((tool_minutes(runs[key]), st[key]["median_abs_um"], st[key]["median_abs_ci"], lab, BLUE))
    if len(pts) > 1:
        ax.plot([p[0] for p in sorted(pts)], [p[1] for p in sorted(pts)], BLUE, 0.35)
    for k, lab in (("Micro-Manager + AF", "Micro-Manager + AF"), ("Zaber Launcher + AF", "Launcher + AF"),
                   ("Zaber Launcher, no AF", "Launcher, one height")):
        if k in st and k in runs:
            pts.append((tool_minutes(runs[k]), st[k]["median_abs_um"], st[k]["median_abs_ci"], lab, OTHER))
    nudge = {"trust": (-1.4, 0.0, "right"), "verify every field": (0.8, 2.9, "left"),
             "full sweep every field": (1.3, 0.0, "left")}
    for tx, my, ci, lab, col in pts:
        f.line(ax.X(tx), ax.Y(ci[0]), ax.X(tx), ax.Y(ci[1]), col, 0.4)
        f.circle(ax.X(tx), ax.Y(my), 0.75, fill=col)
        dx, dy, al = nudge.get(lab, (1.3, 0.0, "left"))
        f.text(ax.X(tx) + dx, ax.Y(my) + dy, lab, 5.0, DARK if col == BLUE else "#555555", valign="middle",
               align=al)



def fig_h2h(f):
    summ = _load("headtohead_summary.json") or {"runs": []}
    seams = _load("headtohead_seams.json") or {}
    flat = (_load("headtohead_flat.json") or {}).get("tools", {})
    runs = {}
    for r in summ["runs"]:
        runs.setdefault(r["tool"], []).append(r)
    tools = [(k, lab) for k, lab in TOOLS if k in runs]
    n = len(tools)
    rowh = 7.2

    def name_col(x, yc, lab):
        lines = lab.split("\n")
        for i, s in enumerate(lines):
            f.text(x, yc + (i - (len(lines) - 1) / 2) * 2.3, s, 5.0, DARK, align="right", valign="middle")

    # ---- a: time from Start to stitched images
    f.label(0, 0, "a")
    if NOTES:
        f.text(4, 3.4, "Same slide, same 168 fields, 3 channels (504 images)", 5.0, "#555555")
    tot = {}
    for k, _ in tools:
        rs = runs[k]
        t = [r["time"] for r in rs]
        acq = float(np.median([x["acquisition_s"] or 0 for x in t]))
        # only Launcher with autofocus restarts (one run per row segment, a faulting field skipped)
        wall = (float(np.median([x.get("wall_s") or 0 for x in t])) if k == "Zaber Launcher + AF" else acq)
        stitch = float(np.median([x.get("stitch_s") or 0 for x in t]))
        fiji = float(np.median([x.get("fiji_s") or 0 for x in t]))
        tot[k] = (acq, max(wall, acq), stitch, fiji, [x.get("to_files_s") for x in t])
    xmax_s = max(v[1] + v[2] + v[3] for v in tot.values())
    xmax = 5 * int(xmax_s / 60 / 5 + 1)
    ax = f.axes(30, 7, 50, rowh * n, (0, xmax), (0, n), xticks=list(range(0, xmax + 1, 5 if xmax <= 30 else 10)),
                xlabel="Time to stitched images (min)", size=5.2)
    for i, (k, lab) in enumerate(tools):
        yc = ax.Y(n - 0.5 - i)
        acq, wall, stitch, fiji, each = tot[k]
        col = BLUE if k == "FathomScan" else OTHER
        ax.hbar(yc, 0, acq / 60, 5.0, col)
        end = acq
        if wall > acq + 1:                                      # restarts after autofocus faults
            ax.hbar(yc, acq / 60, wall / 60, 5.0, "#e8a08a")
            end = wall
        if stitch:
            ax.hbar(yc, end / 60, (end + stitch) / 60, 5.0, SKY if NONUM else ORANGE)
            end += stitch
        if fiji:
            ax.hbar(yc, end / 60, (end + fiji) / 60, 5.0, FIJI_C if NONUM else "#f3c77a")
            end += fiji
        name_col(29, yc, lab)
        if not NONUM:
            f.text(ax.X(end / 60) + 1, yc, _mmss(end), 5.2, DARK, valign="middle", bold=True)
        elif len(rs_ := runs[k]) > 1:                      # each run's own total, as a dot on the bar's end
            for jj, r_ in enumerate(rs_):
                t_ = r_["time"]
                tt = (max(t_.get("wall_s") or 0, t_["acquisition_s"] or 0) if k == "Zaber Launcher + AF"
                      else (t_["acquisition_s"] or 0)) + (t_.get("stitch_s") or 0) + (t_.get("fiji_s") or 0)
                f.circle(ax.X(tt / 60), yc + (jj - (len(rs_) - 1) / 2) * 0.7, 0.42, fill=DARK)
    ly = ax.y + ax.h + 9.0
    for lx, col, lab in ((30, BLUE, "imaging"), (45, "#e8a08a", "restarts"),
                         (60, SKY if NONUM else ORANGE, "stitched files"),
                         (30, FIJI_C if NONUM else "#f3c77a", "Fiji stitching")):
        yy = ly if lab != "Fiji stitching" else ly + 3.2
        f.rect(lx, yy - 1.6, 3, 2, fill=col)
        f.text(lx + 4, yy, lab, 5.0)

    # ---- b: focus error per field, as a distribution (fields with tissue; a tool's runs pooled)
    f.label(92, 0, "b")
    stats = summ.get("tools", {})
    X0, X1, BIN = -180.0, 140.0, 5.0
    edges = np.arange(X0, X1 + BIN, BIN)
    hh = rowh - 1.6                                        # one small histogram per tool
    if NONUM:                                              # medians with 95% CI on a log axis, right of the histograms
        mx = f.axes(NUM_X - 17.0, 7, 16.0, (n - 1) * rowh + hh, (1, 100), (0, 1), xlog=True, size=5.0, frame="B",
                    xticks=[1, 10, 100], xticklabels=["1", "10", "100"], xlabel="Median |error| (µm)")
        f.line(mx.x, mx.y + mx.h, mx.x + mx.w, mx.y + mx.h, DARK, 0.3)
    else:
        f.text(NUM_X, 4.6, "Median |error|", 5.0, "#555555", align="right")
    for i, (k, lab) in enumerate(tools):
        st = stats.get(k)
        if not st:
            continue
        y = 7 + i * rowh
        ax = f.axes(120, y, HIST_W, hh, (X0, X1), (0, 1.0), size=5.0, frame="L",
                    xticks=[-150, -100, -50, 0, 50, 100] if i == n - 1 else (),
                    xlabel="Focus error (µm)" if i == n - 1 else "")
        ax.vband(-DOF, DOF, GREEN, 0.16)
        v = np.clip(np.array(st["signed_um"], float), X0 + 0.01, X1 - 0.01)   # beyond the axis: end bins
        h, _ = np.histogram(v, edges)
        frac = h / max(len(v), 1)
        top_ = max(frac.max(), 1e-6)
        for b0, fr in zip(edges[:-1], frac):
            if fr > 0:
                f.rect(ax.X(b0), ax.Y(fr / top_), ax.X(b0 + BIN) - ax.X(b0), ax.Y(0) - ax.Y(fr / top_),
                       fill=BLUE if k == "FathomScan" else OTHER)
        if not NONUM:      # 5 Dec 2026: no printed tops; each histogram scaled to its tallest bin (values in the legend)
            f.text(ax.x - 0.6, ax.Y(1.0), f"{100 * top_:.0f}%", 5.0, "#666666", align="right", valign="middle")
        name_col(116, y + hh / 2, lab)
        lo, hi = st["median_abs_ci"]
        if NONUM:
            yc_ = y + hh / 2
            col_ = BLUE if k == "FathomScan" else OTHER
            f.line(mx.X(lo), yc_, mx.X(hi), yc_, col_, 0.45)
            f.circle(mx.X(st["median_abs_um"]), yc_, 0.75, fill=col_)
            continue
        f.text(NUM_X, y + hh / 2 - 1.2, f"{st['median_abs_um']:.1f} µm", 5.2, DARK, bold=True, align="right", valign="middle")
        f.text(NUM_X, y + hh / 2 + 1.5, f"[{lo:.1f}–{hi:.1f}]" + (f"; mean {st['mean_abs_um']:.1f}" if NOTES else ""), 5.0, "#666666",
               align="right", valign="middle")
        if k == "Zaber Launcher + AF":
            f.text(ax.x + ax.w, y + 0.8, f"{runs[k][0]['imaged']}/168 imaged", 5.0, "#666666", align="right")

    # ---- c: speed against accuracy - every tool, and FathomScan's three focus modes
    top = 54
    f.label(0, top, "c")
    speed_accuracy(f, 14, top + 5, 60, 38, summ, runs)

    # ---- d: seam placement as delivered (against seam-straddling reference frames)
    f.label(92, top, "d")
    f.text(179, top + 4.6, "median", 5.0, "#555555", align="right")
    edges = 10 ** np.arange(-1.25, 1.76, 0.25)
    for i, (k, lab) in enumerate(tools):
        y = top + 7 + i * rowh
        ax = f.axes(120, y, 44, hh, (0.05, 60), (0, 1.0), size=5.0, frame="L", xlog=True,
                    xticks=[0.1, 1, 10] if i == n - 1 else (), xticklabels=["0.1", "1", "10"],
                    xlabel="seam placement error (µm)" if i == n - 1 else "")
        ax.vband(0.05, 1.69, GREEN, 0.12)                    # within one pixel
        name_col(116, y + hh / 2, lab)
        sm = seams.get(k)
        if not sm or not sm["errors_um"]:
            f.text(ax.X(1), y + hh / 2, "not scored", 5.0, "#666666", valign="middle")
            continue
        v = np.clip(np.array(sm["errors_um"], float), 0.0565, 56)
        hcount, _ = np.histogram(v, edges)
        frac = hcount / max(len(v), 1)
        top_ = max(frac.max(), 1e-6)
        for b0, b1, fr in zip(edges[:-1], edges[1:], frac):
            if fr > 0:
                f.rect(ax.X(b0), ax.Y(fr / top_), ax.X(b1) - ax.X(b0), ax.Y(0) - ax.Y(fr / top_),
                       fill=BLUE if k == "FathomScan" else OTHER)
        if not NONUM:      # 5 Dec 2026: no printed tops; each histogram scaled to its tallest bin (values in the legend)
            f.text(ax.x - 0.6, ax.Y(1.0), f"{100 * top_:.0f}%", 5.0, "#666666", align="right", valign="middle")
        f.text(179, y + hh / 2 - 1.2, f"{float(np.median(v)):.2f} µm", 5.2, DARK, bold=True, align="right",
               valign="middle")
        f.text(179, y + hh / 2 + 1.5, f"{sm['scored']}/{sm['seams']} seams", 5.0, "#666666", align="right",
               valign="middle")

    # ---- e: brightness across a field, absolute. FathomScan: two of its scans on shifted field grids
    # (headtohead_flat_self.json; the specimen cancels). The others: their image over FathomScan's at the
    # same tissue (headtohead_flat.json) times FathomScan's own pattern.
    flat_self = _load("headtohead_flat_self.json") or {}
    etop = 108
    f.label(0, etop, "e")
    chans = ("385", "473", "568")
    cw, chh = 13.0, 9.75
    lo, hi = 0.4, 1.2
    for j, ch in enumerate(chans):
        f.text(29 + j * (cw + 2.2) + cw / 2, etop + 3.0, f"{ch} nm", 5.0, DARK, align="center")

    def absolute(k, ch):
        # The others' ratios are to fs_1, so its pattern (the morning's references) makes them
        # absolute; FathomScan itself is shown as it is now ("current": the references installed
        # after the 473-nm fix, flatA_2 over flatB_2), when that has been measured.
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

    ccs = {}
    for i, (k, lab) in enumerate(tools):
        y = etop + 5 + i * (chh + 3.6)
        name_col(27, y + chh / 2, lab)
        for j, ch in enumerate(chans):
            x = 29 + j * (cw + 2.2)
            pat = absolute(k, ch)
            if pat is None:
                f.rect(x, y, cw, chh, fill="#f4f4f4", stroke="#dddddd", width=0.1)
                continue
            ny, nx = pat.shape
            for a in range(ny):
                for b in range(nx):
                    val = pat[a, b]
                    col = "#dddddd" if not np.isfinite(val) else _hexrgb(colormap(np.array([val]), lo, hi)[0])
                    f.rect(x + b * cw / nx, y + a * chh / ny, cw / nx + 0.02, chh / ny + 0.02, fill=col)
            ccs[(k, ch)] = corner_centre(pat)
            f.text(x + cw / 2, y + chh + 1.3, f"{ccs[(k, ch)]:.2f}", 5.0, DARK, align="center")
    bx = 29 + 3 * (cw + 2.2) + 0.5
    hgt = n * (chh + 3.6) - 3.6
    for q in range(40):
        v = lo + (hi - lo) * q / 39
        f.rect(bx, etop + 5 + hgt - (q + 1) * hgt / 40, 1.4, hgt / 40 + 0.02,
               fill=_hexrgb(colormap(np.array([v]), lo, hi)[0]))
    f.text(bx + 2.2, etop + 5.5, f"{hi:.1f}", 5.0, DARK, valign="top")
    f.text(bx + 2.2, etop + 5 + hgt, f"{lo:.1f}", 5.0, DARK)
    f.text(bx + 2.2, etop + 5 + hgt / 2 - 1.2, "brightness", 5.0, "#555555", valign="middle")
    f.text(bx + 2.2, etop + 5 + hgt / 2 + 1.2, "vs centre", 5.0, "#555555", valign="middle")
    # brightness against distance from the field centre, per channel: lines with 95% CIs
    radial = _load("headtohead_radial.json") or {}
    if radial:
        edges = np.array(radial["bins_mm"])
        mids = 0.5 * (edges[:-1] + edges[1:])
        style = {"FathomScan": (BLUE, 0.6, None), "Micro-Manager + AF": ("#55606e", 0.45, None),
                 "Zaber Launcher + AF": ("#8a96a6", 0.45, (3, 2)), "Zaber Launcher, no AF": ("#b4bcc6", 0.45, (1, 1.5))}
        for j, ch in enumerate(chans):
            px = 100 + j * 27.5
            ax = f.axes(px, etop + 7, 22, 34, (0, 2.0), (0.5, 1.3), xticks=[0, 1, 2], yticks=[0.6, 0.8, 1.0, 1.2],
                        size=5.0, grid=True, xlabel="from centre (mm)",
                        ylabel="brightness / centre" if j == 0 else "")
            f.text(px + 11, etop + 4.6, f"{ch} nm", 5.0, DARK, align="center")
            for k, _ in tools:
                d = radial["tools"].get(k, {}).get(ch)
                if not d:
                    continue
                col, wdt, dash = style.get(k, (OTHER, 0.45, None))
                med = np.array(d["median"], float)
                lo_, hi_ = np.array(d["ci_lo"], float), np.array(d["ci_hi"], float)
                ok = np.isfinite(med)
                xs_, ys_ = mids[ok], np.clip(med[ok], 0.5, 1.3)
                ax.plot(list(xs_), list(ys_), col, wdt, dash)
                for xm, m, l1, h1 in zip(mids[ok], med[ok], lo_[ok], hi_[ok]):
                    if m > 1.3:                                   # the HL04 spot, off the axis
                        f.text(ax.X(xm) + 0.8, ax.Y(1.3) + 0.6, f"×{m:.1f}", 5.0, col, valign="top")
                        continue
                    f.line(ax.X(xm), ax.Y(max(l1, 0.5)), ax.X(xm), ax.Y(min(h1, 1.3)), col, 0.35)
                    f.circle(ax.X(xm), ax.Y(m), 0.32, fill=col)
        lx, ly = 100, etop + 51
        for i, (k, lab) in enumerate(tools):
            col, wdt, dash = style.get(k, (OTHER, 0.45, None))
            x = lx + (i % 2) * 40
            yv = ly + (i // 2) * 3.2
            f.line(x, yv, x + 5, yv, col, wdt + 0.15, dash)
            f.text(x + 6, yv, lab.replace(chr(10), " "), 5.0, DARK, valign="middle")
        f.text(lx, ly + 7.4, "×: the HL04 spot at the field centre (laser on during the exposures)", 5.0, "#555555",
               valign="middle")

    # ---- f: the same tissue from every tool (2.4 x 1.8 mm where four fields meet)
    ftop = etop + 5 + n * (chh + 3.6) + 6
    f.label(0, ftop - 3, "f")
    ex_p = HERE / "figures" / "assets" / "headtohead_examples.npz"
    if ex_p.exists():
        ex = np.load(ex_p)
        have = [(k, lab) for k, lab in TOOLS if f"{k}|385" in ex.files]
        wpanel = (176 - 2 * (max(len(have), 1) - 1)) / max(len(have), 1)
        for j, (k, lab) in enumerate(have):
            chs = [ex[f"{k}|{c}"].astype(np.float32) for c in ("568", "473", "385")]
            hgt_ = min(c.shape[0] for c in chs)
            wid = min(c.shape[1] for c in chs)
            rgb = []
            for c in chs:
                c = c[:hgt_, :wid]
                # Not stretched to 99.7% alone: 473 nm is nearly flat over the tissue (autofluorescence),
                # so stretching it put most of the section at two-thirds green and drowned the other two
                # (user, 9 Oct 2026: "green is saturated"). Each channel's median now sits at no more
                # than 35% of full scale.
                lo_ = np.percentile(c, 1)
                hi_ = max(np.percentile(c, 99.7), lo_ + (np.median(c) - lo_) / 0.35)
                rgb.append(np.clip((c - lo_) / max(hi_ - lo_, 1e-6), 0, 1))
            img = (np.dstack(rgb) * 255).astype(np.uint8)
            x = 2 + j * (wpanel + 2)
            hp = wpanel * hgt_ / wid
            y = ftop + 2
            f.image(x, y, wpanel, hp, img)
            f.text(x + wpanel / 2, y - 1.4, lab.replace(chr(10), " "), 5.0, DARK, bold=True, align="center")
