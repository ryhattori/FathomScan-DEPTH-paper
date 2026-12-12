"""Seams in the VS120's delivered 10x scans (half resolution, 1.29 um/px).

Tile layout: seam lines from the residual shading (vs120_seamgrid.py), period and phase per axis, the phase fitted as a
line across the other axis (bands of 2000 px). Segments: each seam between the two crossing seams, 30 px kept clear of
the crossings. Controls: the same measures at lines midway between seams (no seam there).

Brightness step (per channel): for each segment, the mean over tissue rows of log(right strip / left strip), strips
4 px wide at 2-6 px either side of the line; tissue = DAPI > 3x the slide's 20th percentile and the channel > 1.5x its
own 20th percentile, >= 100 rows. Reported as |exp(step) - 1| in %.

Placement: segments inside a z-stack's area. Two 96-px windows, one each side of the line (2 px clear), are located in
the stack's sharpest plane for that place (NCC, +-20 px about the coarse position, parabolic sub-pixel peak); the
difference of the two offsets is the seam's placement error, in um. The stack is an independent acquisition after a
reload, on its own tile grid; its own seams fall between windows at seam and control lines alike, so the control gives
the floor of the method.
    python vs120_seams.py S2 [S3 ...]   -> WORK/vs120_seams_<S>.json"""
import json
import sys

import numpy as np

sys.path.insert(0, r"C:\Users\gpurunner")
from vs120_common import HALF, WORK, load, metrics, ncc_fft  # noqa: E402

PX_UM = 1.288
loc = json.loads((WORK / "locate.json").read_text())
foc = json.loads((WORK / "vs120_focus_384.json").read_text())["rows"]


def phase_line(bands, phase, P):
    b = np.array(bands, float)
    if len(b) < 3:
        return lambda t: phase + 0.5
    ph = b[:, 1]
    ph = ph + P * np.round((phase - ph) / P)  # unwrap near the global phase
    keep = np.abs(ph - np.median(ph)) < 12
    c = np.polyfit(b[keep, 0] + 1000, ph[keep], 1)
    return lambda t: float(np.polyval(c, t)) + 0.5


def subpix(m):
    iy, ix = np.unravel_index(int(np.argmax(m)), m.shape)
    def p1(a, b, c):
        den = a - 2 * b + c
        return 0.5 * (a - c) / den if den < 0 else 0.0
    dy = p1(m[iy - 1, ix], m[iy, ix], m[iy + 1, ix]) if 0 < iy < m.shape[0] - 1 else 0.0
    dx = p1(m[iy, ix - 1], m[iy, ix], m[iy, ix + 1]) if 0 < ix < m.shape[1] - 1 else 0.0
    return iy + dy, ix + dx, float(m[iy, ix])


for S in sys.argv[1:]:
    g = json.loads((WORK / f"grid_{S}.json").read_text())
    _, dapi = load(f"scan_{S}")
    _, c12 = load(f"scanC12_{S}")
    chans = {"385": dapi[0, 0], "473": c12[0, 0], "568": c12[1, 0]}
    H, W = dapi.shape[2], dapi.shape[3]
    p20 = {k: float(np.percentile(np.asarray(v[::16, ::16]), 20)) for k, v in chans.items()}
    Px, Py = g["x"]["period"], g["y"]["period"]
    fx = phase_line(g["x"]["bands"], g["x"]["phase_maxstep"], Px)  # x seam phase as a function of y
    fy = phase_line(g["y"]["bands"], g["y"]["phase_maxstep"], Py)  # y seam phase as a function of x
    stacks = {t: L for t, L in loc.items() if L["slide"] == S and t != "stack_S4_a"}
    stk = {t: load(t)[1] for t in stacks}
    segs = []
    for kind in ("seam", "control"):
        off = 0.0 if kind == "seam" else 0.5
        # vertical lines (x seams): one segment per tile row
        for i in range(0, int(W / Px) + 1):
            for j in range(0, int(H / Py) + 1):
                ym = (j + 0.5) * Py + fy(i * Px)
                X = fx(ym) + (i + off) * Px
                y0, y1 = int(j * Py + fy(X)) + 30, int((j + 1) * Py + fy(X)) - 30
                if X < 10 or X > W - 10 or y0 < 0 or y1 > H:
                    continue
                segs.append({"kind": kind, "dir": "x", "pos": float(X), "a0": y0, "a1": y1})
        for j in range(0, int(H / Py) + 1):
            for i in range(0, int(W / Px) + 1):
                xm = (i + 0.5) * Px + fx(j * Py)
                Y = fy(xm) + (j + off) * Py
                x0, x1 = int(i * Px + fx(Y)) + 30, int((i + 1) * Px + fx(Y)) - 30
                if Y < 10 or Y > H - 10 or x0 < 0 or x1 > W:
                    continue
                segs.append({"kind": kind, "dir": "y", "pos": float(Y), "a0": x0, "a1": x1})
    print(S, len(segs), "segments", flush=True)

    def strips(arr, s, lo, hi):
        p = int(np.floor(s["pos"]))
        if s["dir"] == "x":
            return (np.asarray(arr[s["a0"]:s["a1"], p - hi + 1:p - lo + 1], np.float32).mean(1),
                    np.asarray(arr[s["a0"]:s["a1"], p + lo:p + hi], np.float32).mean(1))
        return (np.asarray(arr[p - hi + 1:p - lo + 1, s["a0"]:s["a1"]], np.float32).mean(0),
                np.asarray(arr[p + lo:p + hi, s["a0"]:s["a1"]], np.float32).mean(0))

    for s in segs:
        dl, dr = strips(chans["385"], s, 2, 6)
        tis = (dl > 3 * p20["385"]) & (dr > 3 * p20["385"])
        s["tissue_rows"] = int(tis.sum())
        s["step"] = {}
        for k, arr in chans.items():
            l, r = (dl, dr) if k == "385" else strips(arr, s, 2, 6)
            ok = tis & (l > 1.5 * p20[k]) & (r > 1.5 * p20[k])
            s["step"][k] = float(np.mean(np.log(r[ok] / l[ok]))) if ok.sum() >= 100 else None
        # placement, inside a stack
        s["place"] = None
        for t, L in stacks.items():
            oy, ox = L["offset_half_px"]
            sy_, sx_ = L["stack_shape"]
            p = s["pos"]
            if s["dir"] == "x":
                ylo, yhi, xlo, xhi = s["a0"], s["a1"], p - 98, p + 98
            else:
                ylo, yhi, xlo, xhi = p - 98, p + 98, s["a0"], s["a1"]
            if not (ylo - oy >= 24 and yhi - oy <= sy_ - 24 and xlo - ox >= 24 and xhi - ox <= sx_ - 24):
                continue
            if s["tissue_rows"] < 0.6 * (s["a1"] - s["a0"]):
                break
            # local shift from the nearest focus block of this stack
            cy, cx = (ylo + yhi) / 2 - oy, (xlo + xhi) / 2 - ox
            near = min((r for r in foc if r["stack"] == t and "shift" in r),
                       key=lambda r: (r["y"] + 192 - cy) ** 2 + (r["x"] + 192 - cx) ** 2)
            shy, shx = near["shift"]
            st = stk[t]
            Y0, Y1 = int(ylo - oy - shy) - 22, int(yhi - oy - shy) + 22
            X0, X1 = int(xlo - ox - shx) - 22, int(xhi - ox - shx) + 22
            if Y0 < 0 or X0 < 0 or Y1 > sy_ or X1 > sx_:
                continue
            br = [metrics(np.asarray(st[0, z, Y0:Y1:2, X0:X1:2], np.float32))["brenner"] for z in range(st.shape[1])]
            ref = np.asarray(st[0, int(np.argmax(br)), Y0:Y1, X0:X1], np.float32)
            pp = int(np.floor(p))
            res = []
            for side in (-1, 1):
                if s["dir"] == "x":
                    xa = pp - 1 - 96 if side < 0 else pp + 3
                    win = np.asarray(chans["385"][s["a0"]:s["a1"], xa:xa + 96], np.float32)
                    ey, ex = s["a0"] - oy - shy - Y0, xa - ox - shx - X0
                else:
                    ya = pp - 1 - 96 if side < 0 else pp + 3
                    win = np.asarray(chans["385"][ya:ya + 96, s["a0"]:s["a1"]], np.float32)
                    ey, ex = ya - oy - shy - Y0, s["a0"] - ox - shx - X0
                ey, ex = int(round(ey)), int(round(ex))
                y_lo, x_lo = max(ey - 20, 0), max(ex - 20, 0)
                region = ref[y_lo:ey + win.shape[0] + 20, x_lo:ex + win.shape[1] + 20]
                if region.shape[0] < win.shape[0] + 3 or region.shape[1] < win.shape[1] + 3:
                    res = None
                    break
                m = ncc_fft(np.log1p(region), np.log1p(win))
                py, px_, peak = subpix(m)
                res.append((py + y_lo - ey, px_ + x_lo - ex, peak))
            if res:
                (ay, ax, na), (by, bx, nb) = res
                s["place"] = {"stack": t, "dy_px": by - ay, "dx_px": bx - ax, "ncc": [na, nb],
                              "err_um": float(np.hypot(by - ay, bx - ax) * PX_UM)}
            break
    (WORK / f"vs120_seams_{S}.json").write_text(json.dumps({"slide": S, "Px": Px, "Py": Py, "segments": segs}))
    for kind in ("seam", "control"):
        ss = [s for s in segs if s["kind"] == kind]
        line = f"  {kind}: "
        for k in ("385", "473", "568"):
            v = np.array([abs(np.expm1(s["step"][k])) * 100 for s in ss if s["step"][k] is not None])
            line += f"{k} n={v.size} med |step| {np.median(v):.2f}%  " if v.size else f"{k} n=0  "
        pl = [s["place"] for s in ss if s["place"] and min(s["place"]["ncc"]) >= 0.6]
        if pl:
            e = np.array([q["err_um"] for q in pl])
            line += f"| placement n={e.size} median {np.median(e):.2f} um, p90 {np.percentile(e, 90):.2f}"
        print(line, flush=True)
