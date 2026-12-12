"""The uniform slide's profile, its tilt fixed by half-frame shifts on the same slide.

    python uniform_shift_fit.py

analysis/uniform_flat.py measures the profile's shape on the uniform slide, but
a slide with its own gradient cannot fix the profile's linear tilt. Shifting
the same slide by half a frame can: both views then hold the same patch of
slide, so its brightness cancels and their ratio is the profile at one place in
the frame over the profile at another. experiments/shift_pairs.py took these on
2 October 2026 (6 plateau positions x X and Y, A B B A, defocused -800 um, the
flat capture's exposures, 568 with each frame's own lamps-off frame). Each
32-px cell of the shared half frame gives L = logR(q) - logR(q - s) for the
residual R of the profile under test; a cubic in log over the frame is fitted
to all cells (Huber, 0.5%), and the corrected profile is F x R.

Checks the result out of sample on the tissue scans e3_B1 and e3_D3 (column
and row seams, row-seam brightness; analysis/flat_combine.scan_tests) and on
the tissue shift pairs. Writes flat_final_4x_ch*.npy and uniform_shift_fit.json.
"""
import json
import re
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage

ROOT = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\flat_2026-10-02")
PAIRS_U, PAIRS_T = ROOT / "uniform_shift", ROOT / "shift_pairs"
SOLVED = ROOT / "solved"
REFS = Path(r"C:\Users\USER\Documents\FathomScan")
RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
H, W = 1500, 2048
CELL = 32
DEG = 3
SHIFTS = {"x": (-1, 1024), "y": (-750, -1)}     # stage half-frame moves, measured on tissue (every field)
CH = ("385", "473", "568")


def basis(u, v):
    x, y = (np.asarray(u, float) - W / 2) / (W / 2), (np.asarray(v, float) - H / 2) / (H / 2)
    return np.stack([x ** i * y ** j for i in range(DEG + 1) for j in range(DEG + 1 - i) if i + j > 0], -1)


def pair_cells(folder, F, tissue):
    idx = json.loads((folder / "index.json").read_text())
    dark = np.load(str(REFS / "dark_reference_bin2.npz"))["offset"].astype(np.float32)
    frames = {}
    for r in idx["frames"]:
        a = tifffile.imread(str(folder / "frames" / r["file"])).astype(np.float32)
        d = (tifffile.imread(str(folder / "frames" / r["dark_file"])).astype(np.float32)
             if "dark_file" in r else dark)
        frames.setdefault((r["field"], r["axis"], r["channel"], r["side"]), []).append(a - d)
    out = {}
    for ch in CH:
        rows = []
        for (f, axis, c, side) in sorted(frames):
            if c != ch or side != "A":
                continue
            A = np.mean(frames[(f, axis, ch, "A")], axis=0) / F[ch]
            B = np.mean(frames[(f, axis, ch, "B")], axis=0) / F[ch]
            sy, sx = SHIFTS[axis]
            ya, yb, xa, xb = max(0, sy), min(H, H + sy), max(0, sx), min(W, W + sx)
            a = A[ya:yb, xa:xb][8:-8, 8:-8]
            b = B[ya - sy:yb - sy, xa - sx:xb - sx][8:-8, 8:-8]
            h, w = (a.shape[0] // CELL) * CELL, (a.shape[1] // CELL) * CELL
            ma = np.median(a[:h, :w].reshape(h // CELL, CELL, w // CELL, CELL), axis=(1, 3))
            mb = np.median(b[:h, :w].reshape(h // CELL, CELL, w // CELL, CELL), axis=(1, 3))
            ok = (ma > 0) & (mb > 0)
            if tissue:
                ok &= (ma > np.percentile(ma, 30)) & (mb > np.percentile(mb, 30))
            iy, ix = np.nonzero(ok)
            qy, qx = ya + 8 + (iy + 0.5) * CELL, xa + 8 + (ix + 0.5) * CELL
            rows.append(np.stack([qy, qx, np.full_like(qy, sy), np.full_like(qx, sx),
                                  np.log(ma[ok] / mb[ok]), np.full_like(qy, f)], 1))
        out[ch] = np.concatenate(rows)
    return out


def tilt(cells):
    qy, qx, sy, sx, L, f = cells.T
    tx = [np.mean(L[(sx != -1) & (f == k)]) / 1024 for k in np.unique(f)]
    ty = [np.mean(L[(sy != -1) & (f == k)]) / -750 for k in np.unique(f)]
    se = lambda v: float(np.std(v) / np.sqrt(len(v)))
    return 100 * np.mean(tx) * W, 100 * se(tx) * W, 100 * np.mean(ty) * H, 100 * se(ty) * H


def fit(cells, delta=0.005, rounds=12):
    qy, qx, sy, sx, L, _ = cells.T
    X = basis(qx, qy) - basis(qx - sx, qy - sy)
    wts = np.ones(len(L))
    for _ in range(rounds):
        sw = np.sqrt(wts)
        c, *_ = np.linalg.lstsq(X * sw[:, None], L * sw, rcond=None)
        r = L - X @ c
        wts = np.where(np.abs(r) <= delta, 1.0, delta / np.maximum(np.abs(r), 1e-12))
    return c, float(np.sqrt(np.mean((L - X @ c) ** 2))), float(np.sqrt(np.mean(L ** 2)))


def positions(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))
    return out


def scan_tests(tag, ch, P, dark):
    S = next((RUNS / tag / "scans").glob("scan_*/area1"))
    pos = positions(S / "TileConfiguration_ch385.txt")
    cache = {}

    def tile(k):
        if k not in cache:
            cache[k] = (tifffile.imread(str(S / f"r{k[0]:03d}_c{k[1]:03d}_ch{ch}.tif")).astype(np.float32) - dark) / P
        return cache[k]
    res = {"x": [], "y": [], "dim": []}
    for (r, c), (px, py) in sorted(pos.items()):
        for axis, nb in (("x", (r, c + 1)), ("y", (r + 1, c))):
            if nb not in pos:
                continue
            dx, dy = int(round(pos[nb][0] - px)), int(round(pos[nb][1] - py))
            ya, yb, xa, xb = max(0, dy), min(H, dy + H), max(0, dx), min(W, dx + W)
            a = ndimage.uniform_filter(tile((r, c))[ya:yb, xa:xb][8:-8, 8:-8], 9)
            b = ndimage.uniform_filter(tile(nb)[ya - dy:yb - dy, xa - dx:xb - dx][8:-8, 8:-8], 9)
            ok = (a > np.percentile(a, 40)) & (b > np.percentile(b, 40))
            if ok.sum() > 2000:
                res[axis].append(float(np.median(np.log(a[ok] / b[ok]))))
            if axis == "y" and r < 4:
                ov = yb - ya
                lo, up = tile((r, c)), tile(nb)
                xs = slice(300, W - 300)
                strip = 0.5 * (np.median(lo[3:ov - 3, xs], 0) + np.median(up[H - ov + 3:H - 3, xs], 0))
                above = np.median(up[H - 4 * ov:H - 2 * ov, xs], 0)
                below = np.median(lo[2 * ov:4 * ov, xs], 0)
                okk = (above > np.percentile(above, 40)) & (below > np.percentile(below, 40)) & (strip > 0)
                if okk.sum() > 100:
                    res["dim"].append(float(np.median(strip[okk] / (0.5 * (above[okk] + below[okk])))))
    m = lambda v: 100 * float(np.mean(v))
    return {"col_mean_pct": m(res["x"]), "row_mean_pct": m(res["y"]),
            "col_rms_pct": 100 * float(np.sqrt(np.mean(np.square(res["x"])))),
            "row_rms_pct": 100 * float(np.sqrt(np.mean(np.square(res["y"])))),
            "row_seam_brightness": float(np.median(res["dim"])), "n": [len(res["x"]), len(res["y"]), len(res["dim"])]}


def expand(ref):
    yi = np.clip((np.arange(H) * ref.shape[0]) // H, 0, ref.shape[0] - 1)
    xi = np.clip((np.arange(W) * ref.shape[1]) // W, 0, ref.shape[1] - 1)
    up = ndimage.uniform_filter(ref[np.ix_(yi, xi)].astype(np.float64), 3, mode="nearest")
    return (up / up.mean()).astype(np.float32)


F_u = {ch: np.load(str(SOLVED / f"flat_uniform_4x_ch{ch}.npy")).astype(np.float32) for ch in CH}
stored = {ch: expand(np.load(str(REFS / f"flat_reference_4x_ch{ch}.npy"))) for ch in CH}
cells_u = pair_cells(PAIRS_U, F_u, tissue=False)
report = {"fit": {}, "scans": {}, "tissue_pairs": {}}
F_f = {}
v, u = np.mgrid[0:H, 0:W]
B = basis(u + 0.5, v + 0.5)
for ch in CH:
    tx, sx, ty, sy = tilt(cells_u[ch])
    c, after, before = fit(cells_u[ch])
    corr = np.exp(B @ c)
    Ff = F_u[ch] * corr
    F_f[ch] = (Ff / Ff.mean()).astype(np.float32)
    np.save(str(SOLVED / f"flat_final_4x_ch{ch}.npy"), F_f[ch])
    report["fit"][ch] = {"uniform_tilt_pct": [tx, sx, ty, sy], "pair_rms_before_pct": 100 * before,
                         "pair_rms_after_pct": 100 * after, "coef": c.tolist(),
                         "correction_range": [float(corr.min() / corr.mean()), float(corr.max() / corr.mean())]}
    print(f"{ch}: uniform-slide pairs say the uniform profile is tilted X {tx:+.2f}% (SE {sx:.2f}), "
          f"Y {ty:+.2f}% (SE {sy:.2f}); pair rms {100 * before:.2f}% -> {100 * after:.2f}% after the cubic; "
          f"correction {report['fit'][ch]['correction_range'][0]:.3f}-{report['fit'][ch]['correction_range'][1]:.3f}", flush=True)
# the result, against tissue it never saw
dark_ref = np.load(str(REFS / "dark_reference_bin2.npz"))
for name, prof in (("stored", stored), ("uniform", F_u), ("final", F_f)):
    cells_t = pair_cells(PAIRS_T, prof, tissue=True)
    report["tissue_pairs"][name] = {ch: tilt(cells_t[ch]) for ch in CH}
    print(f"tissue shift pairs, {name}: " + "  ".join(
        f"{ch} X {t[0]:+.2f}% Y {t[2]:+.2f}%" for ch, t in report["tissue_pairs"][name].items()), flush=True)
for tag in ("e3_B1", "e3_D3"):
    for ch in CH:
        dark = (dark_ref["offset"] + dark_ref["rate"] * {"385": 4e-3, "473": 10e-3, "568": 20e-3}[ch]).astype(np.float32)
        rows = {name: scan_tests(tag, ch, prof[ch], dark) for name, prof in
                (("stored", stored), ("uniform", F_u), ("final", F_f))}
        report["scans"].setdefault(tag, {})[ch] = rows
        print(f"{tag} {ch}: " + "  |  ".join(
            f"{n}: col {r['col_mean_pct']:+.1f} row {r['row_mean_pct']:+.1f} seam {r['row_seam_brightness']:.3f}"
            for n, r in rows.items()), flush=True)
(SOLVED / "uniform_shift_fit.json").write_text(json.dumps(report, indent=1))
