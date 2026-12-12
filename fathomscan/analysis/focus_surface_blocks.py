"""The in-focus surface below one field step, from the saved 15-ms z-stacks (4 October 2026).

    python focus_surface_blocks.py

focus_surface.py measures how the in-focus height varies between fields (lags >= one 4x field step,
2.4 mm) and extrapolates below that. Here every field of the saved stacks (stacks15: 108 fields of the
example region, +/-51 um in 3 um, 385 nm at 15 ms, 2 x 2 binned, 1.69 um per pixel, 30 Sep 2026) is cut
into 16 x 12 blocks of 128 x 125 pixels (0.22 x 0.21 mm), and each block's best plane is found through
the stack:

  score     the Brenner gradient (pixels two apart, on 2 x 2-averaged pixels) / mean^2, per block
  peak      the best sample refined by a parabola through it and its neighbours (inside the stack)
  kept      blocks whose score varies >= 2.5-fold through the stack (specimen in focus range) and whose
            peak is not at the stack's edge; a field enters with >= 20 such blocks

Each block's height is taken relative to its field's median block. What remains is specimen surface plus
the optics' own field curvature and tilt, which is the same in every field, so the median pattern over
fields is subtracted. Pairs of blocks within a field then give the semivariance at lags 0.2-3.5 mm, the
range that matters for 10x and 20x fields (0.95 and 0.47 mm steps), and overlap the field-level
variogram at 2.4-3.5 mm as a check. Writes analysis/focus_surface_blocks.json.
"""
import json
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
ST = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\stacks15")
stack = json.loads((ST / "stack15_385.json").read_text())
OFFS = np.arange(-stack["half"], stack["half"] + stack["step"] / 2, stack["step"])
UM_PX = 1.69
NY, NX = 12, 16
MIN_RANGE, MIN_BLOCKS = 2.5, 20


def frame(rc, d):
    return tifffile.imread(str(ST / "stack15_385_run" / "frames" / f"r{rc[0]:02d}c{rc[1]:02d}_z{d:+05.1f}.tif"))


def block_brenner(img):
    a = img.astype(np.float32)
    a = 0.25 * (a[0::2, 0::2] + a[1::2, 0::2] + a[0::2, 1::2] + a[1::2, 1::2])     # 2 x 2 average
    h, w = a.shape
    by, bx = h // NY, w // NX
    a = a[:by * NY, :bx * NX]
    d = np.zeros_like(a)
    d[:, :-2] = (a[:, 2:] - a[:, :-2]) ** 2
    e = d.reshape(NY, by, NX, bx).mean(axis=(1, 3))
    m = a.reshape(NY, by, NX, bx).mean(axis=(1, 3))
    return e / np.maximum(m, 1.0) ** 2, m


fields = []
for f in stack["fields"]:
    rc = (f["row"], f["col"])
    sc, br = [], []
    for d in OFFS:
        s, m = block_brenner(frame(rc, d))
        sc.append(s)
        br.append(m)
    sc = np.array(sc)                                    # planes x NY x NX
    k = np.argmax(sc, axis=0)
    rng = sc.max(axis=0) / np.maximum(sc.min(axis=0), 1e-12)
    inside = (k > 0) & (k < len(OFFS) - 1)
    kk = np.clip(k, 1, len(OFFS) - 2)
    yi, xi = np.indices(k.shape)
    s0, s1, s2 = sc[kk - 1, yi, xi], sc[kk, yi, xi], sc[kk + 1, yi, xi]
    den = s0 - 2 * s1 + s2
    frac = np.where(den < 0, 0.5 * (s0 - s2) / np.where(den == 0, -1, den), 0.0)
    best = OFFS[kk] + np.clip(frac, -1, 1) * stack["step"]
    keep = inside & (rng >= MIN_RANGE)
    fields.append({"row": rc[0], "col": rc[1], "keep": keep.tolist(), "best_um": best.tolist(),
                   "range": rng.tolist(), "n_keep": int(keep.sum())})
    print(f"r{rc[0]:02d}c{rc[1]:02d}: {int(keep.sum())} blocks", flush=True)

good = [f for f in fields if f["n_keep"] >= MIN_BLOCKS]
rel = []
for f in good:
    b = np.array(f["best_um"]); k = np.array(f["keep"])
    r = np.full(b.shape, np.nan)
    r[k] = b[k] - np.median(b[k])
    rel.append(r)
rel = np.array(rel)
optics = np.nanmedian(rel, axis=0)                       # field curvature + tilt, common to every field
surf = rel - optics[None]
by_um, bx_um = 1500 / NY * UM_PX, 2048 / NX * UM_PX
yy, xx = np.indices((NY, NX))
P = np.c_[(xx.ravel() + 0.5) * bx_um / 1000, (yy.ravel() + 0.5) * by_um / 1000]       # mm
D = np.hypot(*(P[:, None, :] - P[None, :, :]).transpose(2, 0, 1))
iu = np.triu_indices(len(P), 1)
lag = D[iu]
edges = np.array([0.15, 0.3, 0.45, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 3.6])
sums = np.zeros(len(edges) - 1); cnt = np.zeros(len(edges) - 1); lagsum = np.zeros(len(edges) - 1)
for s in surf:
    v = s.ravel()
    ok = ~np.isnan(v)
    g = 0.5 * (v[:, None] - v[None, :]) ** 2
    pair_ok = (ok[:, None] & ok[None, :])[iu]
    gv, lv = g[iu][pair_ok], lag[pair_ok]
    idx = np.digitize(lv, edges) - 1
    for i in range(len(edges) - 1):
        m = idx == i
        sums[i] += gv[m].sum(); cnt[i] += m.sum(); lagsum[i] += lv[m].sum()
vario = [{"lag_mm": float(lagsum[i] / cnt[i]), "gamma_um2": float(sums[i] / cnt[i]), "pairs": int(cnt[i])}
         for i in range(len(cnt)) if cnt[i] >= 50]
for r in vario:
    print(f"lag {r['lag_mm']:.2f} mm: rms diff {np.sqrt(2 * r['gamma_um2']):.2f} um ({r['pairs']} pairs)")
out = {"stack": str(ST / "stack15_385.json"), "blocks": [NY, NX], "block_mm": [by_um / 1000, bx_um / 1000],
       "min_range": MIN_RANGE, "fields_used": len(good), "fields_total": len(fields),
       "optics_pattern_um": np.nan_to_num(optics).tolist(),
       "optics_ptp_um": float(np.nanmax(optics) - np.nanmin(optics)),
       "variogram": vario, "fields": fields}
(HERE / "focus_surface_blocks.json").write_text(json.dumps(out))
print(f"{len(good)} of {len(fields)} fields; optics pattern spans {out['optics_ptp_um']:.1f} um")
