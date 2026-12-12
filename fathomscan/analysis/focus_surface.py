"""The in-focus surface of a slide as a random field: why prediction works and maps do not (4 Oct 2026).

    python focus_surface.py

Data: the three z-stack ground truths of the whole slide taken on 3 October around the head-to-head
runs (truth_h2h_385{,_b,_c}.json; 168 fields, +/-40 um in 2 um, 385 nm, Brenner; a field counts if its
peak is inside the stack and its contrast >= 1.2, and if it holds tissue, >= 5 % of its footprint,
field_tissue_fraction.json - the rules of headtohead_summary.py).

  noise      the truths against each other after removing each one's common offset (the lock drifts,
             the slide does not): the precision of a single truth, the variogram's nugget
  surface    range, departure from the best plane and the best quadric
  variogram  semivariance of the in-focus height against lag, from field pairs (lags >= one field step)
  strategies the error of each way to choose a field's height, at every tissue field:
               one height        the central field's plane everywhere
               plane             least-squares plane through ALL fields (an oracle no scanner has)
               map n x n         a focus map of n x n evenly spaced fields, linear between them
               neighbours        mean of the already-scanned 8-neighbours (serpentine order)
               neighbour plane   local plane through the already-scanned fields within 1.5 steps
               (each a held-out prediction: a field never predicts itself)
  scaling    the fraction of fields each strategy puts within the depth of field of 4x/0.20 (+/-10 um),
             10x/0.45 (+/-1.9 um) and 20x/0.75 (+/-0.66 um), at the 4x field spacing. At 10x and 20x the
             fields are 2.5 and 5 times closer; the error of neighbour prediction at those spacings is
             read from the variogram (sqrt(2 gamma(s)) for the nearest measured neighbour), the part
             below one 4x field step extrapolated from the fitted power law until block-level surfaces
             (focus_surface_blocks.py) and the 10x/20x scans replace it.
Writes analysis/focus_surface.json.
"""
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import griddata

HERE = Path(__file__).resolve().parent
H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
TRUTHS = ["truth_h2h_385.json", "truth_h2h_385_b.json", "truth_h2h_385_c.json"]
MIN_CONTRAST, TISSUE_MIN = 1.2, 0.05
DOF = {"4x/0.20": 10.0, "10x/0.45": 1.9, "20x/0.75": 0.66}
FIELD_SCALE = {"4x/0.20": 1.0, "10x/0.45": 0.4, "20x/0.75": 0.2}
rng = np.random.default_rng(0)

tissue = {tuple(int(q) for q in k.split(",")): v
          for k, v in json.loads((H / "field_tissue_fraction.json").read_text()).items()}
truths, pos = [], {}
for name in TRUTHS:
    d = json.loads((H / name).read_text())
    z = {}
    for f in d["fields"]:
        k = (f["row"], f["col"])
        pos[k] = (f["x"] / 1000.0, f["y"] / 1000.0)
        if not f["edge"]["brenner"] and f["contrast"]["brenner"] >= MIN_CONTRAST \
                and tissue.get(k, 0.0) >= TISSUE_MIN:
            z[k] = f["best"]["brenner"]
    truths.append(z)
common = sorted(set.intersection(*[set(t) for t in truths]))
Z = np.array([[t[k] for k in common] for t in truths])                   # truths x fields
offsets = np.median(Z - Z[0], axis=1)
Zc = Z - offsets[:, None]
pair_d = [Zc[i] - Zc[j] for i in range(3) for j in range(i + 1, 3)]
sd_single = float(np.sqrt(np.mean([np.var(d) for d in pair_d]) / 2.0))   # one truth's s.d.
zbar = Zc.mean(axis=0)
z = {k: float(v) for k, v in zip(common, zbar)}
keys = list(z)
xy = np.array([pos[k] for k in keys])
zz = np.array([z[k] for k in keys])
print(f"{len(keys)} tissue fields in all three truths; truth offsets {np.round(offsets, 1)} um; "
      f"one truth's s.d. {sd_single:.2f} um")


def fit(design, y):
    c, *_ = np.linalg.lstsq(design, y, rcond=None)
    return design @ c


A1 = np.c_[np.ones(len(zz)), xy]
A2 = np.c_[A1, xy[:, 0] ** 2, xy[:, 1] ** 2, xy[:, 0] * xy[:, 1]]
res_plane = zz - fit(A1, zz)
res_quad = zz - fit(A2, zz)
surface = {"n_fields": len(keys), "range_um": float(np.ptp(zz)),
           "plane_max_dev_um": float(np.max(np.abs(res_plane))),
           "plane_rms_um": float(np.sqrt(np.mean(res_plane ** 2))),
           "plane_frac_beyond_10um": float(np.mean(np.abs(res_plane) > 10)),
           "quadric_max_dev_um": float(np.max(np.abs(res_quad))),
           "quadric_rms_um": float(np.sqrt(np.mean(res_quad ** 2))),
           "truth_offsets_um": offsets.tolist(), "one_truth_sd_um": sd_single}

# ---- variogram (of the surface itself and of its residual from the best plane)
d = np.hypot(*(xy[:, None, :] - xy[None, :, :]).transpose(2, 0, 1))
iu = np.triu_indices(len(zz), 1)
lag = d[iu]
edges = np.array([0, 2.0, 2.9, 3.6, 4.5, 5.5, 7, 9, 12, 16, 21, 28, 36, 46])
vario = {}
for name, v in (("surface", zz), ("plane_residual", res_plane)):
    sq = 0.5 * (v[:, None] - v[None, :]) ** 2
    g = sq[iu]
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (lag >= lo) & (lag < hi)
        if m.sum() >= 10:
            rows.append({"lag_mm": float(np.mean(lag[m])), "gamma_um2": float(np.mean(g[m])), "pairs": int(m.sum())})
    vario[name] = rows
# power law gamma = nugget + c h^a over lags up to 12 mm (the short-range part that sets prediction)
v = [r for r in vario["surface"] if r["lag_mm"] <= 12]
hh = np.array([r["lag_mm"] for r in v]); gg = np.array([r["gamma_um2"] for r in v]) - sd_single ** 2
a, logc = np.polyfit(np.log(hh), np.log(np.clip(gg, 1e-3, None)), 1)
vario["fit"] = {"nugget_um2": sd_single ** 2, "c": float(np.exp(logc)), "alpha": float(a), "max_lag_mm": 12}
print(f"variogram: gamma(h) = {sd_single ** 2:.2f} + {np.exp(logc):.2f} h^{a:.2f} (h in mm)")

# ---- strategies, held out at every tissue field
rc = {k: i for i, k in enumerate(keys)}
rows_all = sorted({k[0] for k in pos}); cols_all = sorted({k[1] for k in pos})
order = []                                                  # serpentine visiting order of the grid
for r in rows_all:
    cs = cols_all if r % 2 == 0 else cols_all[::-1]
    order += [(r, c) for c in cs]
visit = {k: i for i, k in enumerate(order)}
centre = min(keys, key=lambda k: np.hypot(pos[k][0] - np.mean(xy[:, 0]), pos[k][1] - np.mean(xy[:, 1])))
err = {}
err["one height"] = np.array([z[k] - z[centre] for k in keys if k != centre])
err["plane (oracle)"] = res_plane
err["quadric (oracle)"] = res_quad


def focus_map(n):
    """n x n map points at evenly spaced grid positions; linear interpolation, nearest outside."""
    rs = np.linspace(min(rows_all), max(rows_all), n); cs = np.linspace(min(cols_all), max(cols_all), n)
    pts = []
    for r in rs:
        for c in cs:
            k = min(keys, key=lambda q: (q[0] - r) ** 2 + (q[1] - c) ** 2)
            if k not in pts:
                pts.append(k)
    P = np.array([pos[k] for k in pts]); V = np.array([z[k] for k in pts])
    others = [k for k in keys if k not in pts]
    Q = np.array([pos[k] for k in others])
    lin = griddata(P, V, Q, method="linear")
    near = griddata(P, V, Q, method="nearest")
    pred = np.where(np.isnan(lin), near, lin)
    return np.array([z[k] for k in others]) - pred, len(pts)


maps = {}
for n in (2, 3, 4, 5, 6, 8):
    e, npts = focus_map(n)
    err[f"map {n}x{n}"] = e
    maps[n] = npts


def neighbours(k, radius=1.5):
    return [q for q in keys if q != k and visit[q] < visit[k]
            and np.hypot(q[0] - k[0], q[1] - k[1]) <= radius]


e_nb, e_np = [], []
for k in keys:
    nb = neighbours(k)
    if not nb:
        continue
    e_nb.append(z[k] - np.mean([z[q] for q in nb]))
    if len(nb) >= 3:
        P = np.array([pos[q] for q in nb]); V = np.array([z[q] for q in nb])
        D = np.c_[np.ones(len(nb)), P]
        if np.linalg.matrix_rank(D) == 3:
            c, *_ = np.linalg.lstsq(D, V, rcond=None)
            e_np.append(z[k] - (c[0] + c[1] * pos[k][0] + c[2] * pos[k][1]))
            continue
    e_np.append(e_nb[-1])
err["neighbours"] = np.array(e_nb)
err["neighbour plane"] = np.array(e_np)


def boot_frac(e, tol, n=4000):
    a = np.abs(e) <= tol
    b = [np.mean(rng.choice(a, a.size)) for _ in range(n)]
    return float(np.mean(a)), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


strategies = {}
for name, e in err.items():
    s = {"n": int(e.size), "median_abs_um": float(np.median(np.abs(e))),
         "p90_abs_um": float(np.percentile(np.abs(e), 90)), "in_dof": {}}
    for obj, tol in DOF.items():
        s["in_dof"][obj] = boot_frac(e, tol)
    strategies[name] = s
    print(f"{name:18s} n {e.size:3d}  median |e| {s['median_abs_um']:5.1f} um  "
          + "  ".join(f"{o} {100 * s['in_dof'][o][0]:5.1f}%" for o in DOF))

# ---- scaling: neighbour prediction at each objective's field spacing, from the variogram
step = float(np.median([d[rc[k], rc[q]] for k in keys for q in keys
                        if abs(k[0] - q[0]) + abs(k[1] - q[1]) == 1]))
scaling = {}
fitc = vario["fit"]
for obj, sc in FIELD_SCALE.items():
    s = step * sc
    sig = float(np.sqrt(2 * (fitc["c"] * s ** fitc["alpha"])))     # without the truth's own noise
    tol = DOF[obj]
    # fraction of fields whose nearest-neighbour prediction falls inside the depth of field (Gaussian)
    from math import erf, sqrt
    frac = erf(tol / (sig * sqrt(2))) if sig > 0 else 1.0
    scaling[obj] = {"field_step_mm": s, "pred_sd_um": sig, "dof_um": tol, "frac_in_dof_gauss": frac,
                    "extrapolated": bool(s < min(hh))}
    print(f"{obj}: step {s:.2f} mm, neighbour prediction s.d. {sig:.2f} um vs DOF +/-{tol} um "
          f"-> {100 * frac:.0f}% without a sweep{' (extrapolated)' if s < min(hh) else ''}")

out = {"truths": TRUTHS, "surface": surface, "variogram": vario, "map_points": maps,
       "strategies": strategies, "field_step_mm": step, "scaling": scaling,
       "fields": [{"row": k[0], "col": k[1], "x_mm": pos[k][0], "y_mm": pos[k][1], "z_um": z[k] - float(np.median(zz)),
                   "plane_res_um": float(r)} for k, r in zip(keys, res_plane)],
       "errors": {k: v.tolist() for k, v in err.items()}}
(HERE / "focus_surface.json").write_text(json.dumps(out, indent=1))
print("wrote focus_surface.json")
