"""FathomScan's focus at 10x on the VS120 comparison slides (1 Dec 2026): each stacked field's scanned height against its
z-stack truth.

Stacks: E:/Ryoma/FathomScan-data/obj10x_dec_stacks/<slide>_<time>/s<section>_<tile>.npy (planes at half the binned
frame's resolution, DAPI 3 ms, +-25 um in 1 um, around the height the scan imaged the field at) with stacks.json
(tile, scan_z_um, z_um per plane). Truth as the paper's (focus_score_eval.reference_metrics, on frames already at that
resolution): the consensus - median - of the Brenner, normalized-variance, Tenengrad and Laplacian peaks (parabolic,
not at a stack end); a field counts when its Brenner contrast is >= 1.5 (glass and bare edges are not) and at least
three measures agree within 6 um. Error = scanned height - truth. Depth of field at 10x: +-1.9 um (as
tenx_replicates_final). Sharpness reached: Brenner at the scanned height over the stack's best.
    python tenx_vs120_stacks.py   -> tenx_vs120_stacks.json"""
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

ROOT = Path("E:/Ryoma/FathomScan-data/obj10x_dec_stacks")
OUT = Path(__file__).resolve().parent / "tenx_vs120_stacks.json"
DOF = 1.9
rng = np.random.default_rng(20261201)


def metrics(b):
    b = b.astype(np.float32)
    m = float(b.mean()) or 1.0
    gx, gy = ndi.sobel(b, 1), ndi.sobel(b, 0)
    return {"brenner": float(np.mean((b[:, 2:] - b[:, :-2]) ** 2)) / (m * m),
            "normvar": float(b.var()) / m,
            "tenengrad": float(np.mean(gx * gx + gy * gy)) / (m * m),
            "laplacian": float(np.mean(ndi.laplace(b) ** 2)) / (m * m)}


def peak(zs, v):
    v = np.asarray(v, float)
    i = int(np.argmax(v))
    if i == 0 or i == len(v) - 1:
        return float(zs[i]), True
    y0, y1, y2 = v[i - 1], v[i], v[i + 1]
    den = y0 - 2 * y1 + y2
    off = 0.5 * (y0 - y2) / den if den < 0 else 0.0
    return float(zs[i] + off * (zs[i + 1] - zs[i - 1]) / 2.0), False


def one(args):
    d, sec, f = args
    st = np.load(d / f"s{sec}_{f['tile']}.npy")
    zs = np.asarray(f["z_um"], float)
    ref = {k: [] for k in ("brenner", "normvar", "tenengrad", "laplacian")}
    for p in st:
        for k, v in metrics(p).items():
            ref[k].append(v)
    best = {k: peak(zs, v) for k, v in ref.items()}
    ok = [b for b, edge in best.values() if not edge]
    med = float(np.median(ok)) if ok else None
    agree = sum(abs(b - med) <= 6.0 for b in ok) if ok else 0
    br = np.asarray(ref["brenner"])
    contrast = float(br.max() / max(br.min(), 1e-18))
    zscan = float(f["scan_z_um"])
    rel = float(np.interp(zscan, zs, br) / br.max())
    return {"slide": d.name[:2], "section": sec, "tile": f["tile"], "scan_z_um": zscan, "truth_um": med,
            "err_um": (zscan - med) if med is not None else None, "contrast_brenner": contrast,
            "confident": bool(med is not None and agree >= 3), "sharpness_reached": rel,
            "peaks": {k: v[0] for k, v in best.items()}, "edge": {k: v[1] for k, v in best.items()}}


jobs = []
for d in sorted(ROOT.iterdir()):
    j = json.loads((d / "stacks.json").read_text())
    for s in j["sections"]:
        for f in s["fields"]:
            jobs.append((d, s["section"], f))
with ThreadPoolExecutor(6) as ex:
    rows = list(ex.map(one, jobs))
use = [r for r in rows if r["confident"] and r["contrast_brenner"] >= 1.5]


def stats(rs):
    e = np.array([r["err_um"] for r in rs])
    a = np.abs(e)
    sh = np.array([r["sharpness_reached"] for r in rs])
    boot = [np.median(np.abs(rng.choice(e, e.size))) for _ in range(2000)]
    return {"n": int(e.size), "median_abs_um": float(np.median(a)),
            "median_abs_ci95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
            "signed_median_um": float(np.median(e)), "in_dof": float(np.mean(a <= DOF)),
            "within3": float(np.mean(a <= 3)), "within5": float(np.mean(a <= 5)), "p90_abs_um": float(np.percentile(a, 90)),
            "max_abs_um": float(a.max()), "sharpness_median": float(np.median(sh)), "sharp95": float(np.mean(sh >= 0.95))}


out = {"fields_stacked": len(rows), "fields_scored": len(use), "all": stats(use),
       "by_slide": {s: stats([r for r in use if r["slide"] == s]) for s in sorted({r["slide"] for r in use})},
       "by_section": {f"{s}-{n}": stats([r for r in use if r["slide"] == s and r["section"] == n])
                      for s in sorted({r["slide"] for r in use}) for n in (1, 2, 3)
                      if any(r["slide"] == s and r["section"] == n for r in use)},
       "rows": rows}
OUT.write_text(json.dumps(out, indent=1))
a = out["all"]
print(f"{len(rows)} fields stacked, {len(use)} scored (tissue, confident truth)")
print(f"ALL: median |error| {a['median_abs_um']:.2f} um [{a['median_abs_ci95'][0]:.2f}-{a['median_abs_ci95'][1]:.2f}], "
      f"signed {a['signed_median_um']:+.2f}, in DOF (+-{DOF}) {a['in_dof']*100:.0f}%, <=3 um {a['within3']*100:.0f}%, "
      f"<=5 um {a['within5']*100:.0f}%, p90 {a['p90_abs_um']:.1f}, max {a['max_abs_um']:.1f}; sharpness median "
      f"{a['sharpness_median']*100:.1f}%, >=95% in {a['sharp95']*100:.0f}% of fields")
for k, v in {**out["by_slide"], **out["by_section"]}.items():
    print(f"  {k:5s} n={v['n']:3d} median |err| {v['median_abs_um']:.2f}  in DOF {v['in_dof']*100:3.0f}%  "
          f"max {v['max_abs_um']:.1f}  sharp>=95% {v['sharp95']*100:3.0f}%")
