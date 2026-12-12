"""VS120 focus at 10x by sharpness reached: for each tissue block of each z-stacked section, the Brenner sharpness of the
automatic scan's image over the best in the same block's z-stack (both half resolution, 1.29 um/px, DAPI 3 ms; Brenner
normalised by mean^2, as tenx_vs120_stacks.py). The stacks (+-12 um about the VS120's own focus map, taken after a reload)
often do not reach best focus; where the best plane is at a stack end the true best is at least as sharp, so the ratio
overstates the scan's sharpness (conservative for the VS120).

Defocus lower bound: the distance from the stack's sharpest plane to the nearest height where the stack's Brenner curve
falls to the scan's value (0 if the scan is at least as sharp). With the peak inside the stack this is the scan's
defocus (assuming a curve symmetric about focus); with the peak at an end it is a lower bound. A block is in the depth of
field when this bound is <= the DOF, so blocks whose peak lies outside the stack are counted in when undecided.

Blocks: 384 px (0.49 mm) on the stack's grid, after a local shift search (from vs120_focus.py's rows). Tissue: >= 50% of
the block above 2.5x the slide's 20th-percentile brightness; usable stack: Brenner contrast (max/min) >= 1.2.
    python vs120_sharp.py   -> WORK/vs120_sharp.json"""
import json
import sys

import numpy as np

sys.path.insert(0, r"C:\Users\gpurunner")
from vs120_common import WORK, binmean, load  # noqa: E402

B = 384
DOF_OWN, DOF_FS = 2.24, 1.9
foc = json.loads((WORK / "vs120_focus_384.json").read_text())
loc = json.loads((WORK / "locate.json").read_text())


def brenner(b):
    b = b.astype(np.float32)
    m = float(b.mean()) or 1.0
    return float(np.mean((b[:, 2:] - b[:, :-2]) ** 2)) / (m * m)


def defocus_lb(zs, curve, v):
    i = int(np.argmax(curve))
    if v >= curve[i]:
        return 0.0
    best = None
    for direction in (-1, 1):
        j = i
        while 0 <= j + direction < len(curve) and curve[j + direction] > v:
            j += direction
        if 0 <= j + direction < len(curve):
            c0, c1 = curve[j], curve[j + direction]
            t = (c0 - v) / (c0 - c1)
            zc = zs[j] + t * (zs[j + direction] - zs[j])
            d = abs(zc - zs[i])
        else:
            d = abs(zs[j] - zs[i])  # never falls to v inside the stack on this side: defocus >= the range
        best = d if best is None else min(best, d)
    return float(best)


bg = {}
for S in ("S2", "S3", "S4", "S5"):
    _, scan = load(f"scan_{S}")
    bg[S] = float(np.percentile(binmean(scan[0, 0], 8), 20))

rows = []
cache = {}
for r in foc["rows"]:
    if "shift" not in r:
        continue
    tag, S = r["stack"], r["slide"]
    if tag not in cache:
        cache = {tag: (load(tag), load(f"scan_{S}"), loc[tag])}
    (ti, st), (_, scan), L = cache[tag]
    zs = np.asarray(ti["z_um"], float)
    oy, ox = L["offset_half_px"]
    y, x = r["y"], r["x"]
    sy, sx = r["shift"]
    sb = np.asarray(scan[0, 0, oy + y + sy:oy + y + sy + B, ox + x + sx:ox + x + sx + B], np.float32)
    tissue = float(np.mean(sb > 2.5 * bg[S]))
    planes = np.asarray(st[0, :, y:y + B, x:x + B], np.float32)
    curve = np.array([brenner(p) for p in planes])
    v = brenner(sb)
    i = int(np.argmax(curve))
    rows.append({"stack": tag, "slide": S, "y": y, "x": x, "tissue": tissue, "contrast": float(curve.max() / curve.min()),
                 "peak_z": float(zs[i]), "peak_at_end": bool(i in (0, len(zs) - 1)), "scan_brenner": v,
                 "sharpness_reached": float(v / curve.max()), "defocus_lb_um": defocus_lb(zs, curve, v),
                 "ncc_reg": r["ncc_reg"], "curve": curve.tolist()})
    if len(rows) % 200 == 0:
        print(len(rows), flush=True)

use = [q for q in rows if q["tissue"] >= 0.5 and q["contrast"] >= 1.2 and q["ncc_reg"] >= 0.5]
rng = np.random.default_rng(20261208)


def stats(rs):
    if not rs:
        return {"n": 0}
    sh = np.array([q["sharpness_reached"] for q in rs])
    d = np.array([q["defocus_lb_um"] for q in rs])
    end = np.array([q["peak_at_end"] for q in rs])
    boot = [np.mean(d[k] <= DOF_OWN) for k in (rng.integers(0, d.size, d.size) for _ in range(2000))]
    return {"n": int(sh.size), "sharpness_median": float(np.median(sh)), "sharp95": float(np.mean(sh >= 0.95)),
            "sharp90": float(np.mean(sh >= 0.90)), "peak_at_end": float(np.mean(end)),
            "defocus_lb_median": float(np.median(d)), "in_dof_own": float(np.mean(d <= DOF_OWN)),
            "in_dof_own_ci95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
            "in_dof_1p9": float(np.mean(d <= DOF_FS)),
            "inside_only": {"n": int((~end).sum()), "in_dof_own": float(np.mean(d[~end] <= DOF_OWN)) if (~end).any() else None,
                            "defocus_median": float(np.median(d[~end])) if (~end).any() else None}}


tags = sorted(loc)
out = {"block_px": B, "dof_own_um": DOF_OWN, "blocks": len(rows), "scored": len(use),
       "all": stats(use), "all_no_dup": stats([q for q in use if q["stack"] != "stack_S4_a"]),
       "by_slide": {s: stats([q for q in use if q["slide"] == s]) for s in ("S2", "S3", "S4", "S5")},
       "by_stack": {t: stats([q for q in use if q["stack"] == t]) for t in tags}, "rows": rows}
(WORK / "vs120_sharp.json").write_text(json.dumps(out))
for k in ("all", "all_no_dup"):
    a = out[k]
    print(f"{k}: n={a['n']} sharpness median {a['sharpness_median']*100:.1f}%, >=95% {a['sharp95']*100:.0f}%, "
          f">=90% {a['sharp90']*100:.0f}%; defocus lb median {a['defocus_lb_median']:.1f} um; in DOF +-{DOF_OWN} "
          f"{a['in_dof_own']*100:.0f}% [{a['in_dof_own_ci95'][0]*100:.0f}-{a['in_dof_own_ci95'][1]*100:.0f}], +-1.9 "
          f"{a['in_dof_1p9']*100:.0f}%; peak at stack end {a['peak_at_end']*100:.0f}%; inside-only {a['inside_only']}")
for k, v in {**out["by_slide"], **out["by_stack"]}.items():
    if v["n"]:
        print(f"  {k:11s} n={v['n']:4d} sharp med {v['sharpness_median']*100:5.1f}% >=95% {v['sharp95']*100:3.0f}% "
              f"in DOF {v['in_dof_own']*100:3.0f}% defocus lb med {v['defocus_lb_median']:4.1f} end {v['peak_at_end']*100:3.0f}%")
