"""VS120 focus at 10x on the four comparison slides: each block of each z-stacked section, the height its automatic scan
imaged it at against the stack's truth.

Both images are the half-resolution pyramid level (1.29 um/px), DAPI (3 ms). The slide was reloaded between scan and
stack, so heights are not compared by stage coordinates: the scan's height at a block is the stack plane its image
matches best (normalised cross-correlation over the 25 planes, parabolic peak), after a local shift search. Truth as
tenx_vs120_stacks.py (the paper's): median of the Brenner, normalised-variance, Tenengrad and Laplacian peaks (parabolic,
not at a stack end); a block counts when its Brenner contrast is >= 1.5, at least three measures agree within 6 um, and
its scan image matches a plane with NCC >= 0.5. Error = matched height - truth.

    python vs120_focus.py [block_px] [grid_y0 grid_x0 step_y step_x]   -> WORK/vs120_focus_<block>.json
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.path.insert(0, r"C:\Users\gpurunner")
from vs120_common import WORK, load, metrics, ncc_fft, peak  # noqa: E402

B = int(sys.argv[1]) if len(sys.argv) > 1 else 384
MARGIN = 40
loc = json.loads((WORK / "locate.json").read_text())


def score_block(scan, st, zs, oy, ox, y, x):
    planes = np.asarray(st[0, :, y:y + B, x:x + B], np.float32)
    ref = {k: [] for k in ("brenner", "normvar", "tenengrad", "laplacian")}
    for p in planes:
        for k, v in metrics(p).items():
            ref[k].append(v)
    best = {k: peak(zs, v) for k, v in ref.items()}
    ok = [b for b, edge in best.values() if not edge]
    med = float(np.median(ok)) if ok else None
    agree = sum(abs(b - med) <= 6.0 for b in ok) if ok else 0
    br = np.asarray(ref["brenner"])
    contrast = float(br.max() / max(br.min(), 1e-18))
    row = {"y": y, "x": x, "truth_um": med, "contrast_brenner": contrast,
           "confident": bool(med is not None and agree >= 3), "peaks": {k: v[0] for k, v in best.items()}}
    # local registration: sharpest plane block inside the scan around the coarse position
    Y0, X0 = oy + y - MARGIN, ox + x - MARGIN
    if Y0 < 0 or X0 < 0 or Y0 + B + 2 * MARGIN > scan.shape[2] or X0 + B + 2 * MARGIN > scan.shape[3]:
        row["skip"] = "edge"
        return row
    win = np.asarray(scan[0, 0, Y0:Y0 + B + 2 * MARGIN, X0:X0 + B + 2 * MARGIN], np.float32)
    zb = int(np.argmax(br))
    m = ncc_fft(win, planes[zb])
    iy, ix = np.unravel_index(int(np.argmax(m)), m.shape)
    sb = win[iy:iy + B, ix:ix + B]
    sbn = (sb - sb.mean()) / (sb.std() + 1e-9)
    curve = []
    for p in planes:
        pn = (p - p.mean()) / (p.std() + 1e-9)
        curve.append(float(np.mean(sbn * pn)))
    zm, zedge = peak(zs, curve)
    row.update({"shift": [int(iy - MARGIN), int(ix - MARGIN)], "ncc_reg": float(m.max()), "ncc_curve": curve,
                "match_um": zm, "match_edge": zedge, "ncc_match": float(max(curve)),
                "sharpness_reached": float(metrics(sb)["brenner"] / br.max()),
                "err_um": (zm - med) if med is not None else None})
    return row


rows = []
for tag, L in sorted(loc.items()):
    S = L["slide"]
    _, scan = load(f"scan_{S}")
    ti, st = load(tag)
    zs = np.asarray(ti["z_um"], float)
    oy, ox = L["offset_half_px"]
    jobs = [(y, x) for y in range(0, ti["Y"] - B + 1, B) for x in range(0, ti["X"] - B + 1, B)]
    with ThreadPoolExecutor(16) as ex:
        res = list(ex.map(lambda a: score_block(scan, st, zs, oy, ox, *a), jobs))
    for r in res:
        r.update({"slide": S, "stack": tag})
    rows += res
    print(tag, len(res), "blocks", flush=True)

DOF_OWN = 2.24  # +-(lambda/NA^2 + e/(M NA))/2, lambda 0.46, NA 0.40, e 6.45 um, M 10.0
DOF_FS = 1.9


def ok(r):
    return (r.get("confident") and r["contrast_brenner"] >= 1.5 and "match_um" in r and r["ncc_match"] >= 0.5
            and not r["match_edge"])


use = [r for r in rows if ok(r)]
rng = np.random.default_rng(20261208)


def stats(rs):
    if not rs:
        return {"n": 0}
    e = np.array([r["err_um"] for r in rs])
    a = np.abs(e)
    sh = np.array([r["sharpness_reached"] for r in rs])
    boot = [np.mean(np.abs(rng.choice(e, e.size)) <= DOF_OWN) for _ in range(2000)]
    return {"n": int(e.size), "median_abs_um": float(np.median(a)), "signed_median_um": float(np.median(e)),
            "in_dof_own": float(np.mean(a <= DOF_OWN)),
            "in_dof_own_ci95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
            "in_dof_1p9": float(np.mean(a <= DOF_FS)), "within3": float(np.mean(a <= 3)),
            "within5": float(np.mean(a <= 5)), "p90_abs_um": float(np.percentile(a, 90)), "max_abs_um": float(a.max()),
            "sharpness_median": float(np.median(sh)), "sharp95": float(np.mean(sh >= 0.95))}


out = {"block_px": B, "um_per_px": 1.288, "blocks": len(rows), "scored": len(use),
       "excluded": {"edge": sum(1 for r in rows if r.get("skip") == "edge"),
                    "not_confident_or_low_contrast": sum(1 for r in rows if not (r.get("confident") and r["contrast_brenner"] >= 1.5)),
                    "low_match": sum(1 for r in rows if "match_um" in r and r.get("confident") and r["contrast_brenner"] >= 1.5
                                     and (r["ncc_match"] < 0.5 or r["match_edge"]))},
       "all": stats(use), "by_slide": {s: stats([r for r in use if r["slide"] == s]) for s in ("S2", "S3", "S4", "S5")},
       "by_stack": {t: stats([r for r in use if r["stack"] == t]) for t in sorted(loc)}, "rows": rows}
(WORK / f"vs120_focus_{B}.json").write_text(json.dumps(out, indent=1))
a = out["all"]
print(f"{len(rows)} blocks, {len(use)} scored; excluded {out['excluded']}")
print(f"ALL: median |err| {a['median_abs_um']:.2f} um, signed {a['signed_median_um']:+.2f}, in DOF +-{DOF_OWN} "
      f"{a['in_dof_own']*100:.0f}% [{a['in_dof_own_ci95'][0]*100:.0f}-{a['in_dof_own_ci95'][1]*100:.0f}], +-1.9 "
      f"{a['in_dof_1p9']*100:.0f}%, <=3 {a['within3']*100:.0f}%, p90 {a['p90_abs_um']:.1f}, max {a['max_abs_um']:.1f}; "
      f"sharpness median {a['sharpness_median']*100:.1f}%, >=95% {a['sharp95']*100:.0f}%")
for k, v in {**out["by_slide"], **out["by_stack"]}.items():
    if v["n"]:
        print(f"  {k:11s} n={v['n']:4d} median |err| {v['median_abs_um']:.2f} in DOF {v['in_dof_own']*100:3.0f}% "
              f"max {v['max_abs_um']:.1f} sharp>=95% {v['sharp95']*100:3.0f}%")
