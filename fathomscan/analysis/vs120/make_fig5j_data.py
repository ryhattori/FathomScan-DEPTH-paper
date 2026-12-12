"""Fig. 5j-m data: FathomScan against the Olympus VS120 on the same four slides at 10x.

Writes results/fig5j_data.json (read by fig5j_vs120.py). Reconstructed on 9 Dec 2026 from the three inline steps that
built the file on 8 Dec 2026 (the base; FathomScan's seam steps and the Holm correction; the absolute quartiles), in
the same order and with the same random seeds, so that it reproduces the file exactly.

    cd paper/analysis/vs120 && python make_fig5j_data.py [out.json]

Reads ../tenx_wholeslide_20261201.json (FathomScan's times), ../tenx_vs120_stacks.json (FathomScan's sharpness),
results/vs120_sharp.json, results/vs120_seams_S*.json and results/fs_seams_B*.json.
"""
import json
import sys

import numpy as np
from scipy.stats import mannwhitneyu

R = "results/"
OUT = sys.argv[1] if len(sys.argv) > 1 else R + "fig5j_data.json"

# ---- step 1 (8 Dec): times, sharpness, the VS120's seam steps and placement --------------------------------------
fs = json.load(open("../tenx_wholeslide_20261201.json"))["scans"]
fs_s = [s["seconds"] for s in fs]
vs_s = [1697.44, 1595.58, 1734.51, 1221.72]          # VS120 time to a stitched three-channel image per slide (s)
fsr = [r["sharpness_reached"] * 100 for r in json.load(open("../tenx_vs120_stacks.json"))["rows"]
       if r["confident"] and r["contrast_brenner"] >= 1.5]
vsr = [r["sharpness_reached"] * 100 for r in json.load(open(R + "vs120_sharp.json"))["rows"]
       if r["tissue"] >= .5 and r["contrast"] >= 1.2 and r["ncc_reg"] >= .3 and r["stack"] != "stack_S4_a"]
segs = []
for S in ("S2", "S3", "S4", "S5"):
    segs += [q for q in json.load(open(R + f"vs120_seams_{S}.json"))["segments"] if not (S == "S3" and q["dir"] == "y")]
rng = np.random.default_rng(5)
step, stats = {}, {}
for k in ("385", "473", "568"):
    for kind in ("seam", "control"):
        v = np.array([np.expm1(s["step"][k]) * 100 for s in segs if s["kind"] == kind and s["step"][k] is not None])
        step[f"{k}_{kind}"] = {"n": int(v.size), "q": np.percentile(v, [25, 50, 75]).tolist(),
                               "abs_median": float(np.median(np.abs(v))),
                               "dots": rng.choice(v, 300, replace=False).tolist()}
    a = [abs(np.expm1(s["step"][k])) for s in segs if s["kind"] == "seam" and s["step"][k] is not None]
    b = [abs(np.expm1(s["step"][k])) for s in segs if s["kind"] == "control" and s["step"][k] is not None]
    stats[f"step_{k}"] = float(mannwhitneyu(a, b).pvalue)
GOOD = {"stack_S2_b", "stack_S5_b", "stack_S5_c"}     # the three sharp reference stacks
pl = {kind: [s["place"]["err_um"] for s in segs if s["kind"] == kind and s["place"] and min(s["place"]["ncc"]) >= 0.6
             and s["place"]["stack"] in GOOD] for kind in ("seam", "control")}
stats["placement"] = float(mannwhitneyu(pl["seam"], pl["control"]).pvalue)
stats["sharpness"] = float(mannwhitneyu(fsr, vsr).pvalue)
j = {"note": "Fig. 5j data (8 Dec 2026), from analysis/vs120 (README). Step: signed brightness step across "
             "seams/midway lines, %, 300 dots sampled per box. Placement: the three sharp reference stacks.",
     "time_s": {"FathomScan": fs_s, "VS120": vs_s}, "sharpness_pct": {"FathomScan": fsr, "VS120": vsr},
     "step": step, "placement_um": pl, "p_mannwhitney": stats}
j = json.loads(json.dumps(j))                          # as written and read back on 8 Dec

# ---- step 2 (8 Dec): FathomScan's seam steps, FathomScan against the VS120, Holm over the panel's five tests ------
fsg, vsg = [], []
for B in ("B1", "B2", "B3", "B4"):
    fsg += json.load(open(R + f"fs_seams_{B}.json"))["segments"]
for S in ("S2", "S3", "S4", "S5"):
    vsg += [q for q in json.load(open(R + f"vs120_seams_{S}.json"))["segments"] if not (S == "S3" and q["dir"] == "y")]
rng = np.random.default_rng(20261208)


def vals(sg, kind, c):
    return np.array([np.expm1(s["step"][c]) * 100 for s in sg if s["kind"] == kind and s["step"][c] is not None])


for c in ("385", "473", "568"):
    for kind in ("seam", "control"):
        v = vals(fsg, kind, c)
        j["step"][f"{c}_fs_{kind}"] = {"n": int(v.size), "q": np.percentile(v, [25, 50, 75]).tolist(),
                                       "abs_median": float(np.median(np.abs(v))),
                                       "dots": rng.choice(v, 300, replace=False).round(3).tolist()}
    a, b = np.abs(vals(fsg, "seam", c)), np.abs(vals(vsg, "seam", c))
    j["p_mannwhitney"][f"step_fs_vs_{c}"] = float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
keys = ["sharpness", "step_fs_vs_385", "step_fs_vs_473", "step_fs_vs_568", "placement"]
p = np.array([j["p_mannwhitney"][k] for k in keys])
o = np.argsort(p)
h = np.empty(5)
run = 0
for r, i in enumerate(o):
    run = max(run, min(1, p[i] * (5 - r)))
    h[i] = run
j["p_holm"] = dict(zip(keys, h.tolist()))
j = json.loads(json.dumps(j))

# ---- step 3 (8 Dec): quartiles of the absolute step, for both instruments -----------------------------------------
for c in ("385", "473", "568"):
    for inst, sg in (("fs_", fsg), ("", vsg)):
        for kind in ("seam", "control"):
            v = np.abs(vals(sg, kind, c))
            j["step"][f"{c}_{inst}{kind}"]["q_abs"] = np.percentile(v, [25, 50, 75]).tolist()

json.dump(j, open(OUT, "w"))
print("wrote", OUT, {k: f"{v:.1e}" for k, v in j["p_holm"].items()})
