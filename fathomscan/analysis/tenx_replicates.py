"""10x replicates of section 8 (2026-10-06, final code 815f269): focus error per run against each run's own
1-um z-stack truth (truth = mean of the Brenner and FathomScan-score peaks), pooled with a bootstrap over
fields, the worst fields, and the truth's own repeatability (the same field's truth across runs).
    python tenx_replicates.py [tags...]   -> tenx_replicates.json"""
import glob
import json
import sys
from pathlib import Path

import numpy as np

Z = Path(r"E:\Ryoma\FathomScan-data\from_Z_FathomScan-data\obj10x_2026-10-06")
TAGS = [a for a in sys.argv[1:] if "=" not in a] or ["s8_rep1", "s8_rep2", "s8_rep3"]
OUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("out=")), "tenx_replicates.json")
DOF = 1.9
rng = np.random.default_rng(20261006)


C = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\obj10x_2026-10-06")


def load(tag):
    base = Z if (Z / "truth" / f"truth_{tag}_385.json").exists() else C   # runs kept on C: (Z: full)
    truth = json.loads((base / "truth" / f"truth_{tag}_385.json").read_text())
    rec = glob.glob(str(base / "fathomscan_runs" / tag / "scans" / "scan_*" / "area1" / "records.jsonl"))[0]
    recs = {(r["row"], r["col"]): r for r in map(json.loads, open(rec)) if r["channel"] == "385"}
    out = {}
    for f in truth["fields"]:
        k = (f["row"], f["col"])
        if f["edge"]["brenner"] or f["contrast"]["brenner"] < 1.5:
            continue
        hf = 0.5 * (f["best"]["brenner"] + f["best"]["fathomscan"])
        # sharpness reached: each score at the imaged height (interpolated in the stack) over its best
        zs = np.array(f["zs"])
        rel = {m: float(np.interp(recs[k]["actual_z_um"], zs, [q[m] for q in f["scores"]])
                        / max(q[m] for q in f["scores"])) for m in ("brenner", "fathomscan")}
        out[k] = {"err": recs[k]["actual_z_um"] - hf, "truth": hf, "mode": recs[k].get("fine_focus_mode"),
                  "spread": abs(f["best"]["brenner"] - f["best"]["fathomscan"]), "rel": rel}
    return out


runs = {t: load(t) for t in TAGS}
res = {"runs": {}, "dof_um": DOF}
for t, d in runs.items():
    e = np.abs([v["err"] for v in d.values()])
    res["runs"][t] = {"n": len(e), "in_dof": float(np.mean(e <= DOF)), "within5": float(np.mean(e <= 5)),
                      "median_um": float(np.median(e)), "signed_median_um": float(np.median([v["err"] for v in d.values()]))}
    print(t, res["runs"][t])
common = sorted(set.intersection(*(set(d) for d in runs.values())))
E = np.array([[runs[t][k]["err"] for t in TAGS] for k in common])        # fields x runs
A = np.abs(E)
boot = []
for _ in range(5000):
    idx = rng.integers(0, len(common), len(common))
    boot.append(np.mean(A[idx] <= DOF))
res["pooled"] = {"fields": len(common), "in_dof": float(np.mean(A <= DOF)),
                 "in_dof_ci95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
                 "within5": float(np.mean(A <= 5)), "median_um": float(np.median(A)),
                 "per_run_in_dof_sd": float(np.std([res["runs"][t]["in_dof"] for t in TAGS], ddof=1))}
print("pooled", res["pooled"])
worst = sorted(common, key=lambda k: -A[common.index(k)].mean())[:5]
res["worst_fields"] = [{"field": f"r{k[0]:02d}c{k[1]:02d}", "errs_um": E[common.index(k)].round(1).tolist(),
                        "modes": [runs[t][k]["mode"] for t in TAGS],
                        "truth_metric_spread_um": [round(runs[t][k]["spread"], 1) for t in TAGS]} for k in worst]
for w in res["worst_fields"]:
    print("worst", w)
T = np.array([[runs[t][k]["truth"] for t in TAGS] for k in common])
dev = T - T.mean(1, keepdims=True)
res["truth_repeatability"] = {"sd_um_per_field_median": float(np.median(T.std(1, ddof=1))),
                              "drift_between_runs_um": [float(np.median(dev[:, i])) for i in range(len(TAGS))]}
print("truth repeatability", res["truth_repeatability"])
same = np.mean(np.all(A <= DOF, 1)), np.mean(np.all(A > DOF, 1))
res["consistency"] = {"in_dof_all_runs": float(same[0]), "out_all_runs": float(same[1])}
print("fields in DOF in every run %.0f%%, out in every run %.0f%%" % (100 * same[0], 100 * same[1]))
R = np.array([[runs[t][k]["rel"]["brenner"] for t in TAGS] for k in common])
RF = np.array([[runs[t][k]["rel"]["fathomscan"] for t in TAGS] for k in common])
res["sharpness_reached"] = {"brenner_median": float(np.median(R)), "brenner_ge_0.95": float(np.mean(R >= 0.95)),
                            "brenner_ge_0.90": float(np.mean(R >= 0.90)), "own_score_ge_0.95": float(np.mean(RF >= 0.95)),
                            "worst": float(R.min())}
print("sharpness reached (score at the imaged height / its best):", res["sharpness_reached"])
Path(__file__).with_name(OUT).write_text(json.dumps(res, indent=1))
