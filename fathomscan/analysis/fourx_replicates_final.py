"""4x final-code runs (385 at 1.0 x 5 ms, 3 ms focus frames; adapted from the 10x script). 10x: (2026-10-08, refitted 10x, FathomScan f38a6ea + the end-of-scan changes of that evening;
adapted from twentyx_replicates.py). Originally: 20x/0.75 runs (2026-10-07, default 20x focus profile, installed 20x calibration and flats) against 0.5-um
z-stack truths (+/-25 um, 3 ms, bin 2; truth = mean of the Brenner and FathomScan-score peaks), one truth per
section on a checkerboard of its fields. Per run: error statistics, in DOF (+/-0.66 um), sharpness reached
(each score at the imaged height over its stack maximum), the width of the sharpness plateau; replicates of
section 11 pooled with a bootstrap over fields.
    python twentyx_replicates.py [base=<campaign dir>] [run:truth ...]   -> twentyx_replicates.json"""
import glob
import json
import sys
from pathlib import Path

import numpy as np

OPTS = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
BASE = Path(OPTS.get("base", r"E:\Ryoma\FathomScan-data\obj4x_final"))
# the released code (8 Oct, f38a6ea: no weak-peak clamp): section 11 x3 and the 15-ms arms of the focus-exposure
# A/B on sections 9 and 5; set=campaign gives the runs of 7 Oct (clamp on, older code)
CAMPAIGN = [["s11_rep1", "s11_rep"], ["s11_rep2", "s11_rep"], ["s11_rep3", "s11_rep"], ["s9_rep1", "s9_rep"],
            ["s5_rep1", "s5_rep"]]
FINAL = [["s11_final1", "s11_final"], ["s11_final2", "s11_final"], ["s11_final3", "s11_final"], ["s9_clampoff", "s9_clamp"],
         ["s5_clampoff", "s5_clamp"]]
PAIRS = [a.split(":") for a in sys.argv[1:] if ":" in a and "=" not in a] or (
    CAMPAIGN if OPTS.get("set") == "campaign" else FINAL)
OUT = Path(__file__).resolve().parent / OPTS.get("out", "fourx_replicates_final.json")
DOF = 10.0
rng = np.random.default_rng(20261008)


def load(tag, tname):
    truth = json.loads((BASE / "truth" / f"truth_{tname}_385.json").read_text())
    rec = glob.glob(str(BASE / "fathomscan_runs" / tag / "scans" / "scan_*" / "area1" / "records.jsonl"))[0]
    recs = {(r["row"], r["col"]): r for r in map(json.loads, open(rec)) if r["channel"] == "385"}
    out = {}
    for f in truth["fields"]:
        k = (f["row"], f["col"])
        if k not in recs or f["edge"]["brenner"] or f["contrast"]["brenner"] < 1.5:
            continue
        hf = 0.5 * (f["best"]["brenner"] + f["best"]["fathomscan"])
        zs = np.array(f["zs"])
        b = np.array([q["brenner"] for q in f["scores"]])
        rel = {m: float(np.interp(recs[k]["actual_z_um"], zs, [q[m] for q in f["scores"]])
                        / max(q[m] for q in f["scores"])) for m in ("brenner", "fathomscan")}
        top = zs[b >= 0.95 * b.max()]
        out[k] = {"err": recs[k]["actual_z_um"] - hf, "rel": rel, "plateau95_um": float(top.max() - top.min()),
                  "spread": abs(f["best"]["brenner"] - f["best"]["fathomscan"])}
    return out


def stats(d):
    e = np.array([v["err"] for v in d.values()])
    a = np.abs(e)
    r = np.array([v["rel"]["brenner"] for v in d.values()])
    return {"n": int(e.size), "median_abs_um": float(np.median(a)), "signed_median_um": float(np.median(e)),
            "in_dof": float(np.mean(a <= DOF)), "within1p5": float(np.mean(a <= 1.5)),
            "within3": float(np.mean(a <= 3)), "within5": float(np.mean(a <= 5)),
            "sharpness_median": float(np.median(r)), "sharp95": float(np.mean(r >= 0.95)),
            "sharp90": float(np.mean(r >= 0.90)),
            "plateau95_median_um": float(np.median([v["plateau95_um"] for v in d.values()]))}


runs = {tag: load(tag, tn) for tag, tn in PAIRS}
res = {"base": str(BASE), "dof_um": DOF, "runs": {}}
for tag, d in runs.items():
    res["runs"][tag] = stats(d)
    s = res["runs"][tag]
    print(f"{tag:10s} n={s['n']:3d}  median {s['median_abs_um']:.2f} um  bias {s['signed_median_um']:+.2f}  "
          f"in DOF {100 * s['in_dof']:.0f}%  <=1.5 {100 * s['within1p5']:.0f}%  <=3 {100 * s['within3']:.0f}%  "
          f"sharpness {100 * s['sharpness_median']:.1f}%  >=0.95 {100 * s['sharp95']:.0f}%  "
          f"plateau {s['plateau95_median_um']:.1f} um")
reps = [t for t in runs if t.startswith("s11")]
if len(reps) > 1:
    common = sorted(set.intersection(*(set(runs[t]) for t in reps)))
    A = np.array([[abs(runs[t][k]["err"]) for t in reps] for k in common])
    R = np.array([[runs[t][k]["rel"]["brenner"] for t in reps] for k in common])
    boot = [np.mean(A[i] <= DOF) for i in (rng.integers(0, len(common), len(common)) for _ in range(4000))]
    bs = [np.mean(R[i] >= 0.95) for i in (rng.integers(0, len(common), len(common)) for _ in range(4000))]
    res["pooled_s11"] = {"fields": len(common), "runs": len(reps), "in_dof": float(np.mean(A <= DOF)),
                         "in_dof_ci95": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
                         "median_abs_um": float(np.median(A)), "sharp95": float(np.mean(R >= 0.95)),
                         "sharp95_ci95": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                         "run_to_run_sd_um_median": float(np.median(
                             [np.std([runs[t][k]["err"] for t in reps], ddof=1) for k in common]))}
    print("pooled section 11:", json.dumps(res["pooled_s11"]))
allf = [v for d in runs.values() for v in d.values()]
res["pooled_all"] = stats({i: v for i, v in enumerate(allf)})
print("all runs:", json.dumps(res["pooled_all"]))
OUT.write_text(json.dumps(res, indent=1))
