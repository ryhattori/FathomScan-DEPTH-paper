"""4x light A/B (8 Oct 2026): 385 nm at 0.12 with 15 ms focus frames (now), at 1.0 with 15 ms (bright) and at 1.0
with 3 ms (fast), on sections 9, 5, 10, 6, 11, each scored against one z-stack truth per section (+/-60 um, 2 um
steps, truth = mean of the Brenner and FathomScan-score peaks). Paired over fields: McNemar on in-DOF, Wilcoxon on
|error|; seconds of focus per field from each run's log.
    python fourx_light_ab.py   -> fourx_light_ab.json"""
import glob
import json
import re
from pathlib import Path

import numpy as np
from scipy.stats import binomtest, wilcoxon

BASE = Path(r"E:\Ryoma\FathomScan-data\obj4x_final")
SECTIONS = ["s9", "s5", "s10", "s6", "s11"]
ARMS = ["now", "bright", "fast"]
DOF = 10.0
OUT = Path(__file__).resolve().parent / "fourx_light_ab.json"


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
        out[k] = {"err": recs[k]["actual_z_um"] - hf,
                  "rel": float(np.interp(recs[k]["actual_z_um"], zs, b) / b.max())}
    return out


def focus_s(tag):
    log = (BASE / "fathomscan_runs" / tag / "data" / "fathomscan.log").read_text(errors="replace")
    m = re.findall(r"seconds per field: focus ([\d.]+).*?\(accounted [\d.]+ of ([\d.]+) wall", log)
    return (float(m[-1][0]), float(m[-1][1])) if m else (None, None)


res = {"dof_um": DOF, "sections": SECTIONS, "arms": {}, "paired": {}}
data = {a: {} for a in ARMS}
for s in SECTIONS:
    runs = {a: load(f"{s}_{a}", f"{s}_light") for a in ARMS}
    common = set.intersection(*(set(r) for r in runs.values()))
    for a in ARMS:
        for k in common:
            data[a][(s,) + k] = runs[a][k]
keys = sorted(data[ARMS[0]])
for a in ARMS:
    e = np.array([data[a][k]["err"] for k in keys])
    r = np.array([data[a][k]["rel"] for k in keys])
    fs = [x for x in (focus_s(f"{s}_{a}") for s in SECTIONS) if x[0] is not None]
    res["arms"][a] = {"n": len(keys), "in_dof": float(np.mean(np.abs(e) <= DOF)),
                      "median_abs_um": float(np.median(np.abs(e))), "bias_um": float(np.median(e)),
                      "within5": float(np.mean(np.abs(e) <= 5)), "sharp95": float(np.mean(r >= 0.95)),
                      "focus_s_per_field": float(np.mean([f for f, _ in fs])),
                      "wall_s_per_field": float(np.mean([w for _, w in fs]))}
for a, b in (("now", "bright"), ("now", "fast"), ("bright", "fast")):
    ea = np.array([abs(data[a][k]["err"]) for k in keys])
    eb = np.array([abs(data[b][k]["err"]) for k in keys])
    ia, ib = ea <= DOF, eb <= DOF
    n01, n10 = int(np.sum(~ia & ib)), int(np.sum(ia & ~ib))
    p_mc = binomtest(n01, n01 + n10).pvalue if n01 + n10 else 1.0
    try:
        p_w = float(wilcoxon(ea, eb).pvalue)
    except ValueError:
        p_w = 1.0
    res["paired"][f"{a}_vs_{b}"] = {"only_b_in_dof": n01, "only_a_in_dof": n10, "mcnemar_p": float(p_mc),
                                   "median_abs_diff_um": float(np.median(eb - ea)), "wilcoxon_p": p_w}
print(json.dumps(res, indent=1))
OUT.write_text(json.dumps(res, indent=1))
