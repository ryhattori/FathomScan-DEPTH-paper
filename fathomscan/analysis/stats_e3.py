"""E3: four focus settings on the instrument, interleaved three times (PLAN_v2.md).

    python stats_e3.py

Arms: A default (audit after 4 trusted fields), B audit after 1, C no trust (verify
every field), D full sweep at every field. Ground truth benchmark/replicate/
truth_e3_385.json (Brenner; +/-40 um, 2 um; fields whose peak lies at a stack end or
whose curve is flat are reported, not dropped silently). Per arm: fraction of fields
in the depth of field and median |error| with 95% CIs by hierarchical bootstrap
(fields, then runs), scan time, and the measured focus time per field from each run's
own log ("seconds per field: ... focus X"). Pairs A-B, B-C, C-D and A-C: paired t over
the three cycles, Wilcoxon signed-rank over fields on the per-field mean |error|,
exact McNemar on per-field majority verdicts. Writes analysis/stats_e3.json.
"""
import glob
import json
import re
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
REP = HERE.parent / "benchmark" / "replicate"
RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
DOF, B = 10.0, 10_000
rng = np.random.default_rng(20261001)
ARMS = {"A": "default (audit after 4 trusted)", "B": "audit after 1 trusted",
        "C": "verify every field", "D": "full sweep every field"}

truth = {(f["row"], f["col"]): f for f in json.loads((REP / "truth_e3_385.json").read_text())["fields"]}
keys = sorted(k for k, t in truth.items() if not t["edge"]["brenner"] and t["contrast"]["brenner"] >= 1.2)
excluded = len(truth) - len(keys)
err, info = {}, {}
for arm in ARMS:
    m, runs = [], []
    for i in (1, 2, 3):
        tag = f"e3_{arm}{i}"
        acq = json.loads(Path(glob.glob(str(RUNS / tag / "scans" / "scan_*" / "area1" / "acquisition.json"))[0]).read_text())
        z = {(r["row"], r["col"]): r["actual_z_um"] for r in acq["records"] if r["channel"] == "385"}
        tiers = {}
        for r in acq["records"]:
            if r["channel"] == "385":
                tiers[r["fine_focus_mode"]] = tiers.get(r["fine_focus_mode"], 0) + 1
        log = (RUNS / tag / "data" / "fathomscan.log").read_text(encoding="utf-8", errors="replace")
        mf = re.search(r"seconds per field: .*?focus ([\d.]+)", log)
        mt = re.search(r"total (?:(\d+) min )?(\d+) s from Start", log)
        runs.append({"tag": tag, "scan_s": acq["summary"]["elapsed_s"],
                     "files_s": (int(mt.group(1) or 0) * 60 + int(mt.group(2))) if mt else None,
                     "focus_s_per_field": float(mf.group(1)) if mf else None, "tiers": tiers})
        m.append([abs(z[k] - truth[k]["best"]["brenner"]) for k in keys])
    err[arm] = np.array(m)
    info[arm] = runs


def hboot(e):
    n_run, n_f = e.shape
    fi = rng.integers(0, n_f, (B, n_f))
    ri = rng.integers(0, n_run, (B, n_run))
    vin, vmed = np.empty(B), np.empty(B)
    for b in range(B):
        s = e[ri[b]][:, fi[b]]
        vin[b], vmed[b] = (s <= DOF).mean(), np.median(s)
    return vin, vmed


ci = lambda v: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]
boots = {arm: hboot(e) for arm, e in err.items()}
out = {"n_fields": len(keys), "excluded_fields": excluded, "arms": {}, "pairs": {}}
print(f"E3: {len(keys)} fields scored ({excluded} without a measurable best plane), 3 runs per arm")
for arm, e in err.items():
    r = info[arm]
    row = {"label": ARMS[arm], "in_dof": float((e <= DOF).mean()), "in_dof_ci": ci(boots[arm][0]),
           "median_um": float(np.median(e)), "median_ci": ci(boots[arm][1]),
           "per_run_in_dof": (e <= DOF).mean(axis=1).tolist(),
           "scan_s": [x["scan_s"] for x in r], "files_s": [x["files_s"] for x in r],
           "focus_s_per_field": [x["focus_s_per_field"] for x in r], "tiers": [x["tiers"] for x in r]}
    out["arms"][arm] = row
    print(f"  {arm} {ARMS[arm]:32s} in DOF {100 * row['in_dof']:5.1f}% [{100 * row['in_dof_ci'][0]:.1f}, "
          f"{100 * row['in_dof_ci'][1]:.1f}]  median {row['median_um']:.1f} um [{row['median_ci'][0]:.1f}, "
          f"{row['median_ci'][1]:.1f}]  scan {np.mean(row['scan_s']):.0f} s (runs {', '.join(f'{v:.0f}' for v in row['scan_s'])}), "
          f"focus {np.mean([v for v in row['focus_s_per_field'] if v is not None]):.2f} s/field")
for a, b in (("A", "B"), ("B", "C"), ("C", "D"), ("A", "C")):
    ea, eb = err[a], err[b]
    pa, pb = (ea <= DOF).mean(axis=1), (eb <= DOF).mean(axis=1)
    t = stats.ttest_rel(pb, pa)
    w = stats.wilcoxon(eb.mean(axis=0), ea.mean(axis=0))
    ma, mb = (ea <= DOF).mean(axis=0) > 0.5, (eb <= DOF).mean(axis=0) > 0.5
    only_a, only_b = int(np.sum(ma & ~mb)), int(np.sum(~ma & mb))
    mc = float(stats.binomtest(min(only_a, only_b), only_a + only_b, 0.5).pvalue) if only_a + only_b else 1.0
    diff = boots[b][0] - boots[a][0]
    out["pairs"][f"{a}-{b}"] = {"diff_pp": float(100 * (pb.mean() - pa.mean())), "diff_ci_pp": [100 * x for x in ci(diff)],
                               "paired_t": float(t.statistic), "paired_p": float(t.pvalue),
                               "wilcoxon_p": float(w.pvalue), "mcnemar": [only_a, only_b, mc]}
    print(f"  {b} vs {a}: {100 * (pb.mean() - pa.mean()):+.1f} pp [{100 * ci(diff)[0]:.1f}, {100 * ci(diff)[1]:.1f}]; "
          f"paired t(2) = {t.statistic:.2f}, P = {t.pvalue:.3f}; Wilcoxon over fields P = {w.pvalue:.1e}; "
          f"McNemar {only_a}/{only_b}, P = {mc:.2e}")
(HERE / "stats_e3.json").write_text(json.dumps(out, indent=1))
