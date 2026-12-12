"""Statistics for the comparisons already measured on the benchmark slide.

    python stats_existing.py

1. Focus A/B (3 + 3 interleaved runs, 108 fields, truth_ab_385): per-run
   values; the paired difference over the three interleaved pairs (paired t);
   per field, the mean |error| over each arm's runs compared by the Wilcoxon
   signed-rank test, and the fraction in focus by the exact McNemar test on
   each field's majority verdict; 95 % CIs by hierarchical bootstrap
   (fields resampled, then runs within each arm), 10,000 resamples.
2. Ground-truth precision: the 12 fields stacked twice (drift checks) - the
   difference between the two best planes; and per field the spread of the
   four standard measures about their consensus (saved stacks).
3. Seam placement (rep3 vs cal1, the same 192 seams): medians with bootstrap
   CIs over seams; paired Wilcoxon on the seams scored in both.
4. The lattice calibration over nine scans: mean and s.d. (from the per-scan
   values printed by apply_lattice_calibration.py).
Writes analysis/stats_existing.json.
"""
import glob
import json
import math
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
REP = HERE.parent / "benchmark" / "replicate"
RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
DOF, B = 10.0, 10_000
rng = np.random.default_rng(20261001)
out = {}

# ---------------------------------------------------------------- 1. focus A/B
truth = {(f["row"], f["col"]): f for f in json.loads((REP / "truth_ab_385.json").read_text())["fields"]}
keys = sorted(k for k, t in truth.items() if not t["edge"]["brenner"] and t["contrast"]["brenner"] >= 1.2)
err = {}
for arm, tags in (("release", ["ab_rel1", "ab_rel2", "ab_rel3"]), ("pooled", ["ab_dev1", "ab_dev2", "ab_dev3"])):
    m = []
    for tag in tags:
        acq = json.loads(Path(glob.glob(str(RUNS / tag / "scans" / "scan_*" / "area1" / "acquisition.json"))[0]).read_text())
        z = {(r["row"], r["col"]): r["actual_z_um"] for r in acq["records"] if r["channel"] == "385"}
        m.append([abs(z[k] - truth[k]["best"]["brenner"]) for k in keys])
    err[arm] = np.array(m)                                   # (runs, fields)
per_run = {arm: {"in_dof": (e <= DOF).mean(axis=1).tolist(), "median_um": np.median(e, axis=1).tolist()}
           for arm, e in err.items()}
d_pair = (err["pooled"] <= DOF).mean(axis=1) - (err["release"] <= DOF).mean(axis=1)
t_pair = stats.ttest_rel((err["pooled"] <= DOF).mean(axis=1), (err["release"] <= DOF).mean(axis=1))
fm = {arm: e.mean(axis=0) for arm, e in err.items()}          # per-field mean |error|
w = stats.wilcoxon(fm["pooled"], fm["release"])
maj = {arm: (e <= DOF).mean(axis=0) > 0.5 for arm, e in err.items()}
b01 = int(np.sum(maj["release"] & ~maj["pooled"]))           # in focus only under the release
b10 = int(np.sum(~maj["release"] & maj["pooled"]))           # in focus only pooled
mcnemar_p = float(stats.binomtest(min(b01, b10), b01 + b10, 0.5).pvalue) if b01 + b10 else 1.0


def hboot(e):
    """Hierarchical bootstrap: fields, then runs within the arm."""
    n_run, n_f = e.shape
    fi = rng.integers(0, n_f, (B, n_f))
    ri = rng.integers(0, n_run, (B, n_run))
    vals_in, vals_med = np.empty(B), np.empty(B)
    for b in range(B):
        s = e[ri[b]][:, fi[b]]
        vals_in[b] = (s <= DOF).mean()
        vals_med[b] = np.median(s)
    return vals_in, vals_med


bi_r, bm_r = hboot(err["release"])
bi_p, bm_p = hboot(err["pooled"])
ci = lambda v: [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]
out["focus_ab"] = {
    "n_fields": len(keys), "n_runs_per_arm": 3, "per_run": per_run,
    "in_dof": {"release": float((err["release"] <= DOF).mean()), "release_ci": ci(bi_r),
               "pooled": float((err["pooled"] <= DOF).mean()), "pooled_ci": ci(bi_p),
               "difference_ci": ci(bi_p - bi_r)},
    "median_um": {"release": float(np.median(err["release"])), "release_ci": ci(bm_r),
                  "pooled": float(np.median(err["pooled"])), "pooled_ci": ci(bm_p),
                  "difference_ci": ci(bm_p - bm_r)},
    "paired_runs": {"difference_pp": (100 * d_pair).tolist(), "t": float(t_pair.statistic),
                    "p": float(t_pair.pvalue), "df": 2},
    "per_field_wilcoxon": {"W": float(w.statistic), "p": float(w.pvalue),
                           "median_mean_abs_err_release": float(np.median(fm["release"])),
                           "median_mean_abs_err_pooled": float(np.median(fm["pooled"]))},
    "per_field_mcnemar": {"release_only": b01, "pooled_only": b10, "p_exact": mcnemar_p},
}
fa = out["focus_ab"]
print(f"A/B, {len(keys)} fields x 3 runs per arm:")
print(f"  in DOF: release {100 * fa['in_dof']['release']:.1f}% [{100 * fa['in_dof']['release_ci'][0]:.1f}, "
      f"{100 * fa['in_dof']['release_ci'][1]:.1f}], pooled {100 * fa['in_dof']['pooled']:.1f}% "
      f"[{100 * fa['in_dof']['pooled_ci'][0]:.1f}, {100 * fa['in_dof']['pooled_ci'][1]:.1f}]; difference "
      f"+{100 * (fa['in_dof']['pooled'] - fa['in_dof']['release']):.1f} pp "
      f"[{100 * fa['in_dof']['difference_ci'][0]:.1f}, {100 * fa['in_dof']['difference_ci'][1]:.1f}]")
print(f"  median |error|: {fa['median_um']['release']:.1f} [{fa['median_um']['release_ci'][0]:.1f}, "
      f"{fa['median_um']['release_ci'][1]:.1f}] -> {fa['median_um']['pooled']:.1f} "
      f"[{fa['median_um']['pooled_ci'][0]:.1f}, {fa['median_um']['pooled_ci'][1]:.1f}] um")
print(f"  paired runs: +{', +'.join(f'{v:.1f}' for v in fa['paired_runs']['difference_pp'])} pp; "
      f"t(2) = {fa['paired_runs']['t']:.1f}, P = {fa['paired_runs']['p']:.3f}")
print(f"  per field: Wilcoxon W = {w.statistic:.0f}, P = {w.pvalue:.1e}; McNemar {b01} vs {b10} fields, "
      f"exact P = {mcnemar_p:.1e}")

# ------------------------------------------------------- 2. ground-truth precision
gt = {}
for main, drift in (("truth_rep_385.json", "truth_rep_drift_385.json"), ("truth_ab_385.json", "truth_ab_drift_385.json")):
    a = {(f["row"], f["col"]): f for f in json.loads((REP / main).read_text())["fields"]}
    dd = [f["best"]["brenner"] - a[(f["row"], f["col"])]["best"]["brenner"]
          for f in json.loads((REP / drift).read_text())["fields"]]
    gt[main] = {"n": len(dd), "median_diff_um": float(np.median(dd)), "sd_um": float(np.std(dd, ddof=1)),
                "range_um": [float(min(dd)), float(max(dd))]}
ev = json.loads((HERE / "focus_score_eval_dev.json").read_text())["fields"]
spread = [float(np.median([abs(v - f["consensus"]) for v in f["reference"].values()])) for f in ev]
gt["four_measure_spread"] = {"median_um": float(np.median(spread)), "p90_um": float(np.percentile(spread, 90))}
out["ground_truth"] = gt
print("ground truth: re-stack difference (12 fields) "
      + "; ".join(f"{k}: median {v['median_diff_um']:+.1f}, s.d. {v['sd_um']:.1f} um" for k, v in gt.items()
                  if k.startswith("truth"))
      + f"; four measures about their consensus, median {gt['four_measure_spread']['median_um']:.2f} um "
        f"(90th pct. {gt['four_measure_spread']['p90_um']:.2f})")

# ------------------------------------------------------------------ 3. seams
seams = {}
s_by = {}
for tag in ("rep3", "cal1"):
    d = json.loads((HERE / f"seam_truth_{tag}.json").read_text())["seams"]
    s_by[tag] = {(tuple(s["a"]), tuple(s["b"])): s for s in d}
for key, name in (("stage_err_um", "stage"), ("fathomscan_err_um", "stitched file")):
    row = {}
    for tag in ("rep3", "cal1"):
        v = np.array([math.hypot(*s[key]) for s in s_by[tag].values() if key in s])
        bs = np.median(v[rng.integers(0, len(v), (B, len(v)))], axis=1)
        row[tag] = {"n": int(len(v)), "median_um": float(np.median(v)), "ci": ci(bs)}
    both = [k for k in s_by["rep3"] if key in s_by["rep3"][k] and key in s_by["cal1"].get(k, {})]
    a1 = [math.hypot(*s_by["rep3"][k][key]) for k in both]
    a2 = [math.hypot(*s_by["cal1"][k][key]) for k in both]
    wt = stats.wilcoxon(a2, a1)
    row["paired"] = {"n": len(both), "W": float(wt.statistic), "p": float(wt.pvalue)}
    seams[name] = row
    print(f"seams, {name}: {row['rep3']['median_um']:.2f} [{row['rep3']['ci'][0]:.2f}, {row['rep3']['ci'][1]:.2f}] "
          f"-> {row['cal1']['median_um']:.2f} [{row['cal1']['ci'][0]:.2f}, {row['cal1']['ci'][1]:.2f}] um; "
          f"paired over {len(both)} seams, Wilcoxon P = {wt.pvalue:.1e}")
out["seams"] = seams

# ------------------------------------------------------------- 4. calibration
lat = {"fov_scale": [0.979385, 0.979370, 0.979415, 0.979364, 0.979332, 0.979393, 0.979340, 0.979376, 0.979356],
       "ratio": [0.999792, 0.999777, 0.999744, 0.999814, 0.999825, 0.999783, 0.999799, 0.999803, 0.999767],
       "angle_deg": [-0.0829, -0.0835, -0.0843, -0.0824, -0.0839, -0.0846, -0.0830, -0.0835, -0.0838]}
out["calibration_9_scans"] = {k: {"mean": float(np.mean(v)), "sd": float(np.std(v, ddof=1)),
                                  "ci_mean": [float(np.mean(v) - 2.306 * np.std(v, ddof=1) / 3),
                                              float(np.mean(v) + 2.306 * np.std(v, ddof=1) / 3)]}
                              for k, v in lat.items()}
c = out["calibration_9_scans"]
print(f"calibration, 9 scans: fov scale {c['fov_scale']['mean']:.6f} +/- {c['fov_scale']['sd']:.6f} (s.d.); "
      f"ratio {c['ratio']['mean']:.6f} +/- {c['ratio']['sd']:.6f}; angle {c['angle_deg']['mean']:.4f} +/- "
      f"{c['angle_deg']['sd']:.4f} deg; 95% CI of the mean angle [{c['angle_deg']['ci_mean'][0]:.4f}, "
      f"{c['angle_deg']['ci_mean'][1]:.4f}]")
(HERE / "stats_existing.json").write_text(json.dumps(out, indent=1))
