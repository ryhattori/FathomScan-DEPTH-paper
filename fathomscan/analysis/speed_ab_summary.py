"""The whole-slide speed changes against the release, on the microscope (2-3 October 2026).

    python speed_ab_summary.py            # the A/B: spd_* against truth_speed_385
    python speed_ab_summary.py fin        # the final batch: fin_* against truth_speed2_385
    python speed_ab_summary.py r2         # speed round 2: r2_* against truth_speed3_385

experiments/speed_ab.sh: 15 whole-slide scans (168 fields, 1,272 mm²) of the brain-section slide,
released code 85838e1 ("old", n = 5) and the new code ("new", n = 10: the image seeds the run at the
grid's middle when the first field is empty, no laser relight after a field with nothing to focus on,
mid-scan locks capped at 3 s) interleaved O N N O N N ..., focus put on the tissue before each, then a
z-stack ground truth of the grid (truth_speed_385.json; +/-40 um in 2 um, 385 nm; Brenner; fields at
the stack's edge or with contrast below 1.2 unscored); then the 1-108-field series on the new code.

Per scan: Start to stitched files, scanning, after the last field, Start to the first field saved,
the laser's on-periods, the per-phase seconds per field from the scan's own log, and the fraction of
scored fields within the depth of field (+/-10 um) with a bootstrap CI. Between arms: Welch's t-test
and the Mann-Whitney U test on the per-scan values, and for the in-focus fraction two one-sided tests
against the +/-5-point equivalence margin fixed in PLAN_v2 (90% CI of the difference inside it).
Writes speed_ab_summary.json and supp_table_speed.md next to this script.
"""
import glob
import json
import re
import sys
from datetime import datetime
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
R = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\speed_2026-10-02")
LOGS = HERE.parent / "experiments" / "logs"
DOF = 10.0
AREA = 1272.45
rng = np.random.default_rng(1)
PREFIX = sys.argv[1] if len(sys.argv) > 1 else "spd"
TRUTH = R / {"fin": "truth_speed2_385.json", "r2": "truth_speed3_385.json"}.get(PREFIX, "truth_speed_385.json")
if not TRUTH.exists():                     # while a run is still going: the latest truth there is
    for alt in (R / "truth_speed_385.json",
                Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\current_2026-10-02\truth_ws_cur_385.json")):
        if alt.exists():
            TRUTH = alt
            break
OUT = {"spd": "speed_ab_summary", "fin": "final_summary", "r2": "r2_summary"}[PREFIX]
truth = json.loads(TRUTH.read_text())["fields"]


def ts(line):
    return datetime.strptime(line[:23], "%Y-%m-%d %H:%M:%S,%f").timestamp()


def nearest_truth(x, y):
    t = min(truth, key=lambda f: (f["x"] - x) ** 2 + (f["y"] - y) ** 2)
    return t if (t["x"] - x) ** 2 + (t["y"] - y) ** 2 < 100.0 ** 2 else None


def phases(log_lines):
    line = next((ln for ln in log_lines if "seconds per field:" in ln), "")
    vals = dict((k, float(v)) for k, v in re.findall(r"([a-z_]+) (\d+\.\d+)", line.split("seconds per field:")[-1]))
    m = re.search(r"of (\d+\.\d+) wall clock", line)
    wall = float(m.group(1)) if m else float("nan")
    out = {k: vals.get(k, 0.0) for k in ("focus", "capture", "move", "laser", "settle")}
    out["other"] = wall - sum(out.values())        # grab and lamp switching overlap the capture
    out["wall"] = wall
    return out


def boot(v, stat, n=5000):
    v = np.asarray(v, float)
    b = [stat(rng.choice(v, len(v))) for _ in range(n)]
    return [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]


def scan(tag):
    run = R / "fathomscan_runs" / tag
    acq_p = glob.glob(str(run / "scans" / "scan_*" / "area1" / "acquisition.json"))
    if not acq_p:
        return None
    acq = json.loads(Path(acq_p[0]).read_text())
    log = (run / "data" / "fathomscan.log").read_text(encoding="utf-8", errors="replace").splitlines()
    out_txt = (LOGS / f"{tag}.out").read_text(encoding="utf-8", errors="replace")
    m = re.search(r"total (?:(\d+) min )?(\d+) s from Start: scanning (?:(\d+) min )?(\d+) s", out_txt)
    if not m:
        return None
    total = int(m.group(1) or 0) * 60 + int(m.group(2))
    scan_s = int(m.group(3) or 0) * 60 + int(m.group(4))
    t0 = next(ts(ln) for ln in log if "scan started" in ln)
    recs = [r for r in acq["records"] if r["channel"] == "385"]
    first_saved = min(datetime.fromisoformat(r["timestamp"]).timestamp() for r in acq["records"]) - t0
    on, laser = None, []
    for ln in log:
        if "switching it on for this measurement" in ln:
            on = ts(ln)
        elif "laser switched back off" in ln and on is not None:
            laser.append(ts(ln) - on)
            on = None
    errs = []
    for r in recs:
        t = nearest_truth(r["actual_x_um"], r["actual_y_um"])
        if t is None or t["edge"]["brenner"] or t["contrast"]["brenner"] < 1.2:
            continue
        errs.append(r["actual_z_um"] - t["best"]["brenner"])
    a = np.abs(errs)
    return {"tag": tag, "arm": "new" if "_new_" in tag else "old", "fields": len(recs),
            "total_s": total, "scan_s": scan_s, "finish_s": total - scan_s,
            "first_field_s": float(first_saved), "laser_periods": len(laser),
            "laser_s": float(sum(laser)), "phases": phases(log),
            "throughput_mm2_s": AREA / scan_s, "scored": int(len(a)),
            "in_dof": float(np.mean(a <= DOF)), "in_dof_ci": boot(a <= DOF, np.mean),
            "median_abs_um": float(np.median(a)), "abs_err": a.tolist()}


runs = [s for s in (scan(Path(p).name) for p in
                    sorted(glob.glob(str(R / "fathomscan_runs" / f"{PREFIX}_*_[0-9][0-9]"))))
        if s is not None]
arms = {k: [r for r in runs if r["arm"] == k] for k in ("old", "new")}
out = {"truth": str(TRUTH), "runs": runs, "arms": {}, "tests": {}}
for k, v in arms.items():
    if not v:
        continue
    out["arms"][k] = {key: {"median": float(np.median([r[key] for r in v])),
                            "mean": float(np.mean([r[key] for r in v])),
                            "sd": float(np.std([r[key] for r in v], ddof=1)) if len(v) > 1 else 0.0,
                            "min": float(min(r[key] for r in v)), "max": float(max(r[key] for r in v))}
                      for key in ("total_s", "scan_s", "finish_s", "first_field_s", "laser_s",
                                  "laser_periods", "throughput_mm2_s", "in_dof", "median_abs_um")}
    out["arms"][k]["n"] = len(v)
    pooled = np.concatenate([r["abs_err"] for r in v])
    out["arms"][k]["pooled_in_dof"] = float(np.mean(pooled <= DOF))
    out["arms"][k]["pooled_median_um"] = float(np.median(pooled))
for k, v in arms.items():
    print(f"{k}: n={len(v)}  " + "  ".join(
        f"{r['tag'][-2:]}:{r['total_s']}s/{100 * r['in_dof']:.0f}%" for r in v))
if len(arms["old"]) > 1 and len(arms["new"]) > 1:
    for key in ("total_s", "scan_s", "first_field_s", "laser_s", "in_dof", "median_abs_um"):
        o = np.array([r[key] for r in arms["old"]]); n = np.array([r[key] for r in arms["new"]])
        t = stats.ttest_ind(n, o, equal_var=False)
        u = stats.mannwhitneyu(n, o, alternative="two-sided")
        out["tests"][key] = {"diff_mean": float(n.mean() - o.mean()), "welch_p": float(t.pvalue),
                             "mannwhitney_p": float(u.pvalue)}
        print(f"  {key:16s} new - old {n.mean() - o.mean():+8.2f}  Welch P = {t.pvalue:.2g}, "
              f"Mann-Whitney P = {u.pvalue:.2g}")
    # equivalence of the in-focus fraction, margin +/-5 points (TOST, Welch)
    o = np.array([r["in_dof"] for r in arms["old"]]); n = np.array([r["in_dof"] for r in arms["new"]])
    d = n.mean() - o.mean()
    se = np.sqrt(n.var(ddof=1) / len(n) + o.var(ddof=1) / len(o))
    df = se ** 4 / ((n.var(ddof=1) / len(n)) ** 2 / (len(n) - 1) + (o.var(ddof=1) / len(o)) ** 2 / (len(o) - 1))
    lo90, hi90 = d - stats.t.ppf(0.95, df) * se, d + stats.t.ppf(0.95, df) * se
    p_lo = 1 - stats.t.cdf((d + 0.05) / se, df)
    p_hi = stats.t.cdf((d - 0.05) / se, df)
    out["tests"]["in_dof_tost"] = {"diff": float(d), "ci90": [float(lo90), float(hi90)], "margin": 0.05,
                                   "p": float(max(p_lo, p_hi)), "equivalent": bool(lo90 > -0.05 and hi90 < 0.05)}
    print(f"  in-focus difference {100 * d:+.1f} points, 90% CI {100 * lo90:+.1f} to {100 * hi90:+.1f}; "
          f"TOST P = {max(p_lo, p_hi):.2g} against +/-5 points")
for r in runs:
    r.pop("abs_err")
(HERE / f"{OUT}.json").write_text(json.dumps(out, indent=1))

lines = ["## Supplementary Table 8 | Whole slide: the speed changes against the release\n",
         "| Scan | Code | Start to files (s) | Scanning (s) | After last field (s) | Start to first field (s) | "
         "Laser on (s, periods) | Focus / capture / move / laser / other (s per field) | In depth of field |",
         "|---|---|---|---|---|---|---|---|---|"]
for r in runs:
    ph = r["phases"]
    lines.append(f"| {r['tag']} | {'85838e1' if r['arm'] == 'old' else 'new'} | {r['total_s']} | {r['scan_s']} | "
                 f"{r['finish_s']} | {r['first_field_s']:.1f} | {r['laser_s']:.1f} ({r['laser_periods']}) | "
                 f"{ph['focus']:.2f} / {ph['capture']:.2f} / {ph['move']:.2f} / {ph['laser']:.2f} / {ph['other']:.2f} | "
                 f"{100 * r['in_dof']:.1f}% ({100 * r['in_dof_ci'][0]:.1f}–{100 * r['in_dof_ci'][1]:.1f}), n = {r['scored']} |")
lines += ["", "Whole slide of 12 mouse brain sections, 168 fields, 3 channels, default settings; old and new "
          "interleaved; ground truth taken after the scans (" + TRUTH.name + "). Statistics: speed_ab_summary.json.", ""]
(HERE / f"supp_table_{OUT}.md").write_text("\n".join(lines), encoding="utf-8")
print(f"wrote {OUT}.json, supp_table_{OUT}.md")
