"""The released code (85838e1) at its defaults, 2 October 2026 evening: whole slide and time vs area.

    python current_runs_summary.py

Runs (experiments/current_runs.sh, same brain-section slide, focus on the tissue before each):
ws_cur1/2, the whole slide (168 fields); cur_size{1,4,12,40,108}_{a,b}. Times are Start to stitched
files, from each run's own log ("total ... from Start"). Focus: each field's capture height against
the z-stack ground truth taken right after (truth_ws_cur_385.json, +/-40 um in 2 um, Brenner; fields
at the stack's edge or with contrast below 1.2 unscored), for every run whose fields lie on the
whole-slide grid. Writes current_runs_summary.json next to this script.
"""
import glob
import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\current_2026-10-02")
LOGS = HERE.parent / "experiments" / "logs"
DOF = 10.0
rng = np.random.default_rng(0)


def total_s(tag):
    m = re.search(r"total (?:(\d+) min )?(\d+) s from Start: scanning (?:(\d+) min )?(\d+) s",
                  (LOGS / f"{tag}.out").read_text(encoding="utf-8", errors="replace"))
    tot = int(m.group(1) or 0) * 60 + int(m.group(2))
    scan = int(m.group(3) or 0) * 60 + int(m.group(4))
    return tot, scan


def acquisition(tag):
    return json.loads(Path(glob.glob(str(R / "fathomscan_runs" / tag / "scans" / "scan_*" / "area1" /
                                          "acquisition.json"))[0]).read_text())


truth = json.loads((R / "truth_ws_cur_385.json").read_text())["fields"]


def nearest_truth(x, y):
    t = min(truth, key=lambda f: (f["x"] - x) ** 2 + (f["y"] - y) ** 2)
    return t if (t["x"] - x) ** 2 + (t["y"] - y) ** 2 < 100.0 ** 2 else None


def field_times(acq):
    """Each field's time: from its first record to the next field's (record timestamps)."""
    from datetime import datetime
    first = {}
    for r in acq["records"]:
        t = datetime.fromisoformat(r["timestamp"]).timestamp()
        first[r["tile"]] = min(first.get(r["tile"], t), t)
    d = np.diff(np.sort(np.array(list(first.values()))))
    if len(d) == 0:
        return None
    q = np.percentile(d, [5, 25, 50, 75, 95])
    return {"n": int(len(d)), "mean": float(d.mean()), "sd": float(d.std(ddof=1)) if len(d) > 1 else 0.0,
            "p5": float(q[0]), "p25": float(q[1]), "median": float(q[2]), "p75": float(q[3]),
            "p95": float(q[4]), "max": float(d.max())}


def ci(v, stat=np.median, n=5000):
    v = np.asarray(v, float)
    b = [stat(rng.choice(v, len(v))) for _ in range(n)]
    return [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]


out = {"runs": {}, "notes": __doc__}
for tag in ["ws_cur1", "ws_cur2"] + [f"cur_size{n}_{r}" for r in "ab" for n in (1, 4, 12, 40, 108)]:
    acq = acquisition(tag)
    recs = [r for r in acq["records"] if r["channel"] == "385"]
    tot, scan = total_s(tag)
    errs, modes = [], {}
    for r in recs:
        t = nearest_truth(r["actual_x_um"], r["actual_y_um"])
        if t is None or t["edge"]["brenner"] or t["contrast"]["brenner"] < 1.2:
            continue
        e = r["actual_z_um"] - t["best"]["brenner"]
        errs.append(e)
        modes.setdefault((r.get("fine_focus_mode") or "").split("+")[0], []).append(abs(e))
    a = np.abs(errs)
    out["runs"][tag] = {
        "fields": len(recs), "total_s": tot, "scan_s": scan, "finish_s": tot - scan,
        "area_mm2": float(acq["grid"]["area_mm2"]),
        "trusted": sum(1 for r in recs if (r.get("fine_focus_mode") or "") == "trust"),
        "laser_locks": sum(1 for r in recs if r.get("laser_used")),
        "field_s": field_times(acq),
        "scored": len(a),
        "in_dof": float(np.mean(a <= DOF)) if len(a) else None,
        "in_dof_ci": ci(a <= DOF, np.mean) if len(a) > 1 else None,
        "median_abs_um": float(np.median(a)) if len(a) else None,
        "median_ci": ci(a) if len(a) > 1 else None,
        "tiers": {k: {"n": len(v), "in_dof": float(np.mean(np.array(v) <= DOF)),
                      "median_um": float(np.median(v))} for k, v in sorted(modes.items())},
    }
    r_ = out["runs"][tag]
    print(f"{tag:15s} {r_['fields']:4d} fields  {tot:4d} s total ({scan} scan + {tot - scan} finish)  "
          + (f"{r_['scored']} scored: {100 * r_['in_dof']:.1f}% in DOF "
             f"[{100 * r_['in_dof_ci'][0]:.1f}-{100 * r_['in_dof_ci'][1]:.1f}], median "
             f"{r_['median_abs_um']:.1f} um" if r_["scored"] else ""))

# time against fields: Start to files, and scanning alone
n = np.array([v["fields"] for v in out["runs"].values()], float)
for key in ("total_s", "scan_s"):
    t = np.array([v[key] for v in out["runs"].values()], float)
    A = np.c_[np.ones_like(n), n]
    (c0, c1), *_ = np.linalg.lstsq(A, t, rcond=None)
    res = t - A @ np.array([c0, c1])
    out[f"fit_{key}"] = {"intercept_s": float(c0), "s_per_field": float(c1),
                         "rms_residual_s": float(np.sqrt(np.mean(res ** 2))), "n_scans": int(len(t))}
    print(f"fit {key}: {c0:.1f} s + {c1:.3f} s/field (rms {np.sqrt(np.mean(res ** 2)):.1f} s, {len(t)} scans)")
fs = [v["finish_s"] for v in out["runs"].values()]
print(f"finishing (after the last field): {min(fs)}-{max(fs)} s")
(HERE / "current_runs_summary.json").write_text(json.dumps(out, indent=1))

# Supplementary Table 6 (released code), as Markdown
lines = ["## Supplementary Table 6 | Time against area, released code\n",
         "| Run | Fields | Area (mm²) | Scan (s) | To stitched files (s) | After the last field (s) | "
         "Scan per field (s) | Trusted fields | Laser locks | In depth of field |",
         "|---|---|---|---|---|---|---|---|---|---|"]
for tag, v in out["runs"].items():
    dof = (f"{100 * v['in_dof']:.1f}% ({100 * v['in_dof_ci'][0]:.1f}–{100 * v['in_dof_ci'][1]:.1f}), "
           f"n = {v['scored']}") if v["scored"] else "–"
    lines.append(f"| {tag} | {v['fields']} | {v['area_mm2']:.0f} | {v['scan_s']} | {v['total_s']} | "
                 f"{v['finish_s']} | {v['scan_s'] / v['fields']:.2f} | {v['trusted']} | {v['laser_locks']} | {dof} |")
ft = out["fit_total_s"]
lines += ["", f"FathomScan 85838e1 at its default settings (Fast: 2 × 2 binning; 4, 10 and 20 ms at 385, 473 and "
          f"568 nm; audit after every trusted field; laser autofocus for the first fields and recovery), "
          f"2 October 2026, focus put on the tissue before each scan. ws_cur1/2: the whole slide; cur_size: "
          f"regions centred on the slide. Least squares over the {ft['n_scans']} scans: {ft['intercept_s']:.1f} s + "
          f"{ft['s_per_field']:.3f} s per field from Start to stitched files (r.m.s. residual "
          f"{ft['rms_residual_s']:.1f} s). In depth of field: fields within ±10 µm of the Brenner best plane of "
          f"the z-stack ground truth taken after the series (truth_ws_cur_385; whole-slide grid only; 95% "
          f"bootstrap CI). Earlier versions: Supplementary Table 6 of draft 1 (release 61b3fb2).", ""]
(HERE / "supp_table6_current.md").write_text("\n".join(lines), encoding="utf-8")
print("wrote supp_table6_current.md")
