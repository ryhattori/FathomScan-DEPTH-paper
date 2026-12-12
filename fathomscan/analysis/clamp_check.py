"""Does the weak-peak clamp (ScanConfig.focus_smooth_um, smooth_focus) help? (7 Oct 2026)

For every field a run clamped ("smoothed <raw> -> <applied>" in its log), compare the raw measurement and the
applied height against the z-stack truth (mean of the Brenner and FathomScan-score peaks): |error|, within the
depth of field, and the sharpness reached (Brenner at that height over the stack's best). Also the focus step
to the neighbours (the clamp's purpose: no weak-peak jumps across seams).

    python clamp_check.py <dof_um> <truth.json>[,<truth2.json>] <run dir> [<run dir> ...] [out=<json>]
"""
import json
import re
import sys
from pathlib import Path

import numpy as np

args = [a for a in sys.argv[1:] if "=" not in a]
OPTS = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
DOF = float(args[0])
truths = [json.loads(Path(p).read_text()) for p in args[1].split(",")]
runs = [Path(p) for p in args[2:]]
T = {}
for t in truths:
    for f in t["fields"]:
        if f["edge"]["brenner"] or f["contrast"]["brenner"] < 1.2:
            continue
        T.setdefault((f["row"], f["col"]), []).append(f)
PAT = re.compile(r"tile r(\d+)_c(\d+) fine focus .*?peak ([\d.]+)x.*?smoothed ([-\d.]+) -> ([-\d.]+)")
rows = []
for run in runs:
    log = run / "data" / "fathomscan.log"
    if not log.exists():
        continue
    rec = next(run.glob("scans/scan_*/area1/records.jsonl"), None)
    z = {}
    if rec is not None:
        z = {(r["row"], r["col"]): r["actual_z_um"] for r in map(json.loads, open(rec)) if r["channel"] == "385"}
    for line in open(log, encoding="utf-8", errors="replace"):
        m = PAT.search(line)
        if not m:
            continue
        k = (int(m.group(1)), int(m.group(2)))
        if k not in T:
            continue
        fs = T[k]
        truth = float(np.mean([0.5 * (f["best"]["brenner"] + f["best"]["fathomscan"]) for f in fs]))
        f = fs[0]
        zs = np.array(f["zs"])
        b = np.array([s["brenner"] for s in f["scores"]])
        raw, app = float(m.group(4)), float(m.group(5))
        nb = [z[q] for q in ((k[0] + 1, k[1]), (k[0] - 1, k[1]), (k[0], k[1] + 1), (k[0], k[1] - 1)) if q in z]
        rows.append({"run": run.name, "rc": list(k), "contrast": float(m.group(3)), "raw_err": raw - truth,
                     "applied_err": app - truth,
                     "raw_sharp": float(np.interp(raw, zs, b) / b.max()),
                     "applied_sharp": float(np.interp(app, zs, b) / b.max()),
                     "raw_step": float(np.median([abs(raw - v) for v in nb])) if nb else None,
                     "applied_step": float(np.median([abs(app - v) for v in nb])) if nb else None})
if not rows:
    raise SystemExit("no clamped fields with a truth")
ra = np.abs([r["raw_err"] for r in rows])
aa = np.abs([r["applied_err"] for r in rows])
rs = np.array([r["raw_sharp"] for r in rows])
as_ = np.array([r["applied_sharp"] for r in rows])
st = [(r["raw_step"], r["applied_step"]) for r in rows if r["raw_step"] is not None]
res = {"dof_um": DOF, "fields": len(rows), "runs": len({r["run"] for r in rows}),
       "median_abs_err_um": {"raw": float(np.median(ra)), "applied": float(np.median(aa))},
       "in_dof": {"raw": float(np.mean(ra <= DOF)), "applied": float(np.mean(aa <= DOF))},
       "sharp95": {"raw": float(np.mean(rs >= 0.95)), "applied": float(np.mean(as_ >= 0.95))},
       "raw_closer": float(np.mean(ra < aa)),
       "neighbour_step_um": {"raw": float(np.median([s[0] for s in st])), "applied": float(np.median([s[1] for s in st]))},
       "rows": rows}
print(f"{res['fields']} clamped fields in {res['runs']} runs: |err| raw {res['median_abs_err_um']['raw']:.2f} vs applied "
      f"{res['median_abs_err_um']['applied']:.2f} um; in +/-{DOF:g} raw {100 * res['in_dof']['raw']:.0f}% vs applied "
      f"{100 * res['in_dof']['applied']:.0f}%; >=0.95 sharpness raw {100 * res['sharp95']['raw']:.0f}% vs applied "
      f"{100 * res['sharp95']['applied']:.0f}%; raw closer in {100 * res['raw_closer']:.0f}%; step to neighbours raw "
      f"{res['neighbour_step_um']['raw']:.1f} vs applied {res['neighbour_step_um']['applied']:.1f} um")
if "out" in OPTS:
    (Path(__file__).resolve().parent / OPTS["out"]).write_text(json.dumps(res, indent=1))
