"""Focus across the example slide (default settings, 108 fields).

    python example_focus.py [scan area folder]

The example scan is cal1 (scan_20260930_224706: commit ef89dae - the pooled
focus score and the lattice calibration - 30 Sep 2026, 22:47); until that
evening it was example_head (scan_20260930_123705, release 61b3fb2).

Per field: the height focus settled at, the adaptive tier that decided it,
and - for fields that swept - how far the sweep moved focus from where the
prediction had put it (the prediction's error, as measured in production).
"""
import glob
import json, statistics as st
import sys
from pathlib import Path
import numpy as np
SCAN = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(glob.glob(
    r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs\cal1\scans\scan_*\area1")[0])
acq = json.loads((SCAN / "acquisition.json").read_text())
fields, order = {}, []
for r in acq["records"]:
    if r["channel"] != "385":
        continue
    fields[r["tile"]] = r
    order.append(r["tile"])
rows = [dict(tile=t, row=fields[t]["row"], col=fields[t]["col"], x=fields[t]["actual_x_um"], y=fields[t]["actual_y_um"],
             z=fields[t]["actual_z_um"], mode=fields[t]["fine_focus_mode"], shift=fields[t]["fine_focus_shift_um"],
             detail=fields[t]["fine_focus_detail"], t=fields[t]["timestamp"]) for t in order]
z = np.array([r["z"] for r in rows]); x = np.array([r["x"] for r in rows]) / 1000; y = np.array([r["y"] for r in rows]) / 1000
A = np.c_[x, y, np.ones_like(x)]
coef, *_ = np.linalg.lstsq(A, z, rcond=None)
resid = z - A @ coef
modes = {}
for r in rows:
    modes[r["mode"]] = modes.get(r["mode"], 0) + 1
verify = [abs(r["shift"]) for r in rows if r["mode"] and r["mode"].startswith("verify") and r["shift"] is not None]
trust = [r for r in rows if r["mode"] == "trust"]
print("fields", len(rows), "modes", modes)
print("focus range (max-min) %.1f um; plane slope x %.2f um/mm, y %.2f um/mm; residual about plane: sd %.1f um, range %.1f" %
      (z.max() - z.min(), coef[0], coef[1], resid.std(), resid.max() - resid.min()))
print("verify |move| from prediction: median %.1f um, p90 %.1f, n %d" % (st.median(verify), sorted(verify)[int(.9*(len(verify)-1))], len(verify)))
print("trust shifts:", sorted(set(round(r["shift"] or 0, 1) for r in trust))[:6])
Path("example_focus.json").write_text(json.dumps(dict(rows=rows, plane=list(map(float, coef)), modes=modes), indent=1))

# The sweep's own report of how far it moved from where it started - the
# predicted height - is the prediction's error; the record's shift field is
# measured from a different origin for some tiers.
import re
moved = []
for r in rows:
    if r["mode"] and r["mode"].startswith("verify"):
        m = re.search(r"moved ([+-][\d.]+) um", r["detail"] or "")
        if m:
            moved.append(float(m.group(1)))
        elif "NOT moved" in (r["detail"] or "") or "not moved" in (r["detail"] or "").lower():
            moved.append(0.0)
am = sorted(abs(v) for v in moved)
print("verify sweeps: n %d, |moved from prediction| median %.1f um, p90 %.1f, max %.1f; within 10 um: %.0f%%" %
      (len(am), st.median(am), am[int(.9*(len(am)-1))], am[-1], 100*sum(v <= 10 for v in am)/len(am)))
frames = [int(m.group(1)) for r in rows for m in [re.search(r"(\d+) frame", r["detail"] or "")] if m]
print("frames per verify sweep: median", st.median(frames), "dist", {k: frames.count(k) for k in sorted(set(frames))})
d = json.loads(Path("example_focus.json").read_text()); d["verify_moved"] = moved; d["frames"] = frames
Path("example_focus.json").write_text(json.dumps(d, indent=1))
