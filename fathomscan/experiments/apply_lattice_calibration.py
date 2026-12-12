"""Measure the stage-to-image lattice on finished scans and write it to the
user's calibration - what Check geometry's Apply does, from several scans.

    python apply_lattice_calibration.py <fathomscan code root> <objective tag> <scan dir> [...] [apply=1]

Each scan dir is an area folder (with records.jsonl and acquisition.json).
Prints each scan's lattice and the mean; with apply=1, backs up
Documents/FathomScan/calibration.json (calibration.json.backup-<time>) and
writes fov_scale, fov_scale_y_ratio and rotation_deg (3 decimals) for the tag
through fathomscan.calibration.Calibration, so measured_at is stamped.
"""
import shutil
import statistics as st
import sys
import time
from pathlib import Path

sys.path.insert(0, sys.argv[1])
from fathomscan.calibration import Calibration          # noqa: E402
from fathomscan.stitchcheck import measure_lattice      # noqa: E402

TAG = sys.argv[2]
SCANS = [Path(a) for a in sys.argv[3:] if "=" not in a]
OPTS = dict(a.split("=", 1) for a in sys.argv[3:] if "=" in a)
PATH = Path.home() / "Documents" / "FathomScan" / "calibration.json"

rows = []
for s in SCANS:
    r = measure_lattice(s)
    imp = r.implied_calibration()
    if imp is None:
        print(f"{s}: not measured ({r.n_x}/{r.n_y} seams)")
        continue
    rows.append((imp[0], imp[1], r.angle_deg))
    print(f"{s.parent.name}: fov_scale {imp[0]:.6f}  ratio {imp[1]:.6f}  angle {r.angle_deg:+.4f} "
          f"+/- {r.se_angle_deg:.4f} deg  ({r.n_x} X, {r.n_y} Y seams)")
if not rows:
    sys.exit("nothing measured")
scale = st.mean(r[0] for r in rows)
ratio = st.mean(r[1] for r in rows)
angle = st.mean(r[2] for r in rows)
sd = (lambda v: st.stdev(v) if len(v) > 1 else 0.0)
print(f"mean of {len(rows)}: fov_scale {scale:.6f} (sd {sd([r[0] for r in rows]):.6f}), "
      f"ratio {ratio:.6f} (sd {sd([r[1] for r in rows]):.6f}), "
      f"angle {angle:+.4f} deg (sd {sd([r[2] for r in rows]):.4f}) -> {round(angle, 3):+.3f}")
cal = Calibration(PATH)
old = cal.get(TAG)
print(f"in force for {TAG}: fov_scale {old.fov_scale}, ratio {old.fov_scale_y_ratio}, "
      f"rotation {old.rotation_deg}")
if OPTS.get("apply") == "1":
    backup = PATH.with_name(f"calibration.json.backup-{time.strftime('%Y%m%d_%H%M%S')}")
    shutil.copy2(PATH, backup)
    cal.set_value(TAG, "fov_scale", scale)
    cal.set_value(TAG, "fov_scale_y_ratio", ratio)
    cal.set_value(TAG, "rotation_deg", round(angle, 3))
    new = Calibration(PATH).get(TAG)
    print(f"written (backup {backup.name}): fov_scale {new.fov_scale:.6f}, ratio "
          f"{new.fov_scale_y_ratio:.6f}, rotation {new.rotation_deg:+.3f}")
