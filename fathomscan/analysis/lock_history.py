"""Where the reflection lock sat at the central field (r09c02) through 30 September.

    python lock_history.py

Every lock from below at r09c02 on the day, from the files that recorded it:
the reference checks (set_laser_surface_reference.py, starts below the lock),
the offset checks and lock survey (laser_offset_check.py), and the r09c02
autofocus of each Micro-Manager run (mm_timing.json). Times are those of the
Micro-Manager autofocus call, or the file's write time for the others (the
checks finish a few seconds before). An autofocus that ran to the band limit
is kept as a fault. Writes analysis/lock_history.json.
"""
import datetime as dt
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
H4 = HERE.parent / "benchmark" / "hl04"
BENCH = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30")


def clock(ts):
    t = dt.datetime.fromtimestamp(ts)
    return t.hour + t.minute / 60 + t.second / 3600


def file_time(p):
    return clock(p.stat().st_mtime)


points = []                                     # (hour, lock_um or None, source)


def ref_checks(name, label):
    p = H4 / name
    if not p.exists():
        return
    d = json.loads(p.read_text())
    lock = d.get("lock_um")
    for c in d["checks"]:
        if c["start"] < 23850:                        # approached from below
            points.append((file_time(p), None if c["error"] else c["end"], label))


def field_checks(name, label, key="lock_um"):
    p = H4 / name
    if not p.exists():
        return
    d = json.loads(p.read_text())
    rows = d if isinstance(d, list) else d.get("fields", [])
    for q in rows:
        if list(q["field"]) == [9, 2]:
            points.append((file_time(p), None if q["error"] else q[key], label))


def mm_run(folder, label):
    p = BENCH / folder / "mm_timing.json"
    if not p.exists():
        return
    d = json.loads(p.read_text())
    order = d["order"]
    for a in d["autofocus"]:
        if (order[a["position"]]["row"], order[a["position"]]["col"]) == (9, 2):
            points.append((clock(a["t"]), a["z_lock"] if a["ok"] else None, label))


ref_checks("surface_reference.json", "reference")
field_checks("offset_check.json", "check")
field_checks("offset_check2.json", "check")
field_checks("lock_survey_all.json", "survey")
mm_run("micromanager_offset", "Micro-Manager, laser on")
ref_checks("surface_reference_laseroff.json", "reference")
mm_run("micromanager_laseroff", "Micro-Manager, laser off")
w = json.loads((H4 / "laser_warmup.json").read_text()) if (H4 / "laser_warmup.json").exists() else None
if w:
    for f in w["fields"]:
        if f["field"] == [9, 2]:
            for c in f["control"]:
                points.append((file_time(H4 / "laser_warmup.json"), None if not c["ok"] else c["z"], "check"))
ref_checks("surface_reference_pm_warm.json", "reference")
field_checks("pair_check_before.json", "check")
ref_checks("surface_reference_pair_on.json", "reference")
mm_run("micromanager_pair_on", "Micro-Manager, laser on")
field_checks("pair_check_after_on.json", "check")
ref_checks("surface_reference_pair_off.json", "reference")
mm_run("micromanager_pair_off", "Micro-Manager, laser off")
field_checks("pair_check_after_off.json", "check")

points.sort()
locked = [p[1] for p in points if p[1] is not None]
am = [p[1] for p in points if p[1] is not None and p[0] < 13]
pm = [p[1] for p in points if p[1] is not None and p[0] >= 13]
out = {"points": [{"hour": round(h, 4), "lock_um": z, "source": s} for h, z, s in points],
       "morning_range_um": [min(am), max(am)], "afternoon_range_um": [min(pm), max(pm)],
       "afternoon_faults": sum(1 for p in points if p[1] is None and p[0] >= 13)}
(HERE / "lock_history.json").write_text(json.dumps(out, indent=1))
for h, z, s in points:
    print(f"{int(h):02d}:{int(60 * (h % 1)):02d}  {'FAULT' if z is None else f'{z:9.1f}'}  {s}")
print("morning", out["morning_range_um"], "afternoon", out["afternoon_range_um"],
      "afternoon faults", out["afternoon_faults"])
