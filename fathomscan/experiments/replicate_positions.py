"""Reference z-stack positions for the replicate benchmark (30 Sep 2026, evening).

    python replicate_positions.py <runs_root> <out.json> <tag> [tag ...]

Every run must have scanned the same grid. Each field is centred on the
MEDIAN of the runs' imaged heights (385 nm), so the stack window does not
follow any single run's choice; stacks are wide (+/-40 um) so that a large
miss lands inside the stack instead of being dropped as an edge peak.
Also writes <out>_drift.json: 12 fields spread over the grid, stacked again
after the full reference to measure specimen drift across it.
"""
import glob
import json
import statistics as st
import sys
from pathlib import Path

ROOT, OUT, TAGS = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:]
runs = {}
for tag in TAGS:
    acq = json.loads(Path(glob.glob(str(ROOT / tag / "scans" / "scan_*" / "area1" /
                                        "acquisition.json"))[0]).read_text())
    runs[tag] = {(r["row"], r["col"]): r for r in acq["records"] if r["channel"] == "385"}
keys = sorted(runs[TAGS[0]])
for tag in TAGS[1:]:
    assert sorted(runs[tag]) == keys, f"{tag} scanned a different grid"
    for k in keys:
        a, b = runs[TAGS[0]][k], runs[tag][k]
        assert abs(a["target_x_um"] - b["target_x_um"]) < 1 and \
            abs(a["target_y_um"] - b["target_y_um"]) < 1, f"{tag} {k} moved"
pos = []
for k in keys:
    r = runs[TAGS[0]][k]
    zs = [runs[t][k]["actual_z_um"] for t in TAGS]
    pos.append({"row": k[0], "col": k[1], "x": r["target_x_um"], "y": r["target_y_um"],
                "z0": round(st.median(zs), 1), "z_runs": zs})
OUT.write_text(json.dumps(pos, indent=1))
rows, cols = max(k[0] for k in keys), max(k[1] for k in keys)
pick = {(round(i * rows / 5), c) for i in range(6) for c in (round(cols / 4), round(3 * cols / 4))}
drift = [p for p in pos if (p["row"], p["col"]) in pick]
(OUT.parent / (OUT.stem + "_drift.json")).write_text(json.dumps(drift, indent=1))
spread = [max(p["z_runs"]) - min(p["z_runs"]) for p in pos]
print(f"{len(pos)} fields, {len(drift)} drift fields; run-to-run height range per field: "
      f"median {st.median(spread):.1f} um, max {max(spread):.1f} um")
