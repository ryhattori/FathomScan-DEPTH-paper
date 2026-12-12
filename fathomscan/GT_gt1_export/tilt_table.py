"""Per-section cutting tilts from a finished QuickNII or VisuAlign series, for labelling face-down sections at the
end, over the whole series (not section by section).

A face-down section fits the left-right symmetric atlas exactly as well as a face-up one, but with its left-right
tilt (yaw) of the opposite sign. The cutting tilt is set by how the brain sat on the stage, so it changes slowly
along a series: a section whose yaw has the opposite sign to its neighbours' is probably face down. This script
only reads the GT maker's own file and lays the numbers out; the GT maker makes the call and fills in the last
column.

    python tilt_table.py gt1_registered.json            -> gt1_registered_tilts.csv and _tilts.png

Columns: file, nr, AP (mm along the 25 um CCFv3 y axis), yaw and pitch (degrees), the median yaw of up to
NEIGHBOURS sections either side (not the section itself), a hint (opposite / same / undetermined: |yaw| or the
neighbours' median under UNSURE_DEG), and an empty face_down column for the GT maker (yes / no / undetermined).
Needs numpy (and matplotlib for the plot, skipped without it).
"""

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

NEIGHBOURS = 3          # sections either side whose yaw the median is taken over
UNSURE_DEG = 1.5        # a yaw (or neighbours' median) smaller than this: its sign is noise


def tilts(anchoring):
    """(AP mm, yaw deg, pitch deg) of a QuickNII anchoring [ox, oy, oz, ux, uy, uz, vx, vy, vz] (25 um voxels; x
    toward the animal's right, y anterior, z superior). The plane's normal points anterior; yaw is its lean toward
    +x (right), pitch toward +z (up)."""
    a = np.asarray(anchoring, float)
    o, u, v = a[0:3], a[3:6], a[6:9]
    n = np.cross(u, v)
    n /= np.linalg.norm(n)
    if n[1] < 0:
        n = -n
    centre = o + u / 2.0 + v / 2.0
    return centre[1] * 0.025, math.degrees(math.atan2(n[0], n[1])), math.degrees(math.atan2(n[2], n[1]))


def table(series):
    rows = []
    for s in sorted(series["slices"], key=lambda s: int(s.get("nr", 0))):
        if not s.get("anchoring"):
            rows.append({"file": s["filename"], "nr": s.get("nr"), "ap_mm": "", "yaw_deg": "", "pitch_deg": ""})
            continue
        ap, yaw, pitch = tilts(s["anchoring"])
        rows.append({"file": s["filename"], "nr": s.get("nr"), "ap_mm": round(ap, 3), "yaw_deg": round(yaw, 2),
                     "pitch_deg": round(pitch, 2)})
    yaws = [r["yaw_deg"] for r in rows]
    for i, r in enumerate(rows):
        near = [y for j, y in enumerate(yaws) if j != i and abs(j - i) <= NEIGHBOURS and y != ""]
        med = float(np.median(near)) if near else None
        r["neighbours_median_yaw"] = "" if med is None else round(med, 2)
        if r["yaw_deg"] == "" or med is None:
            r["hint"] = ""
        elif abs(r["yaw_deg"]) < UNSURE_DEG or abs(med) < UNSURE_DEG:
            r["hint"] = "undetermined"
        else:
            r["hint"] = "opposite" if (r["yaw_deg"] > 0) != (med > 0) else "same"
        r["face_down"] = ""
    return rows


def main(path):
    path = Path(path)
    rows = table(json.loads(path.read_text()))
    out = path.with_name(path.stem + "_tilts.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{out}: {len(rows)} sections, {sum(r['hint'] == 'opposite' for r in rows)} opposite to their neighbours, "
          f"{sum(r['hint'] == 'undetermined' for r in rows)} undetermined")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    nr = [r["nr"] for r in rows if r["yaw_deg"] != ""]
    yaw = [r["yaw_deg"] for r in rows if r["yaw_deg"] != ""]
    opp = [(r["nr"], r["yaw_deg"]) for r in rows if r["hint"] == "opposite"]
    fig, ax = plt.subplots(figsize=(10, 3.2))
    ax.axhspan(-UNSURE_DEG, UNSURE_DEG, color="0.9", lw=0)
    ax.axhline(0, color="0.6", lw=0.8)
    ax.plot(nr, yaw, "o-", ms=4, lw=0.8, color="#3b6ea8", label="yaw")
    if opp:
        ax.plot(*zip(*opp), "o", ms=8, mfc="none", mec="#c0392b", mew=1.5, label="opposite to neighbours")
    ax.set_xlabel("section (series order)")
    ax.set_ylabel("left-right tilt (deg)")
    ax.legend(frameon=False, loc="best")
    fig.tight_layout()
    fig.savefig(path.with_name(path.stem + "_tilts.png"), dpi=130)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
