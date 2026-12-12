"""Seam placement of a scan placed by its seams, from its layout (3 October 2026).

    python seam_placed_score.py <seam_truth json> <registered_offsets.json> [out=<json>]

seam_truth.py scores a stitched image by reading the two sides of each seam-straddling frame against
it; for FathomScan's image that reading includes turning the frame by the camera angle, which adds
about 0.3 um of interpolation noise to its number only. This scores the same placement from its
layout instead, as Fiji's is scored: the calibrated lattice step between the two fields plus the
difference of their solved offsets (registered_offsets.json, um on the stitched image's axes), against
the true offset from the frame (truth_px, turned into the image's frame by the camera angle, as
seam_truth.py does for the stage error). Also reports the lattice alone (stage_err_um) on the same seams.
"""
import json
import sys
from pathlib import Path

import numpy as np

T = json.loads(Path(sys.argv[1]).read_text())
R = json.loads(Path(sys.argv[2]).read_text())
OPTS = dict(a.split("=", 1) for a in sys.argv[3:])
off = R["offsets_um"]


def fid(rc):
    return f"r{rc[0]:03d}_c{rc[1]:03d}"


rows = []
for s in T["seams"]:
    if "stage_err_um" not in s:
        continue
    a, b = fid(s["a"]), fid(s["b"])
    oa, ob = np.array(off.get(a, (0.0, 0.0))), np.array(off.get(b, (0.0, 0.0)))
    d = ob - oa                                        # (dx, dy) um: how far b moved relative to a
    stage = np.array(s["stage_err_um"])                # (dy, dx) um: lattice step minus the truth
    placed = stage + np.array([d[1], d[0]])
    rows.append({"a": s["a"], "b": s["b"], "kind": s["kind"], "stage_err_um": stage.tolist(),
                 "placed_err_um": placed.tolist()})
out = {"truth": sys.argv[1], "offsets": sys.argv[2], "summary": {}, "seams": rows}
for key in ("stage_err_um", "placed_err_um"):
    for sel in (None, "x", "y"):
        v = np.sort([float(np.hypot(*r[key])) for r in rows if sel in (None, r["kind"])])
        if not len(v):
            continue
        out["summary"][key + ("" if sel is None else "_" + sel)] = {
            "n": int(len(v)), "median_um": float(np.median(v)), "p90_um": float(v[int(0.9 * (len(v) - 1))])}
        print(f"{key:14s} {sel or 'all':3s} n {len(v):3d}  median {np.median(v):.2f} um  "
              f"p90 {v[int(0.9 * (len(v) - 1))]:.2f}")
if "out" in OPTS:
    Path(OPTS["out"]).write_text(json.dumps(out, indent=1))
