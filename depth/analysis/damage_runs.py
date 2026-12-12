"""The damage benchmark (tools/eval_damage_gt.py --dump: every GT image cut seven ways, fixed draws, exact labels)
placed by DEPTH, scored on the dump's pixels (every 4th tissue pixel inside the brain).

DEPTH 0.3.0, each image its own section (series "none"), label-free pixel size; scored per piece (each pixel through
the anchoring of the DEPTH piece it lies in) and whole (the section's one anchoring). Mirrored pieces are scored face
up (DEPTH reads every piece face up).

    python analysis/damage_runs.py --dump .../tmp/damage_dump --out .../out/damage
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

import common as C

TYPES = ["intact", "midline_split", "four_piece", "one_hemisphere", "fragment", "tears_holes", "combined"]
ML_MID_QN = 228.0                       # QuickNII x of the CCF midline (456 / 2)


def pixel_ccf(entry, xy, stride):
    """CCF um at image pixels xy, each through the anchoring of the DEPTH piece it lies in (nearest piece)."""
    d = entry["_debug"]
    M = np.array(d["M"])
    lab = np.array(d["piece_cells"])
    if (lab >= 0).any():
        _, (iy, ix) = ndi.distance_transform_edt(lab < 0, return_indices=True)
        lab = lab[iy, ix]
    else:
        lab = np.zeros_like(lab)
    c = xy @ M[:2, :2].T + M[:2, 2]
    n = lab.shape[0]
    ci = np.clip((c / stride).astype(int), 0, n - 1)
    piece = lab[ci[:, 1], ci[:, 0]]
    out = np.full((len(xy), 3), np.nan)
    for k, p in enumerate(entry["pieces"]):
        sel = piece == k
        if sel.any():
            out[sel] = C.G.anchoring_points(np.array(p["anchoring"]), entry["width"], entry["height"], xy[sel])
    return out                                                                 # QuickNII voxels


def err_um(pred_ccf, truth):
    e = np.linalg.norm(pred_ccf - truth, axis=1)
    return float(np.median(np.where(np.isnan(e), 5000.0, e)))           # an unplaced pixel counts 5 mm (as before)


def run_depth(a):
    import depth_registration as D
    from depth_registration import place as DP
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows, res = [], {}
    for kind in a.types:
        folder = Path(a.dump) / kind
        t0 = time.time()
        r = D.place_folder(folder, None, "none", a.threads, debug=True)
        print(kind, len(r["slices"]), f"{(time.time() - t0) / max(1, len(r['slices'])):.2f} s/image", flush=True)
        for e in r["slices"]:
            stem = Path(e["filename"]).stem
            z = np.load(folder / f"{stem}.npz")
            xy = np.column_stack([z["vx"] + 0.5, z["vy"] + 0.5])
            mir = z["mir"].astype(bool)
            for how, pq in (("pieces", pixel_ccf(e, xy, DP.STRIDE)),
                            ("whole", C.G.anchoring_points(np.array(e["anchoring"]), e["width"], e["height"], xy))):
                pq[mir, 0] = 2 * ML_MID_QN - pq[mir, 0]
                rows.append({"image": stem, "type": kind, "placement": f"depth_{how}", "pieces": len(e["pieces"]),
                             "err_um": err_um(C.G.qn_to_ccf(pq), z["truth"])})
            e = {k: v for k, v in e.items() if k != "_debug"}
            res[f"{kind}/{stem}"] = e
    import pandas as pd
    pd.DataFrame(rows).to_csv(out / "damage_depth.csv", index=False, float_format="%.1f")
    (out / "damage_depth.json").write_text(json.dumps(res, indent=0))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--types", nargs="+", default=TYPES)
    ap.add_argument("--threads", type=int, default=4)
    run_depth(ap.parse_args())


if __name__ == "__main__":
    main()
