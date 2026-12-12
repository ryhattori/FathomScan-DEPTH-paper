"""DEPTH-paper-data item 12: good, representative GT sections for ED Fig. 13c, by a fixed rule on item 02's
DEPTH 0.3.0 errors (per_section_errors.csv, err_depth_0_3_0): per series the section whose error is closest to that
series' median (7), and over all sections those at the 2nd, 5th and 8th percentile of the error (3; one taken later
in rank instead if it is already picked or its series is already among these three). Each drawn as item 05c
(worst_sections.py): the image, both anchorings, the CCFv3 boundaries each draws (overlay: DEPTH red, experts' mean
green) and the masks.

    python analysis/good_examples.py --table .../per_section_errors.csv --depth .../out/gt/depth_rules.json \
        --gt .../deepslice_gt --atlas .../data/atlas --out .../12_good_examples
"""
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

import common as C
from worst_sections import outline, thick


def select(tab: pd.DataFrame) -> list:
    """[(tag, row)] in the rule's order."""
    picks = []
    for series, g in tab.groupby("series_id", sort=True):
        med = g[f"err_depth_{C.DEPTH_TAG}"].median()
        r = g.loc[(g[f"err_depth_{C.DEPTH_TAG}"] - med).abs().sort_values(kind="stable").index[0]]
        picks.append(("typical", r))
    ranked = tab.sort_values(f"err_depth_{C.DEPTH_TAG}", kind="stable").reset_index(drop=True)
    n = len(ranked)
    taken = {(r.series_id, r.section_id) for _, r in picks}
    best_series = set()
    for p in (2, 5, 8):
        i = int(round(p / 100 * (n - 1)))
        while (ranked.loc[i, "series_id"] in best_series
               or (ranked.loc[i, "series_id"], ranked.loc[i, "section_id"]) in taken):
            i += 1
        r = ranked.loc[i]
        r = r.copy()
        r["percentile_rank"] = round(100 * i / (n - 1), 2)
        picks.append((f"best_p{p:02d}", r))
        best_series.add(r.series_id)
        taken.add((r.series_id, r.section_id))
    return picks


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--depth", required=True)
    ap.add_argument("--gt", required=True)
    ap.add_argument("--atlas", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ann = np.load(Path(a.atlas) / "annotation_25.npy")
    dep = json.loads(Path(a.depth).read_text())["slices"]
    secs = {f"{s['series']}/{s['image']}": s for s in C.gt_sections(a.gt)}
    tab = pd.read_csv(a.table)
    med = tab.groupby("series_id")[f"err_depth_{C.DEPTH_TAG}"].median()
    rows = []
    for k, (kind, r) in enumerate(select(tab), 1):
        key = f"{r.series_id}/{r.section_id}"
        s, e = secs[key], dep[key]
        g = C.load_grey(s["path"])
        h, w = g.shape
        tag = f"good{k:02d}_{kind}_{r.series_id}_{r.section_id}"
        shutil.copy(s["path"], out / f"{tag}_image{s['path'].suffix}")
        for name, an in ((f"depth_{C.DEPTH_TAG}", e["anchoring"]), ("experts_mean", s["ref"].tolist())):
            js = C.quicknii_json([{"filename": s["path"].name, "nr": int(s["number"]), "width": w, "height": h,
                                   "anchoring": [float(v) for v in an]}], C.DEPTH_LABEL if name.startswith("depth")
                                 else "mean of Expert_1 and Expert_2 (DeepSlice GT)")
            (out / f"{tag}_{name}.json").write_text(json.dumps(js, indent=1))
        bd, md = outline(ann, e["anchoring"], w, h)
        be, me = outline(ann, s["ref"], w, h)
        np.savez_compressed(out / f"{tag}_outlines.npz", depth_boundary=bd, experts_boundary=be, depth_brain=md,
                            experts_brain=me)
        rgb = np.dstack([g] * 3).astype(np.uint8)
        rgb[thick(be)] = (30, 200, 30)
        rgb[thick(bd)] = (230, 30, 30)
        Image.fromarray(rgb).save(out / f"{tag}_overlay.png")
        pd_ = C.G.plane_angles(np.asarray(e["anchoring"], float))
        pr = C.G.plane_angles(np.asarray(s["ref"], float))
        rows.append({"rank": k, "selection": kind, "series_median_err": round(float(med[r.series_id]), 1),
                     "percentile_rank": r.get("percentile_rank", ""),
                     "series_id": r.series_id, "section_id": r.section_id, "section_number": s["number"],
                     f"err_depth_{C.DEPTH_TAG}": r[f"err_depth_{C.DEPTH_TAG}"], "err_depth_inplane_only": r.get("err_depth_inplane_only"),
                     "err_expert1_vs_expert2": r.err_expert1_vs_expert2, "ref_ap_um": r.ref_ap_um,
                     "depth_ap_um": round(pd_["ap_um"], 1), "d_ap_um": round(pd_["ap_um"] - pr["ap_um"], 1),
                     "d_ml_tilt_deg": round(pd_["ml_tilt_deg"] - pr["ml_tilt_deg"], 2),
                     "d_dv_tilt_deg": round(pd_["dv_tilt_deg"] - pr["dv_tilt_deg"], 2),
                     "px_um_depth": round(C.anchoring_px_um(e["anchoring"], w, h), 2),
                     "px_um_experts": round(C.anchoring_px_um(s["ref"], w, h), 2),
                     "depth_unsure": bool(e.get("unsure", False)), "depth_series_outlier": bool(e.get("series_outlier"))})
    pd.DataFrame(rows).to_csv(out / "good_examples.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
