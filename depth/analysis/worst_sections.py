"""Item 05c: the GT sections with the largest DEPTH 0.3.0 error (per_section_errors.csv, err_depth_0_3_0), each with
its image, DEPTH's anchoring and the experts' mean anchoring (QuickNII JSON), and the atlas outlines (Allen CCFv3
annotation at 25 um, region boundaries) each anchoring draws on the image: an overlay PNG (DEPTH red, experts'
mean green) and the boundary masks as NPZ (bool, image pixels).

    python analysis/worst_sections.py --table .../per_section_errors.csv --depth .../out/gt/depth_rules.json \
        --gt .../deepslice_gt --atlas .../data/atlas --out .../05_edfig12_gt_detail/c_worst_sections --n 6
"""
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageFilter

import common as C


def outline(ann, anchoring, w, h):
    from skimage.segmentation import find_boundaries
    lab = C.G.slice_volume(ann, 25.0, np.asarray(anchoring, float), w, h, order=0)
    return find_boundaries(lab, mode="inner"), lab > 0


def thick(m):
    """A boundary mask drawn 3 px wide."""
    return np.asarray(Image.fromarray(m.astype(np.uint8) * 255).filter(ImageFilter.MaxFilter(3))) > 0


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--depth", required=True)
    ap.add_argument("--gt", required=True)
    ap.add_argument("--atlas", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n", type=int, default=6)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ann = np.load(Path(a.atlas) / "annotation_25.npy")
    dep = json.loads(Path(a.depth).read_text())["slices"]
    secs = {f"{s['series']}/{s['image']}": s for s in C.gt_sections(a.gt)}
    tab = pd.read_csv(a.table).sort_values(f"err_depth_{C.DEPTH_TAG}", ascending=False).head(a.n)
    rows = []
    for k, (_, r) in enumerate(tab.iterrows(), 1):
        key = f"{r.series_id}/{r.section_id}"
        s, e = secs[key], dep[key]
        g = C.load_grey(s["path"])
        h, w = g.shape
        tag = f"worst{k}_{r.series_id}_{r.section_id}"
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
        rows.append({"rank": k, "series_id": r.series_id, "section_id": r.section_id, "section_number": s["number"],
                     f"err_depth_{C.DEPTH_TAG}": r[f"err_depth_{C.DEPTH_TAG}"], "err_depth_inplane_only": r.get("err_depth_inplane_only"),
                     "err_expert1_vs_expert2": r.err_expert1_vs_expert2, "ref_ap_um": r.ref_ap_um,
                     "depth_ap_um": round(pd_["ap_um"], 1), "d_ap_um": round(pd_["ap_um"] - pr["ap_um"], 1),
                     "d_ml_tilt_deg": round(pd_["ml_tilt_deg"] - pr["ml_tilt_deg"], 2),
                     "d_dv_tilt_deg": round(pd_["dv_tilt_deg"] - pr["dv_tilt_deg"], 2),
                     "px_um_depth": round(C.anchoring_px_um(e["anchoring"], w, h), 2),
                     "px_um_experts": round(C.anchoring_px_um(s["ref"], w, h), 2),
                     "depth_unsure": bool(e.get("unsure", False)), "depth_series_outlier": bool(e.get("series_outlier")),
                     "why_guess": ""})
    pd.DataFrame(rows).to_csv(out / "worst_sections.csv", index=False)
    print(pd.DataFrame(rows).drop(columns="why_guess").to_string(index=False))


if __name__ == "__main__":
    main()
