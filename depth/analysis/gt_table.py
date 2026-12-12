"""per_section_errors.csv for Fig. 4d / ED Fig. 12: every GT section scored the same way (analysis/common.py) for every
placement available - DEPTH alone (gt_depth.py), DeepSlice 1.2.8 (gt_deepslice.py), the full pipeline
(gt_full.py), the human operators (DeepSlice's released alignments) - plus DEPTH with the experts' plane imposed
(err_depth_inplane_only), the pixel sizes the placements imply, and a summary by region group and by series.

    python analysis/gt_table.py --gt .../deepslice_gt --runs .../out/gt --out .../02_fig4d_errors
"""
from __future__ import annotations

import argparse
import json
import pickle
from pathlib import Path

import numpy as np
import pandas as pd

import common as C

# column -> (file in --runs, kind)
RUNS = {f"err_depth_{C.DEPTH_TAG}": ("depth_rules.json", "anch"),
        f"err_depth_{C.DEPTH_TAG}_no_series": ("depth_none.json", "anch"),
        "err_deepslice_single": ("deepslice_single.json", "anch"),
        "err_deepslice_ensemble": ("deepslice_ensemble.json", "anch"),
        "err_full_pipeline": ("fs_full.pkl", "pts"),
        "err_fathomscan_depth_only": ("fs_depth_only.pkl", "pts"),
        "err_full_pipeline_no_face_check": ("fs_no_faces.pkl", "pts"),
        "err_full_pipeline_px_known": ("fs_full_pxref.pkl", "pts"),
        "err_full_pipeline_no_face_check_px_known": ("fs_no_faces_pxref.pkl", "pts"),
        "err_fathomscan_depth_only_px_known": ("fs_depth_only_pxref.pkl", "pts")}


def load(runs: Path) -> dict:
    got = {}
    for col, (f, kind) in RUNS.items():
        p = runs / f
        if not p.exists():
            continue
        if kind == "anch":
            got[col] = (kind, json.loads(p.read_text())["slices"])
        else:
            with open(p, "rb") as fh:
                got[col] = (kind, pickle.load(fh)["sections"])
    return got


def summary(df: pd.DataFrame, cols: list, by: str) -> pd.DataFrame:
    rows = []
    for key, g in [("all", df)] + list(df.groupby(by)):
        for c in cols:
            v = g[c].dropna()
            if len(v):
                rows.append({by: key, "placement": c, "n": len(v), "median": v.median(), "mean": v.mean(),
                             "p90": v.quantile(0.9)})
    return pd.DataFrame(rows).round(1)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gt", required=True)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--extra", nargs="*", default=[], help="more columns: err_name=file (in --runs; .json or .pkl)")
    a = ap.parse_args()
    for spec in a.extra:
        col, f = spec.split("=", 1)
        RUNS[col] = (f, "anch" if f.endswith(".json") else "pts")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    runs = load(Path(a.runs))
    rows = []
    for s in C.gt_sections(a.gt):
        key = f"{s['series']}/{s['image']}"
        g = C.load_grey(s["path"])
        h, w = g.shape
        xy = C.tissue_points(g)
        ref = C.anchoring_ccf(s["ref"], w, h, xy)
        ap_ref = C.centre_ap(s["ref"])
        r = {"series_id": s["series"], "brain": s["brain"], "section_id": s["image"], "section_number": s["number"],
             "width_px": w, "height_px": h, "n_scored_px": len(xy), "ref_ap_um": round(ap_ref, 1),
             "region_group": C.region_of(ap_ref), "px_um_experts_mean": C.anchoring_px_um(s["ref"], w, h),
             "ref_face_up": C.face_up(s["ref"]), "expert1_face_up": C.face_up(s["e1"]),
             "expert2_face_up": C.face_up(s["e2"])}
        for op, an in s["operators"].items():
            r[f"err_{op.lower().replace('_', '')}_vs_mean"] = C.section_error(C.anchoring_ccf(an, w, h, xy), ref)
        r["err_expert1_vs_expert2"] = C.section_error(C.anchoring_ccf(s["e1"], w, h, xy),
                                                      C.anchoring_ccf(s["e2"], w, h, xy))
        for col, (kind, res) in runs.items():
            e = res.get(key)
            if e is None:
                continue
            if kind == "anch":
                pred = C.anchoring_ccf(e["anchoring"], e["width"], e["height"], xy * [e["width"] / w, e["height"] / h])
                r[col] = C.section_error(pred, ref)
                r["px_um_" + col[4:]] = C.anchoring_px_um(e["anchoring"], e["width"], e["height"]) * e["width"] / w
                if col == f"err_depth_{C.DEPTH_TAG}":
                    r["err_depth_inplane_only"] = C.section_error(C.onto_plane(pred, s["ref"]), ref)
                    r["depth_unsure"] = bool(e.get("unsure", False))
                    r["depth_series_outlier"] = bool(e.get("series_outlier", False))
                    r["depth_pieces"] = len(e.get("pieces") or []) or 1
            else:
                assert np.allclose(e["xy"], xy, atol=0.6), key
                r[col] = C.section_error(e["pred"].astype(float), ref)
                tag = col[4:]
                r[f"coverage_{tag}"] = e["coverage"]
                r[f"px_um_{tag}"] = e["um_per_px"]
                for k in ("found", "pieces", "turned_over", "snapped", "mirrored", "flagged"):
                    if k in e:
                        r[f"{k}_{tag}"] = e[k]
        rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(out / "per_section_errors.csv", index=False, float_format="%.1f")
    cols = [c for c in df.columns if c.startswith("err_")]
    summary(df, cols, "region_group").to_csv(out / "summary_by_region.csv", index=False)
    summary(df, cols, "series_id").to_csv(out / "summary_by_series.csv", index=False)
    s = summary(df, cols, "region_group")
    print(s[s.region_group == "all"].to_string(index=False))


if __name__ == "__main__":
    main()
