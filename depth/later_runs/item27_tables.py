"""item 27: the test set placed by the full pipeline at FathomScan main (e0f56e4), scored as
analysis/gt_table.py scores it, beside the network alone (item 13) and item 14's run; and DeepSlice's outlines for the
ten good examples, drawn as paper/worst_sections.outline draws the experts' and the network's.

    python item27_tables.py --full <fs_full.pkl> --pipe-csv <good_examples_pipeline.csv of this run> --out <dir>
(paper env, DEPTH_TAG=0_5_0)
"""
import os
import argparse
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

sys.path.insert(0, r"<root>\paper\code\paper")
import common as C  # noqa: E402
from worst_sections import outline, thick  # noqa: E402

R = Path(os.environ.get("DEPTH_ROOT", "."))
Z = Path(r"DEPTH-paper-data")
ap = argparse.ArgumentParser()
ap.add_argument("--full", required=True)
ap.add_argument("--pipe-csv", default=None)
ap.add_argument("--out", required=True)
a = ap.parse_args()
out = Path(a.out)
out.mkdir(parents=True, exist_ok=True)
gt = R / "data" / "deepslice_gt"
full = pickle.load(open(a.full, "rb"))
print(full["meta"])
full = full["sections"]
secs = {f"{s['series']}/{s['image']}": s for s in C.gt_sections(gt)}
old = pd.read_csv(Z / "13_depth_0_5_0" / "item02" / "per_section_errors.csv")
i14 = pd.read_csv(Z / "14_outline_fit_tissue" / "testset_per_section.csv")[["series_id", "section_id", "err_full_mask0"]]


def placement_px_um(xy, pred):
    """Atlas um per image pixel of a placement, from its own points: the least-squares linear map from the scored
    pixels (x, y) to their CCF points, geometric mean of its two axes (as common.anchoring_px_um for an anchoring)."""
    ok = np.isfinite(pred[:, 0])
    if ok.sum() < 10:
        return float("nan")
    A = np.column_stack([xy[ok], np.ones(ok.sum())]).astype(float)
    m, *_ = np.linalg.lstsq(A, pred[ok].astype(float), rcond=None)
    return float(np.sqrt(np.linalg.norm(m[0]) * np.linalg.norm(m[1])))


rows = []
for key, s in secs.items():
    e = full.get(key)
    if e is None:
        continue
    g = C.load_grey(s["path"])
    h, w = g.shape
    xy = C.tissue_points(g)
    assert np.allclose(e["xy"], xy, atol=0.6), key
    ref = C.anchoring_ccf(s["ref"], w, h, xy)
    pred = e["pred"].astype(float)
    rows.append({"series_id": s["series"], "section_id": s["image"],
                 "err_main": C.section_error(pred, ref),
                 "err_main_inplane_only": C.section_error(C.onto_plane(pred, s["ref"]), ref),
                 "px_um_main": placement_px_um(xy, pred), "px_um_given_main": e["um_per_px"],
                 "coverage_main": e["coverage"],
                 **{f"{k}_main": e.get(k) for k in ("found", "pieces_found", "pieces", "pieces_mirrored", "snapped",
                                                    "turned_over", "mirrored", "landmarks", "flagged", "placed")}})
t = pd.DataFrame(rows)
keep = ["series_id", "section_id", "section_number", "region_group", "ref_ap_um", "px_um_experts_mean",
        "err_expert1_vs_mean", "err_expert2_vs_mean", "err_expert1_vs_expert2", "err_depth_0_5_0",
        "err_depth_inplane_only", "px_um_depth_0_5_0", "err_deepslice_ensemble", "px_um_deepslice_ensemble"]
t = old[keep].merge(t, on=["series_id", "section_id"], how="left").merge(i14, on=["series_id", "section_id"], how="left")
t["d_main_vs_item14"] = t.err_main - t.err_full_mask0
t["d_main_vs_network"] = t.err_main - t.err_depth_0_5_0
first = ["series_id", "section_id", "section_number", "region_group", "err_main", "err_main_inplane_only", "px_um_main",
         "px_um_given_main", "err_full_mask0", "err_depth_0_5_0", "err_depth_inplane_only", "px_um_depth_0_5_0"]
t = t[first + [c for c in t.columns if c not in first]]
t.to_csv(out / "testset_per_section.csv", index=False, float_format="%.2f")
print("sections", len(t), "with main", t.err_main.notna().sum())

cols = ["err_depth_0_5_0", "err_main", "err_full_mask0", "err_deepslice_ensemble", "err_expert1_vs_mean",
        "err_expert2_vs_mean", "err_depth_inplane_only", "err_main_inplane_only"]
rows = []
for name, d in [("all", t)] + list(t.groupby("series_id")):
    r = {"series_id": name, "n": len(d)}
    for c in cols:
        r[f"median_{c}"] = d[c].median()
    for c in ("err_depth_0_5_0", "err_main", "err_full_mask0"):
        r[f"mean_{c}"], r[f"p90_{c}"] = d[c].mean(), d[c].quantile(0.9)
    rows.append(r)
s = pd.DataFrame(rows)
s.to_csv(out / "summary_by_series.csv", index=False, float_format="%.1f")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 40)
print(s.round(1).to_string())
for c in ("snapped_main", "turned_over_main", "mirrored_main", "flagged_main", "found_main", "pieces_main", "placed_main"):
    print(c, t[c].value_counts(dropna=False).to_dict())
print("coverage < 1:", int((t.coverage_main < 0.999).sum()))
print("px main/given ratio:", (t.px_um_main / t.px_um_given_main).describe().round(4).to_dict())
print("px vs experts, |log ratio| median: main %.4f network %.4f" % (
    np.abs(np.log(t.px_um_main / t.px_um_experts_mean)).median(),
    np.abs(np.log(t.px_um_depth_0_5_0 / t.px_um_experts_mean)).median()))
m = t[t.d_main_vs_item14.abs() > 100].sort_values("d_main_vs_item14")
m[["series_id", "section_id", "err_depth_0_5_0", "err_full_mask0", "err_main", "d_main_vs_item14", "snapped_main",
   "turned_over_main", "mirrored_main", "pieces_main", "landmarks_main", "coverage_main"]].to_csv(
    out / "moved_over_100um_vs_item14.csv", index=False, float_format="%.1f")
print("moved > 100 um vs item 14:", len(m), "better", int((m.d_main_vs_item14 < 0).sum()), "worse",
      int((m.d_main_vs_item14 > 0).sum()))
print(m[["series_id", "section_id", "err_depth_0_5_0", "err_full_mask0", "err_main", "turned_over_main", "mirrored_main",
         "pieces_main", "snapped_main"]].round(0).to_string())
d = t.d_main_vs_item14
print("vs item 14: better >5 um", int((d < -5).sum()), "worse >5 um", int((d > 5).sum()))
d = t.d_main_vs_network
print("vs network: better >5 um", int((d < -5).sum()), "worse >5 um", int((d > 5).sum()), "better >100",
      int((d < -100).sum()), "worse >100", int((d > 100).sum()))

# the ten examples: DeepSlice's outlines (the ensemble run behind err_deepslice_ensemble), and the table
ann = np.load(R / "data" / "atlas" / "annotation_25.npy")
ds = json.loads((R / "paper/out/gt050/deepslice_ensemble.json").read_text())
print("deepslice meta", ds["meta"])
ds = ds["slices"]
good = pd.read_csv(Z / "13_depth_0_5_0" / "item12" / "good_examples.csv")
pipe = pd.read_csv(a.pipe_csv).set_index(["series_id", "section_id"]) if a.pipe_csv else None
ti = t.set_index(["series_id", "section_id"])
rows = []
for _, r in good.iterrows():
    key = f"{r.series_id}/{r.section_id}"
    s, e = secs[key], ds[key]
    g = C.load_grey(s["path"])
    h, w = g.shape
    tag = f"good{int(r['rank']):02d}_{r.selection}_{r.series_id}_{r.section_id}"
    bd, brain = outline(ann, e["anchoring"], w, h)
    be, _ = outline(ann, s["ref"], w, h)
    np.savez_compressed(out / f"{tag}_deepslice_outlines.npz", deepslice_boundary=bd, deepslice_brain=brain,
                        experts_boundary=be)
    rgb = np.dstack([g] * 3).astype(np.uint8)
    rgb[thick(bd)] = (40, 90, 255)
    rgb[thick(be)] = (30, 200, 30)
    Image.fromarray(rgb).save(out / f"{tag}_deepslice_overlay.png")
    xy = C.tissue_points(g)
    chk = C.section_error(C.anchoring_ccf(e["anchoring"], e["width"], e["height"], xy * [e["width"] / w, e["height"] / h]),
                          C.anchoring_ccf(s["ref"], w, h, xy))
    x = ti.loc[(r.series_id, r.section_id)]
    row = {"rank": int(r["rank"]), "selection": r.selection, "series_id": r.series_id, "section_id": r.section_id,
           "err_depth_0_5_0": x.err_depth_0_5_0, "err_main": x.err_main, "err_deepslice_ensemble": x.err_deepslice_ensemble,
           "err_item14_full_mask0": x.err_full_mask0, "err_expert1_vs_mean": x.err_expert1_vs_mean,
           "err_expert2_vs_mean": x.err_expert2_vs_mean, "snapped": x.snapped_main, "landmarks": x.landmarks_main,
           "turned_over": x.turned_over_main, "mirrored": x.mirrored_main, "pieces": x.pieces_main,
           "deepslice_err_recomputed": round(chk, 1)}
    if pipe is not None:
        p = pipe.loc[(r.series_id, r.section_id)]
        row["check_um"], row["check_share"] = p.check_um, p.check_share
    rows.append(row)
gm = pd.DataFrame(rows)
gm.to_csv(out / "good_examples_main.csv", index=False, float_format="%.1f")
print(gm.round(1).to_string())
