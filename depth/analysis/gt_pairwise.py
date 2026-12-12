"""Item 10: every route's distance to every other route on DeepSlice's ground truth, and each route
against DeepSlice's own reference (the average of all seven operators' anchorings). Same 315 sections, metric,
tissue points and placements as item 02 (analysis/gt_table.py); no new runs.

Routes (10, in this order): the seven operators, DEPTH 0.3.0 alone (depth_rules.json, item 02's headline) and
DeepSlice 1.2.8 one network / ensemble, both with angle integration (deepslice_single_ai.json /
deepslice_ensemble_ai.json, item 02's deepslice_versions).

  pairwise_distances.csv  one row per section and pair (route_a before route_b in the order above): dist_um
  vs_all_operators.csv    one row per section: err_<route>_vs_alloperators; an operator against the average of the
                          OTHER operators (leave-one-out), DEPTH and DeepSlice against the average of all seven

    python analysis/gt_pairwise.py --gt .../deepslice_gt --runs .../out/gt --item02 .../02_fig4d_errors --out .../10_pairwise
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

import common as C

OPS = {"expert1": "Expert_1", "expert2": "Expert_2", "intermediate1": "Intermediate_1",
       "intermediate2": "Intermediate_2", "novice1": "Novice_1", "novice2": "Novice_2", "novice3": "Novice_3"}
RUNS = {f"depth_{C.DEPTH_TAG}": "depth_rules.json", "ds_single_ai": "deepslice_single_ai.json",
        "ds_ensemble_ai": "deepslice_ensemble_ai.json"}
ROUTES = list(OPS) + list(RUNS)
KEYS = ["series_id", "brain", "section_id", "section_number", "ref_ap_um", "region_group"]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gt", required=True)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--item02", required=True, help="item 02's folder (per_section_errors.csv): the checks")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    runs = {r: json.loads((Path(a.runs) / f).read_text())["slices"] for r, f in RUNS.items()}
    pair_rows, all_rows, missing = [], [], []
    for s in C.gt_sections(a.gt):
        key = f"{s['series']}/{s['image']}"
        g = C.load_grey(s["path"])
        h, w = g.shape
        xy = C.tissue_points(g)
        ap_ref = C.centre_ap(s["ref"])
        k = {"series_id": s["series"], "brain": s["brain"], "section_id": s["image"], "section_number": s["number"],
             "ref_ap_um": round(ap_ref, 1), "region_group": C.region_of(ap_ref)}
        pts, anch = {}, {}
        for r, op in OPS.items():
            if op in s["operators"]:
                anch[r] = np.asarray(s["operators"][op], float)
                pts[r] = C.anchoring_ccf(anch[r], w, h, xy)
            else:
                missing.append((key, r))
        for r, res in runs.items():
            e = res.get(key)
            if e is None:
                missing.append((key, r))
                continue
            pts[r] = C.anchoring_ccf(e["anchoring"], e["width"], e["height"], xy * [e["width"] / w, e["height"] / h])
        for ra, rb in itertools.combinations(ROUTES, 2):
            d = C.section_error(pts[ra], pts[rb]) if ra in pts and rb in pts else float("nan")
            pair_rows.append({**k, "route_a": ra, "route_b": rb, "dist_um": d})
        row = dict(k)
        ops_here = [r for r in OPS if r in anch]
        row["n_operators"] = len(ops_here)
        for r in ROUTES:
            if r not in pts:
                row[f"err_{r}_vs_alloperators"] = float("nan")
                continue
            others = [o for o in ops_here if o != r]          # operators: leave-one-out; DEPTH / DeepSlice: all
            ref = C.anchoring_ccf(np.mean([anch[o] for o in others], axis=0), w, h, xy)
            row[f"err_{r}_vs_alloperators"] = C.section_error(pts[r], ref)
        all_rows.append(row)
    pw = pd.DataFrame(pair_rows)
    va = pd.DataFrame(all_rows)
    pw.to_csv(out / "pairwise_distances.csv", index=False, float_format="%.1f")
    va.to_csv(out / "vs_all_operators.csv", index=False, float_format="%.1f")
    print("sections", len(va), "pairs", pw.groupby(["route_a", "route_b"]).ngroups, "rows", len(pw))
    print("missing (section, route):", len(missing), missing[:10])

    # check 1: expert1-expert2 = item 02's err_expert1_vs_expert2
    i2 = pd.read_csv(Path(a.item02) / "per_section_errors.csv")
    e12 = pw[(pw.route_a == "expert1") & (pw.route_b == "expert2")].merge(i2, on=["series_id", "section_id"])
    print("check 1: sections", len(e12), "max |expert1-expert2 - item 02| um",
          float((e12.dist_um.round(1) - e12.err_expert1_vs_expert2).abs().max()))
    # check 2: a route's error against the experts' mean vs its distances to expert1 and expert2
    i2_cols = {"intermediate1": "err_intermediate1_vs_mean", "intermediate2": "err_intermediate2_vs_mean",
               "novice1": "err_novice1_vs_mean", "novice2": "err_novice2_vs_mean", "novice3": "err_novice3_vs_mean",
               f"depth_{C.DEPTH_TAG}": f"err_depth_{C.DEPTH_TAG}"}
    ds_v = pd.read_csv(Path(a.item02) / "deepslice_versions" / "per_section_errors.csv")
    print("check 2 (medians, um; per section: share with the experts'-mean error within [min, max] of the two "
          "distances +- 5 um)")
    for r in ROUTES:
        if r.startswith("expert"):
            continue
        def dist(e):
            a_, b_ = sorted((r, e), key=ROUTES.index)
            return pw[(pw.route_a == a_) & (pw.route_b == b_)].set_index(["series_id", "section_id"]).dist_um
        d1, d2 = dist("expert1"), dist("expert2")
        if r in i2_cols:
            m = i2.set_index(["series_id", "section_id"])[i2_cols[r]]
        else:
            m = ds_v.set_index(["series_id", "section_id"])[f"err_{r}"]
        j = pd.concat([d1.rename("d1"), d2.rename("d2"), m.rename("m")], axis=1).dropna()
        lo, hi = np.minimum(j.d1, j.d2) - 5, np.maximum(j.d1, j.d2) + 5
        inside = ((j.m >= lo) & (j.m <= hi)).mean()
        print(f"  {r}: n {len(j)}  to expert1 {j.d1.median():.1f}  to expert2 {j.d2.median():.1f}  "
              f"to experts' mean (item 02) {j.m.median():.1f}  per-section within: {inside:.1%}")
    print("medians, vs all operators:")
    print(va[[c for c in va.columns if c.startswith("err_")]].median().round(1).to_string())
    print("medians, pairwise (route_a x route_b):")
    print(pw.groupby(["route_a", "route_b"]).dist_um.median().unstack().reindex(index=ROUTES, columns=ROUTES)
          .round(0).to_string())


if __name__ == "__main__":
    main()
