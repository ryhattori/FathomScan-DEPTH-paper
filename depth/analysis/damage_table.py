"""The damage benchmark's errors, every placement side by side (per image and type), its summary by type, and item 03's
files for the example section: each type's DEPTH per-piece placements as QuickNII JSON and the errors.

Columns (um; each image's error = median over its scoring pixels; an unplaced pixel counts 5 mm):
  err_depth_pieces / err_depth_whole   DEPTH 0.3.0 (damage_runs.py): per piece / one placement
  err_deepslice_single / _ensemble     DeepSlice 1.2.8 (tools/eval_damage_deepslice.py; one placement per image),
                                        single pass / ensemble; mirrored pieces read face up

    python analysis/damage_table.py --runs .../out/damage --ds-single .../reports/damage_deepslice.csv \
        --example GLT1a__641_2002_2568_NM01_s024_10x_A --example-dir .../03_fig5a_damage_examples --out .../damage
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

import common as C

TYPES = ["intact", "midline_split", "four_piece", "one_hemisphere", "fragment", "tears_holes", "combined"]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--ds-single", required=True)
    ap.add_argument("--example", required=True)
    ap.add_argument("--example-dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    runs, out = Path(a.runs), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    dep = pd.read_csv(runs / "damage_depth.csv")
    w = dep.pivot_table(index=["image", "type"], columns="placement", values="err_um").add_prefix("err_")
    w = w.rename(columns={"err_depth_pieces": "err_depth_pieces", "err_depth_whole": "err_depth_whole"})
    w["depth_pieces_found"] = dep.drop_duplicates(["image", "type"]).set_index(["image", "type"])["pieces"]
    for name, f in (("err_deepslice_single", a.ds_single), ("err_deepslice_ensemble", runs / "damage_deepslice_ensemble.csv")):
        if Path(f).exists():
            d = pd.read_csv(f)
            d["image"] = d["series"] + "__" + d["image"]
            w[name] = d.set_index(["image", "type"])["med_um"]
    w = w.reset_index()
    w["type"] = pd.Categorical(w["type"], TYPES, ordered=True)
    w = w.sort_values(["type", "image"])
    w.to_csv(out / "damage_per_image.csv", index=False, float_format="%.1f")
    cols = [c for c in w.columns if c.startswith("err_")]
    g = w.groupby("type", observed=True)[cols]
    summ = pd.concat({"median": g.median(), "mean": g.mean(), "p90": g.quantile(0.9), "n": g.count()}, axis=1)
    summ.round(1).to_csv(out / "damage_summary_by_type.csv")
    print(summ["median"].round(0).to_string())
    # item 03: the example section
    ex = Path(a.example_dir)
    ex.mkdir(parents=True, exist_ok=True)
    js = json.loads((runs / "damage_depth.json").read_text())
    rows = []
    for k, kind in enumerate(TYPES, 1):
        e = js.get(f"{kind}/{a.example}")
        if e is None:
            continue
        doc = {"name": f"{a.example} - {kind}", "target": "ABA_Mouse_CCFv3_2017_25um.cutlas", "aligner": C.DEPTH_LABEL,
               "slices": [{"filename": f"type{k}_image.png", "nr": 1, "width": e["width"], "height": e["height"],
                           "anchoring": e["anchoring"]}],
               "pieces": [{"piece": j, "anchoring": p["anchoring"], "cells": p["cells"],
                           **{q: p.get(q) for q in ("side", "part", "completeness", "unsure", "placed_by_outline",
                                                    "face_down", "side_p", "error_um")}}
                          for j, p in enumerate(e["pieces"])]}
        (ex / f"type{k}_depth_placements.json").write_text(json.dumps(doc, indent=1))
        r = w[(w.image == a.example) & (w.type == kind)]
        rows.append({"k": k, "type": kind, **({c: round(float(r.iloc[0][c]), 1) for c in cols if pd.notna(r.iloc[0][c])}
                                              if len(r) else {})})
    pd.DataFrame(rows).to_csv(ex / "errors.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
