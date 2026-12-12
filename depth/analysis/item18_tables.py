"""DEPTH-paper-data item 18: item 17 rerun on FathomScan 39a171e (STRAY_UNION_SHARE) - the tables.

  grouping_scores.csv  per set: fathomscan_model (item 11), + stray_joins at 99b3ed1 (item 17, copied), at 39a171e
  joins_dropped.csv    item 17's joins, each with its union_share (stray + target area over the slide's median as
                       stray_joins takes it, from this run's section areas: the same found pieces) and whether
                       39a171e still makes it

    python analysis/item18_tables.py item17_dir item18_out_dir
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def main(i17, out):
    i17, out = Path(i17), Path(out)
    s17 = pd.read_csv(i17 / "grouping_scores.csv")
    s18 = pd.read_csv(out / "grouping_scores.csv")
    a = s17[s17.method == "fathomscan_model"].assign(method="fathomscan_model (item 11)")
    b = s17[s17.method == "fathomscan_model_stray_joins"].assign(method="stray_joins 99b3ed1 (item 17)")
    base18 = s18[s18.method == "fathomscan_model"]
    c = s18[s18.method == "fathomscan_model_stray_joins"].assign(method="stray_joins 39a171e")
    key = ["set", "true", "found", "exact", "false_joins", "missed_joins", "missed"]
    assert (a[key].sort_values("set").values == base18[key].sort_values("set").values).all(), "baseline differs"
    tab = pd.concat([a, b, c]).sort_values(["set", "method"], kind="stable")
    tab.to_csv(out / "grouping_scores_all.csv", index=False)
    print(tab.to_string(index=False))

    areas = {r.slide: json.loads(r.section_areas_mm2) for r in pd.read_csv(out / "pieces_check.csv").itertuples()}
    j17 = pd.read_csv(i17 / "joins.csv")
    j18 = pd.read_csv(out / "joins_list.csv") if (out / "joins_list.csv").exists() else pd.DataFrame()
    made = set() if j18.empty else {(r.slide, r.stray_slide_number, r.target_slide_number, r["round"])
                                     for _, r in j18.iterrows()}
    rows = []
    for slide, g in j17.groupby("slide", sort=False):
        ar = list(areas[slide])                                 # the slide's sections, in slide numbering
        for rnd, gr in g.groupby("round"):
            med = float(np.median(ar))
            for _, r in gr.iterrows():
                rows.append({**r.to_dict(), "slide_median_area_mm2": round(med, 4),
                             "union_share": round((r.stray_area_mm2 + r.target_area_mm2) / med, 3),
                             "made_by_39a171e": (slide, r.stray_slide_number, r.target_slide_number, rnd) in made})
            # the slide after this round's joins, as item 17 applied them (joined area = the two together)
            for _, r in gr.sort_values("stray_slide_number", ascending=False).iterrows():
                ar[r.target_slide_number - 1] = r.stray_area_mm2 + r.target_area_mm2
                del ar[r.stray_slide_number - 1]
    d = pd.DataFrame(rows)
    d.to_csv(out / "joins_dropped.csv", index=False)
    print(d[["set", "slide", "round", "stray_slide_number", "target_slide_number", "stray_area_mm2", "target_area_mm2",
             "union_share", "verdict", "made_by_39a171e"]].to_string(index=False))
    print(d.groupby(["set", "verdict", "made_by_39a171e"]).size())


if __name__ == "__main__":
    main(*sys.argv[1:3])
