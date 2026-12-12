"""item 21: summary tables from item21_uncertainty.py's output.

    python item21_summary.py --dir E:/.../work/abl12/item21 --errors Z:/.../02_fig4d_errors/per_section_errors.csv
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def binned(b, err, name, n_bins=20):
    o = np.argsort(b, kind="stable")
    rows = []
    for k, idx in enumerate(np.array_split(o, n_bins)):
        bb, ee = b[idx], err[idx]
        rows.append({"set": name, "bin": k + 1, "b_min": float(bb.min()), "b_max": float(bb.max()),
                     "b_median": float(np.median(bb)), "err_median": float(np.median(ee)),
                     "err_p25": float(np.percentile(ee, 25)), "err_p75": float(np.percentile(ee, 75)),
                     "err_mean": float(ee.mean()), "n": int(len(idx))})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--errors", required=True)
    a = ap.parse_args()
    d = Path(a.dir)
    rows, summ = [], {}
    for name, cells, images, keep_col in (("allen_test", "cells_allen_test.npz", "images_allen_test.csv", "kept_by_label_cleaning"),
                                          ("damage", "cells_damage.npz", "images_damage.csv", None)):
        c = np.load(d / cells)
        b, e = c["b"].astype(float), c["err"].astype(float)
        rows += binned(b, e, name)
        im = pd.read_csv(d / images)
        if keep_col:
            im = im[im[keep_col]]
        im = im.dropna(subset=["median_b", "median_err"])
        summ[name] = {"n_cells_in_file": int(len(b)), "n_cells_before_subsampling": int(c["n_cells_before_subsampling"]),
                      "n_images": int(len(im)),
                      "spearman_cells": float(spearmanr(b, e).statistic),
                      "spearman_per_image_medians": float(spearmanr(im.median_b, im.median_err).statistic),
                      # a Laplace scale b on the Euclidean error predicts a median error of b ln 2 if b were exact
                      "median_err_over_b": float(np.median(e / b)),
                      "share_err_below_b": float((e < b).mean())}
        if name == "damage":
            names = [str(x) for x in c["damage_type_names"]]
            for t, nm in enumerate(names):
                s = c["damage_type"] == t
                rows += binned(b[s], e[s], f"damage:{nm}")
                summ[f"damage:{nm}"] = {"n_cells_in_file": int(s.sum()), "spearman_cells": float(spearmanr(b[s], e[s]).statistic),
                                        "median_b": float(np.median(b[s])), "median_err": float(np.median(e[s]))}
    pd.DataFrame(rows).round(2).to_csv(d / "binned.csv", index=False)

    # per section, DeepSlice's ground truth: b against the placement error of item 02
    raw = pd.read_csv(d / "per_section_b_raw.csv", dtype={"section_id": str})
    err = pd.read_csv(a.errors, dtype={"section_id": str})
    col = "err_depth_0_3_0"
    m = raw.merge(err[["series_id", "section_id", col, "ref_ap_um", "region_group"]], on=["series_id", "section_id"],
                  how="left")
    m.to_csv(d / "per_section_b.csv", index=False)
    ok = m.dropna(subset=[col, "mean_b"])
    n10 = max(1, int(round(0.1 * len(ok))))
    worst = set(ok.nlargest(n10, col).index)
    res = {"n_sections": int(len(ok)), "n_unmatched": int(m[col].isna().sum()), "error_column": col}
    for bcol in ("mean_b", "median_b"):
        top = set(ok.nlargest(n10, bcol).index)
        res[bcol] = {"spearman_vs_item02_error": float(spearmanr(ok[bcol], ok[col]).statistic),
                     "spearman_vs_research_pipeline_error": float(spearmanr(ok[bcol], ok.err_research_pipeline_single_section).statistic),
                     "share_of_worst_10pct_in_top_10pct_b": len(worst & top) / n10,
                     "median_error_top_10pct_b": float(ok.loc[sorted(top), col].median()),
                     "median_error_rest": float(ok.drop(index=sorted(top))[col].median())}
    summ["per_section_gt"] = res
    (d / "summary.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps(summ, indent=1))
    bn = pd.DataFrame(rows)
    for name in ("allen_test", "damage"):
        x = bn[bn.set == name]
        print(name, "bins 1 / 10 / 20: b", [round(x.b_median.iloc[i]) for i in (0, 9, 19)], "err",
              [round(x.err_median.iloc[i]) for i in (0, 9, 19)])


if __name__ == "__main__":
    main()
