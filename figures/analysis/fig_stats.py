"""P values for the head-to-head comparisons in draft 9's figures (4 Nov 2026; user: "add stats symbols or p-values to
figures wherever appropriate to show better performance with FathomScan and DEPTH").

Every test is two-sided and paired on the unit both methods were scored on (seam, field, section or image): Wilcoxon
signed-rank on the paired values, Holm-corrected within each panel. Units within one slide or one test set are not
independent specimens, so these P values describe the measured units, not a population of slides or brains; the
per-series sign test in Fig. 4d is the one test across independent brains.

    python analysis/fig_stats.py   -> analysis/fig_stats.json

Panels: Fig. 3b (seam placement error, FathomScan online vs each stitcher; 285 seams), Fig. 3e (|brightness step| per
seam, FathomScan's references vs none and vs BaSiC, per channel; 180 seams), Fig. 3i (|focus error| per tissue field,
FathomScan (median of its 5 runs) vs each supplied route (median of its runs)), Fig. 4d (per-section error, DEPTH 0.3.0 vs
DeepSlice 1.2.8 and its published ensemble; 315 sections), Fig. 4e (per region; per series, and a sign test over the 7
series' medians), Fig. 5b (per-image error by damage type, DEPTH per piece vs DeepSlice 1.2.8 single; 314 images each),
Fig. 5c (DEPTH per piece vs one placement per image).
"""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest, wilcoxon

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "figures" / "v9" / "assets" / "depth_paper_data"


def holm(ps):
    """Holm-adjusted P values, in the input order."""
    ps = np.asarray(ps, float)
    order = np.argsort(ps)
    adj = np.empty_like(ps)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, min(1.0, (len(ps) - rank) * ps[i]))
        adj[i] = run
    return adj.tolist()


def median_ci(v, reps=4000, seed=0):
    """95% percentile-bootstrap CI of the median (the error bars drawn on median bars)."""
    v = np.asarray(v, float)
    idx = np.random.default_rng(seed).integers(0, len(v), (reps, len(v)))
    lo, hi = np.percentile(np.median(v[idx], axis=1), [2.5, 97.5])
    return [float(lo), float(hi)]


def paired(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok], b[ok]
    return {"n": int(ok.sum()), "median_a": float(np.median(a)), "median_b": float(np.median(b)),
            "ci_a": median_ci(a), "ci_b": median_ci(b),
            "median_diff": float(np.median(a - b)), "a_better": int((a < b).sum()), "p": float(wilcoxon(a, b).pvalue)}


LABELS = {"3b": ("Fig. 3b", "seam placement error (µm), FathomScan online vs", "seams"),
          "3e": ("Fig. 3e", "|brightness step| (%), FathomScan's references vs", "seams"),
          "3i": ("Fig. 3i", "|focus error| (µm), FathomScan vs", "tissue fields"),
          "4c": ("Fig. 4d", "distance (µm), DEPTH vs", "sections"),
          "4d_region": ("Fig. 4e", "placement error (µm), DEPTH vs DeepSlice 1.2.8 ensemble, region", "sections"),
          "4d_series": ("Fig. 4e", "placement error (µm), DEPTH vs DeepSlice 1.2.8 ensemble, series", "sections"),
          "5b": ("Fig. 5b", "placement error (µm), DEPTH per piece vs DeepSlice 1.2.8, damage", "images"),
          "5c": ("Fig. 5c", "placement error (µm), DEPTH per piece vs one placement per image, damage", "images")}


def markdown_table(out):
    """Supplementary table: every comparison drawn in the figures, with its exact P values."""
    rows = ["| Panel | Comparison | n | Median (FathomScan / DEPTH) | Median (other) | Better in | P | P (Holm) |",
            "|---|---|---|---|---|---|---|---|"]
    for key, (panel_, what, unit) in LABELS.items():
        for name, t in out[key].items():
            rows.append(f"| {panel_} | {what} {name.replace('|', ' nm, ').replace('_', ' ')} | {t['n']} {unit} | "
                        f"{t['median_a']:.3g} | {t['median_b']:.3g} | {t['a_better']}/{t['n']} | {t['p']:.2g} | "
                        f"{t['p_holm']:.2g} |")
    sg = out["4d_series_sign_test"]
    rows.append(f"| Fig. 4e | series medians lower for DEPTH (sign test over the test brains) | {sg['n_series']} "
                f"brains | | | {sg['series_depth_better']}/{sg['n_series']} | {sg['p']:.2g} | |")
    return "\n".join(rows) + "\n"


def panel(tests):
    adj = holm([t["p"] for t in tests.values()])
    for t, pa in zip(tests.values(), adj):
        t["p_holm"] = pa
    return tests


def fig3b():
    sm = json.loads((HERE / "seam_methods_same_scan.json").read_text())["methods"]
    fs = sm["seams"]["errors_um"]
    return panel({k: paired(fs, sm[k]["errors_um"]) for k in ("lattice", "fiji", "bigstitcher", "ashlar", "mist")})


def fig3e():
    bf = json.loads((HERE / "basic_flat.json").read_text())["scans"]
    cf = json.loads((HERE / "cidre_flat.json").read_text())["scans"]      # CIDRE on the same seams (cidre_flat.py)

    def absteps(ch, key):
        d = cf if key == "cidre" else bf
        return np.abs(np.concatenate([np.r_[d[t][ch][key]["col_pct"], d[t][ch][key]["row_pct"]] for t in sorted(bf)]))

    return panel({f"{other}|{ch}": paired(absteps(ch, "current"), absteps(ch, other))
                  for other in ("none", "basic_flat", "cidre") for ch in ("385", "473", "568")})


def fig3i():
    runs = json.loads((HERE / "headtohead_summary.json").read_text())["runs"]

    def per_field(tool):
        rs = [r for r in runs if r["tool"] == tool]
        tissue = set(rs[0]["tissue_fields"])
        out = {}
        for k in tissue:
            v = [abs(r["errors"][k]) for r in rs if k in r["errors"]]
            if v:
                out[k] = float(np.median(v))
        return out

    fs = per_field("FathomScan")
    tests = {}
    for tool in ("Micro-Manager + AF", "Zaber Launcher + AF", "Zaber Launcher, no AF"):
        other = per_field(tool)
        keys = sorted(set(fs) & set(other))
        tests[tool] = paired([fs[k] for k in keys], [other[k] for k in keys])
    return panel(tests)


TO_EXPERT = [("other expert", None), ("intermediates", ("intermediate1", "intermediate2")),
             ("novices", ("novice1", "novice2", "novice3")), ("DeepSlice single", ("ds_single_ai",)),
             ("DeepSlice ensemble", ("ds_ensemble_ai",))]


def distance_to_experts():
    """Per section, each route's distance to expert 1 and to expert 2 (DEPTH-paper-data item 10, pairwise distances;
    a level of several operators = the mean of their distances). Returns {expert: {route: array over sections}}."""
    from collections import defaultdict
    D = defaultdict(dict)
    for r in csv.DictReader(open(DATA / "13_depth_0_5_0" / "item10" / "pairwise_distances.csv", encoding="utf-8")):
        k = (r["series_id"], r["section_id"])
        D[k][(r["route_a"], r["route_b"])] = D[k][(r["route_b"], r["route_a"])] = float(r["dist_um"])
    keys = sorted(D)
    out = {}
    for e, other in (("expert1", "expert2"), ("expert2", "expert1")):
        d = lambda a: np.array([D[k][(a, e)] for k in keys])
        out[e] = {"DEPTH": d("depth_0_5_0"), "other expert": d(other)}
        for name, routes in TO_EXPERT[1:]:
            out[e][name] = np.mean([d(r) for r in routes], axis=0)
    return out


def fig4cd():
    rows = list(csv.DictReader(open(DATA / "per_section_errors_v050.csv", encoding="utf-8")))
    col = lambda rs, k: [float(r[k]) for r in rs]
    # Fig. 4c since 4 Nov 2026: each route's distance to expert 1 and to expert 2, so no route is part of its own
    # reference (the experts' mean contains each expert: expert-vs-mean is exactly half the experts' disagreement)
    te = distance_to_experts()
    c = panel({f"to {e[:-1]} {e[-1]}, {name}": paired(te[e]["DEPTH"], te[e][name])
               for e in ("expert1", "expert2") for name, _ in TO_EXPERT})
    region = panel({g: paired(col(sub, "err_depth_0_5_0"), col(sub, "err_ds_ensemble_ai"))
                    for g in ("olfactory_frontal", "forebrain", "posterior")
                    for sub in [[r for r in rows if r["region_group"] == g]]})
    series = panel({s: paired(col(sub, "err_depth_0_5_0"), col(sub, "err_ds_ensemble_ai"))
                    for s in sorted({r["series_id"] for r in rows})
                    for sub in [[r for r in rows if r["series_id"] == s]]})
    k = sum(1 for t in series.values() if t["median_a"] < t["median_b"])
    sign = {"series_depth_better": k, "n_series": len(series), "p": float(binomtest(k, len(series), 0.5).pvalue)}
    return {"4c": c, "4d_region": region, "4d_series": series, "4d_series_sign_test": sign}


def fig5():
    rows = list(csv.DictReader(open(DATA / "13_depth_0_5_0/item03/damage_per_image.csv", encoding="utf-8")))
    types = ["intact", "midline_split", "four_piece", "one_hemisphere", "fragment", "tears_holes", "combined"]
    col = lambda rs, k: [float(r[k]) for r in rs]
    by = {t: [r for r in rows if r["type"] == t] for t in types}
    b = panel({t: paired(col(by[t], "err_depth_pieces"), col(by[t], "err_deepslice_single")) for t in types})
    c = panel({t: paired(col(by[t], "err_depth_pieces"), col(by[t], "err_depth_whole"))
               for t in ("midline_split", "four_piece", "combined")})
    return {"5b": b, "5c": c}


def fig5d():
    """NOT USED (user, 5 Nov 2026: the slide model is the deployed method; no comparison with FathomScan's outdated rules).
    Grouping pieces into sections on a slide (training PC item 11): per true section, exact or not, with FathomScan's
    found pieces grouped by the slide model and by FathomScan's rules; exact McNemar test (two-sided binomial on the
    discordant sections), Holm over the two test sets. Tuning slides (trained on) and the synthetic set (where the
    finder, not the grouping, sets the score) are reported, not tested."""
    rows = list(csv.DictReader(open(DATA / "11_slide_model" / "grouping_per_section.csv", encoding="utf-8")))
    out = {}
    for st in ("real_held_out", "allen_test_v3"):
        by = {}
        for r in rows:
            if r["set"] == st and r["method"] in ("fathomscan_model", "fathomscan_rules"):
                by.setdefault((r["slide"], r["section"]), {})[r["method"]] = r["outcome"] == "exact"
        pairs = [(v["fathomscan_model"], v["fathomscan_rules"]) for v in by.values() if len(v) == 2]
        only_m = sum(1 for m, r in pairs if m and not r)
        only_r = sum(1 for m, r in pairs if r and not m)
        p = binomtest(only_m, only_m + only_r, 0.5).pvalue if only_m + only_r else 1.0
        out[st] = {"n": len(pairs), "exact_model": sum(m for m, _ in pairs), "exact_rules": sum(r for _, r in pairs),
                   "only_model": only_m, "only_rules": only_r, "p": float(p)}
    adj = holm([t["p"] for t in out.values()])
    for t, pa in zip(out.values(), adj):
        t["p_holm"] = pa
    return {"5d": out}


if __name__ == "__main__":
    out = {"method": "two-sided Wilcoxon signed-rank, paired by unit; Holm within each panel",
           "3b": fig3b(), "3e": fig3e(), "3i": fig3i(), **fig4cd(), **fig5()}
    (HERE / "fig_stats.json").write_text(json.dumps(out, indent=1))
    (HERE / "fig_stats_table.md").write_text(markdown_table(out), encoding="utf-8")
    for k, v in out.items():
        if k == "5d":
            print(k, v)
        elif isinstance(v, dict) and k != "method":
            for name, t in v.items():
                if isinstance(t, dict) and "p_holm" in t:
                    print(f"{k:10s} {name:28s} n={t['n']:4d}  {t['median_a']:9.2f} vs {t['median_b']:9.2f}  "
                          f"better {t['a_better']}/{t['n']}  P_holm={t['p_holm']:.2g}")
                elif isinstance(t, (int, float)):
                    pass
            if "p" in v and "n_series" in v:
                print(k, v)
