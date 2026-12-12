"""Paired, seam-by-seam comparison of FathomScan's seam placement with each offline stitcher (10 Oct 2026, for the
Fig. 4 claim "outperforms"): on the same 285 seams of seam_methods_same_scan.json, the median of (other - FathomScan)
error with a bootstrap 95% CI, the share of seams where FathomScan is closer to the truth, and a Wilcoxon signed-rank
test. Seams come from one scan of one slide, so the P values treat seams as independent (they overstate certainty);
per_section.json gives the section-level consistency.
    python seam_paired.py   -> seam_paired.json"""
import json
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
m = json.loads((HERE / "seam_methods_same_scan.json").read_text())["methods"]
fs = np.array(m["seams"]["errors_um"])
rng = np.random.default_rng(0)
out = {"n_seams": int(fs.size), "fathomscan_median_um": float(np.median(fs)), "vs": {}}
for k in ("fiji", "bigstitcher", "ashlar", "mist", "lattice"):
    o = np.array(m[k]["errors_um"])
    d = o - fs
    boots = np.median(rng.choice(d, (5000, d.size)), axis=1)
    out["vs"][k] = {"median_um": float(np.median(o)), "paired_median_diff_um": float(np.median(d)),
                    "ci95_um": [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))],
                    "fathomscan_better_frac": float(np.mean(d > 0)), "wilcoxon_p": float(stats.wilcoxon(d).pvalue)}
    v = out["vs"][k]
    print(f"{k:12s} {v['median_um']:.2f} um  diff {v['paired_median_diff_um']:.2f} "
          f"[{v['ci95_um'][0]:.2f}, {v['ci95_um'][1]:.2f}]  better {v['fathomscan_better_frac']:.0%}  "
          f"P {v['wilcoxon_p']:.1e}")
(HERE / "seam_paired.json").write_text(json.dumps(out, indent=1))
