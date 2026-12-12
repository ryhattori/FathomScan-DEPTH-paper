"""Supplementary Tables 4-6 as Markdown, from the analysis outputs.

    python supp_tables.py > supp_tables.md

Table 4 from replicate_summary.json, ab_focus_summary.json and
cal1_focus_summary.json (replicate_summary.py); Table 5 from
seam_truth_rep3.json and seam_truth_cal1.json (seam_truth.py); Table 6 from
scaling_summary.json (scaling_summary.py).
"""
import json
import math
import re
import sys

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
VERSION = {"rep": "61b3fb2 (median block)", "ab_rel": "61b3fb2 (median block)",
           "ab_dev": "ef89dae (pooled)", "cal": "ef89dae (pooled), recalibrated"}

print("## Supplementary Table 4 | Repeats and the comparison of focus scores on the benchmark region\n")
print("| Run | Version (focus score) | Started | Scan (s) | To stitched files (s) | Trusted | Verified "
      "(escalated) | First or learned | Error, median / 90th pct. (µm) | In depth of field | Ground truth |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for path, ref in (("replicate_summary.json", "18:33"), ("ab_focus_summary.json", "22:31"),
                  ("cal1_focus_summary.json", "22:31")):
    for tag, r in json.load(open(path, encoding="utf-8"))["runs"].items():
        t = r["tiers"]
        esc = t.get("verify+escalated", 0)
        ver = t.get("verify", 0) + esc
        first = t.get("seeded", 0) + t.get("learn", 0)
        b = r["brenner"]
        start = re.search(r"scan_\d{8}_(\d\d)(\d\d)", r["folder"])
        arm = re.sub(r"\d+$", "", tag)
        print(f"| {tag} | {VERSION[arm]} | {start.group(1)}:{start.group(2)} | {r['scan_s']:.0f} | "
              f"{r['start_to_files_s']} | {t.get('trust', 0)} | {ver} ({esc}) | {first} | "
              f"{b['median']:.1f} / {b['p90']:.1f} | {100 * b['within_dof']:.0f}% of {b['n']} | {ref} |")
print()
print("Ground truth: 108-field z-stacks at 385 nm (5 ms), ±40 µm in 2-µm steps around the median of the "
      "runs being scored, taken at 18:33 (for rep1–3) and 22:31 (for the A/B runs and cal1), scored by the "
      "Brenner measure; specimen drift across each, +0.1 and +0.5 µm (12 fields stacked again). Depth of "
      "field ±10 µm. rep1 started 185 µm from focus, and the laser seeded it. cal1, the example scan, ran "
      "after the calibration was corrected (Supplementary Table 5), on a grid within 1.5 µm of the A/B "
      "grid.\n")

print("## Supplementary Table 5 | Seam placement against seam-straddling ground truth, and the calibration\n")
print("| Scan | Calibration in force (field-of-view scale / Y ratio / angle) | Placement | Seams | Error, "
      "median / 90th pct. / maximum (µm) | Shared part (dy, dx), X seams / Y seams (µm) |")
print("|---|---|---|---|---|---|")
CAL = {"rep3": "0.979773 / 0.999679 / −0.06° (stored at installation, 28 Sep)",
       "cal1": "0.979370 / 0.999789 / −0.084° (from every seam)"}
for tag in ("rep3", "cal1"):
    d = json.load(open(f"seam_truth_{tag}.json", encoding="utf-8"))
    for key, name in (("stage_err_um", "stage alone"), ("fathomscan_err_um", "file stitched during the scan"),
                      ("fiji_err_um", "Fiji Grid/Collection")):
        v = [s for s in d["seams"] if key in s]
        if not v:
            continue
        mags = np.sort([math.hypot(*s[key]) for s in v])
        sx = np.median([s[key] for s in v if s["kind"] == "x"], axis=0)
        sy = np.median([s[key] for s in v if s["kind"] == "y"], axis=0)
        print(f"| {tag} | {CAL[tag]} | {name} | {len(v)} | {np.median(mags):.2f} / "
              f"{mags[int(.9 * (len(mags) - 1))]:.2f} / {mags[-1]:.2f} | ({sx[0]:+.2f}, {sx[1]:+.2f}) / "
              f"({sy[0]:+.2f}, {sy[1]:+.2f}) |".replace("-", "−").replace("(−", "(−"))
print()
print("Ground truth: one 385-nm frame centred on each of the scan's 192 seams (Methods); a seam is scored "
      "where both of its sides have texture. Calibration measured from every seam of nine scans of the "
      "region (18:27–22:30): field-of-view scale 0.979370 (s.d. 0.000026), Y ratio 0.999789 (s.d. "
      "0.000025), camera angle −0.0835° (s.d. 0.0007°; from X seams −0.079°, from Y seams −0.088°). "
      "Measured again on cal1, it agreed with the calibration in force within 0.004% and 0.000°.\n")

print("## Supplementary Table 6 | Time against area, and the image modes\n")
print("| Run | Image mode | Fields | Area (mm²) | Scan (s) | To stitched files (s) | Scan per field (s) | "
      "Trusted fields |")
print("|---|---|---|---|---|---|---|---|")
s = json.load(open("scaling_summary.json", encoding="utf-8"))
for r in s["runs"]:
    print(f"| {r['tag']} | {r['mode']} | {r['fields']} | {r['area_mm2']:.0f} | {r['scan_s']:.1f} | "
          f"{r['start_to_files_s']} | {r['scan_s'] / r['fields']:.2f} | {r['trusted']} |")
fit = s["fit_fast"]["start_to_files_s"]
print()
print(f"Release 61b3fb2 (median-block focus score), default settings; nested regions centred in the "
      f"benchmark region; rep1–3 are the 108-field Fast runs. Fast: 2 × 2 binning, a quarter of the full "
      f"exposures; Full detail: no binning, full exposures; Sensitive: 2 × 2 binning, full exposures (16, "
      f"40 and 80 ms). A least-squares line through the Fast runs gives {fit['fixed_s']:.1f} s + "
      f"{fit['per_field_s']:.2f} s per field from Start to stitched files (r.m.s. residual "
      f"{fit['rms_resid_s']:.1f} s).")
