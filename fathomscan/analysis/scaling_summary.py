"""Throughput against region size, and the three image modes (30 Sep 2026, evening).

    python scaling_summary.py

Reads experiments/scaling_runs.sh's runs (size*_a/b, mode_*) and the
replicates rep1-3 (area1, Fast) from the replicate run folder. Per run: fields,
area, time to the last image, time from Start to stitched files, how focus was
started (image or laser), and tiers. Fits time = fixed + per-field x fields
(least squares over the Fast runs). Writes analysis/scaling_summary.json.
"""
import glob
import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
MODES = {0: "Full detail", 1: "Fast", 2: "Sensitive"}


def one(tag):
    hits = glob.glob(str(ROOT / tag / "scans" / "scan_*" / "*" / "acquisition.json"))
    if not hits:
        return None
    acq = json.loads(Path(hits[0]).read_text())
    log = (ROOT / tag / "data" / "fathomscan.log").read_text(encoding="utf-8", errors="replace")
    m = re.search(r"total (?:(\d+) min )?(\d+) s from Start", log)
    recs = [r for r in acq["records"] if r["channel"] == "385"]
    tiers = {}
    for r in recs:
        tiers[r["fine_focus_mode"]] = tiers.get(r["fine_focus_mode"], 0) + 1
    binning = 1 if acq["pixel_size_um"]["x"] < 1.2 else 2
    exp385 = recs[0]["exposure_us"] if recs else None
    mode = 0 if binning == 1 else (2 if exp385 and exp385 > 8000 else 1)
    return {"tag": tag, "fields": acq["summary"]["n_tiles"], "area_mm2": acq["grid"]["area_mm2"],
            "scan_s": acq["summary"]["elapsed_s"],
            "start_to_files_s": (int(m.group(1) or 0) * 60 + int(m.group(2))) if m else None,
            "start": "image" if "laser seed not needed" in log else "laser",
            "mode": MODES[mode], "exposure_385_us": exp385, "tiers": tiers,
            "trusted": tiers.get("trust", 0)}


tags = ([f"size{n}_{r}" for n in (1, 4, 12, 40) for r in "ab"] + ["rep1", "rep2", "rep3"]
        + ["mode_full", "mode_sensitive"])
rows = [x for x in (one(t) for t in tags) if x]
print(f"{'run':15s} {'mode':11s} {'fields':>6s} {'mm2':>6s} {'scan s':>7s} {'files s':>8s} "
      f"{'s/field':>7s}  start  trusted")
for r in rows:
    print(f"{r['tag']:15s} {r['mode']:11s} {r['fields']:6d} {r['area_mm2']:6.0f} {r['scan_s']:7.1f} "
          f"{r['start_to_files_s'] if r['start_to_files_s'] is not None else '-':>8} "
          f"{r['scan_s'] / r['fields']:7.2f}  {r['start']:5s}  {r['trusted']}")
fast = [r for r in rows if r["mode"] == "Fast" and r["start_to_files_s"] is not None]
fit = {}
if len(fast) >= 3:
    for key in ("scan_s", "start_to_files_s"):
        n = np.array([r["fields"] for r in fast], float)
        t = np.array([r[key] for r in fast], float)
        b, a = np.polyfit(n, t, 1)
        res = t - (a + b * n)
        fit[key] = {"fixed_s": float(a), "per_field_s": float(b), "rms_resid_s": float(np.sqrt(np.mean(res ** 2)))}
        print(f"fit {key}: {a:.1f} s + {b:.3f} s/field (rms residual {fit[key]['rms_resid_s']:.1f} s)")
(HERE / "scaling_summary.json").write_text(json.dumps({"runs": rows, "fit_fast": fit}, indent=1))
