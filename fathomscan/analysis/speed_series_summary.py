"""Time against area on the code with the whole-slide speed changes (2-3 October 2026).

    python speed_series_summary.py

experiments/final_batch.sh: the final code's 10 whole-slide scans (fin_new_*, 168 fields), and
experiments/speed_ab.sh and fig1d_points.sh (4 Oct): its
series of regions centred on the slide (spd_size{1,2,4,6,12,20,28,40,60,84,108,133,144}_{a,b}; regions as
scaling_runs.sh), default settings, focus put on the tissue before each. Times are Start to
stitched files from each run's own log. Writes speed_series_summary.json and
supp_table6_speed.md (Supplementary Table 6) next to this script.
"""
import glob
import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\speed_2026-10-02")
LOGS = HERE.parent / "experiments" / "logs"


def run(tag):
    acq_p = glob.glob(str(R / "fathomscan_runs" / tag / "scans" / "scan_*" / "area1" / "acquisition.json"))
    out = LOGS / f"{tag}.out"
    if not acq_p or not out.exists():
        return None
    m = re.search(r"total (?:(\d+) min )?(\d+) s from Start: scanning (?:(\d+) min )?(\d+) s",
                  out.read_text(encoding="utf-8", errors="replace"))
    if not m:
        return None
    acq = json.loads(Path(acq_p[0]).read_text())
    recs = [r for r in acq["records"] if r["channel"] == "385"]
    total = int(m.group(1) or 0) * 60 + int(m.group(2))
    scan = int(m.group(3) or 0) * 60 + int(m.group(4))
    return {"tag": tag, "fields": len(recs), "area_mm2": float(acq["grid"]["area_mm2"]),
            "total_s": total, "scan_s": scan, "finish_s": total - scan,
            "trusted": sum(1 for r in recs if (r.get("fine_focus_mode") or "") == "trust"),
            "laser_locks": sum(1 for r in recs if r.get("laser_used"))}


tags = ([f"spd_size{n}_{r}" for r in "ab" for n in (1, 2, 4, 6, 12, 20, 28, 40, 60, 84, 108, 133, 144)]
        + sorted(Path(p).name for p in glob.glob(str(R / "fathomscan_runs" / "fin_new_*"))))
runs = [x for x in (run(t) for t in tags) if x is not None]
out = {"runs": runs}
for key in ("total_s", "scan_s"):
    n = np.array([r["fields"] for r in runs], float)
    t = np.array([r[key] for r in runs], float)
    A = np.c_[np.ones_like(n), n]
    (c0, c1), *_ = np.linalg.lstsq(A, t, rcond=None)
    res = t - A @ np.array([c0, c1])
    out[f"fit_{key}"] = {"intercept_s": float(c0), "s_per_field": float(c1),
                         "rms_residual_s": float(np.sqrt(np.mean(res ** 2))), "n_scans": int(len(t))}
    print(f"fit {key}: {c0:.1f} s + {c1:.3f} s/field (rms {np.sqrt(np.mean(res ** 2)):.1f} s, {len(t)} scans)")
(HERE / "speed_series_summary.json").write_text(json.dumps(out, indent=1))

lines = ["## Supplementary Table 6 | Time against area\n",
         "| Run | Fields | Area (mm²) | Scan (s) | To stitched files (s) | After the last field (s) | "
         "Scan per field (s) | Trusted fields | Laser locks |", "|---|---|---|---|---|---|---|---|---|"]
for r in runs:
    lines.append(f"| {r['tag']} | {r['fields']} | {r['area_mm2']:.0f} | {r['scan_s']} | {r['total_s']} | "
                 f"{r['finish_s']} | {r['scan_s'] / r['fields']:.2f} | {r['trusted']} | {r['laser_locks']} |")
ft = out["fit_total_s"]
lines += ["", f"FathomScan with the whole-slide speed changes, default settings (Fast: 2 × 2 binning; 4, 10 and "
          f"20 ms at 385, 473 and 568 nm; audit after every trusted field; laser autofocus only to seed and "
          f"recover), 2–3 October 2026, focus put on the tissue before each scan; spd_size: regions centred on "
          f"the slide; fin_new: the whole slide. Least squares over the {ft['n_scans']} scans: "
          f"{ft['intercept_s']:.1f} s + {ft['s_per_field']:.3f} s per field from Start to stitched files "
          f"(r.m.s. residual {ft['rms_residual_s']:.1f} s).", ""]
(HERE / "supp_table6_speed.md").write_text("\n".join(lines), encoding="utf-8")
print("wrote speed_series_summary.json, supp_table6_speed.md")
