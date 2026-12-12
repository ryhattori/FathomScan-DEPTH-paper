"""20x timing: Start to stitched images against fields and area, from run logs. Lines fitted to the scans of up
to FIT_MAX fields; the nine-section area (2,277 fields) is reported, not fitted.

The default (`final`) is the re-measurement of 8 Oct 2026 (E:\\Ryoma\\FathomScan-data\\obj20x_timing_final): FathomScan
a31b3fd, and the experiment guard caching the commanded position. The campaign of 7-8 Oct (`campaign`) ran
with a guard that read the stage before every move - ~0.2 s a field FathomScan never spends - and older code.

    python twentyx_timing.py [campaign]  -> twentyx_timing.json (twentyx_timing_campaign.json)
"""
import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WHICH = sys.argv[1] if len(sys.argv) > 1 else "final"
if WHICH == "campaign":
    RUNS = Path(r"E:\Ryoma\FathomScan-data\obj20x_campaign2\fathomscan_runs")
    GROUPS = [("1 field", ["t1_a", "t1_b"]), ("4 fields", ["t4_a", "t4_b"]), ("12 fields", ["t12_a", "t12_b"]),
              ("30 fields", ["t30_a", "t30_b"]), ("section 11", ["s11_rep1", "s11_rep2", "s11_rep3"]),
              ("section 9", ["s9_rep1", "s9_abA", "s9_abB"]), ("section 5", ["s5_rep1", "s5_abA", "s5_abB"]),
              ("sections 9, 10", ["tm_s9s10"]), ("sections 1, 5, 9", ["tm_row1"]),
              ("sections 5, 6, 9, 10", ["tm_s5s6s9s10"])]
    WHOLE = "ws20x_slot3"
    OUTNAME = "twentyx_timing_campaign.json"
else:
    RUNS = Path(r"E:\Ryoma\FathomScan-data\obj20x_timing_final\fathomscan_runs")
    GROUPS = [("1 field", ["t1_a", "t1_b"]), ("4 fields", ["t4_a", "t4_b"]), ("12 fields", ["t12_a", "t12_b"]),
              ("30 fields", ["t30_a", "t30_b"]), ("section 11", ["s11_aw"]), ("section 9", ["s9"]),
              ("section 5", ["s5"]), ("sections 9, 10", ["tm_s9s10_aw"]), ("sections 1, 5, 9", ["tm_row1_aw"]),
              ("sections 5, 6, 9, 10", ["tm_s5s6s9s10_aw"])]
    # 9 Oct 2026, 54f6806 (bands written on their own thread; tm_row1_aw on the same code just before): section 11,
    # the multi-section areas and the nine sections. The ladder (t1-t30) and sections 9, 5 are the 8 Oct runs
    # (a31b3fd), whose end-of-scan wait is 1-3 s either way.
    WHOLE = "ws20x_aw"
    OUTNAME = "twentyx_timing.json"


def read(tag):
    log = (RUNS / tag / "data" / "fathomscan.log").read_text(encoding="utf-8", errors="replace")
    m = re.search(r"scan started: \d+ x \d+ tiles \((\d+) positions\).*?area ([\d.]+) mm\^2", log)
    t = re.search(r"total (?:(\d+) min )?(\d+) s from Start", log)
    fin = re.search(r"then (?:(\d+) min )?(\d+) s finishing", log)
    return (int(m.group(1)), float(m.group(2)), (int(t.group(1) or 0) * 60 + int(t.group(2))),
            (int(fin.group(1) or 0) * 60 + int(fin.group(2))) if fin else None)


out = {"scans": [], "note": "20x/0.75, FathomScan with the 20x calibration and flats; Start to stitched images, 3 channels"}
# the lines are fitted to the scans of up to FIT_MAX fields, whose time is scanning; above, the streamed stitch can
# fall behind the scan (wide areas at 20x: the bottom row's 34 of 62 bands were still to draw at its last field)
FIT_MAX = 200
F, A, S = [], [], []
for what, tags in GROUPS:
    rows = [read(t) for t in tags]
    out["scans"].append({"what": what, "fields": rows[0][0], "area_mm2": rows[0][1], "seconds": [r[2] for r in rows],
                         "finish_s": [r[3] for r in rows], "fitted": rows[0][0] <= FIT_MAX})
    for r in rows:
        if r[0] <= FIT_MAX:
            F.append(r[0]); A.append(r[1]); S.append(r[2])
F, A, S = map(np.array, (F, A, S))
pf = np.polyfit(F, S, 1)
pa = np.polyfit(A, S, 1)
out["fit_fields"] = {"intercept_s": float(pf[1]), "s_per_field": float(pf[0]), "scans": int(len(F)), "max_fields": FIT_MAX,
                     "rms_s": float(np.sqrt(np.mean((S - np.polyval(pf, F)) ** 2)))}
out["fit_area"] = {"intercept_s": float(pa[1]), "s_per_mm2": float(pa[0]),
                   "rms_s": float(np.sqrt(np.mean((S - np.polyval(pa, A)) ** 2)))}
f, a, s, fin = read(WHOLE)
out["slide_9_sections"] = {"fields": f, "area_mm2": a, "seconds": s, "finish_s": fin,
                           "predicted_from_fit_s": float(np.polyval(pf, f))}
print(json.dumps({k: v for k, v in out.items() if k != "scans"}, indent=1))
for r in out["scans"]:
    print(r)
(HERE / OUTNAME).write_text(json.dumps(out, indent=1))
