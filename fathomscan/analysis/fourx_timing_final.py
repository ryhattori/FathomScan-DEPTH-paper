"""4x timing (from tenx_timing_final.py; 8-9 Oct 2026 final-code runs in obj4x_final).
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
WHICH = "final"
RUNS = Path(r"E:\Ryoma\FathomScan-data\obj4x_final\fathomscan_runs")
# 4x, laser off, 385 at 1.0 x 5 ms and 3-ms focus frames (the light A/B of 8 Oct). Ladder, section 11 x3,
# sections 9 and 5 (clamp-off arms), sections 1, 5, 9 and 5, 6, 9, 10: 8 Oct (aa14822 with the incremental seam
# warps of bc31347); sections 9, 10 and the nine sections: 8 Oct rerun with bc31347's leveling guard; all twelve
# sections, five scans: 9 Oct, 54f6806
GROUPS = [("1 field", ["t1_a", "t1_b"]), ("4 fields", ["t4_a", "t4_b"]), ("12 fields", ["t12_a", "t12_b"]),
          ("30 fields", ["t30_a", "t30_b"]), ("section 11", ["s11_final1", "s11_final2", "s11_final3"]),
          ("section 9", ["s9_clampoff"]), ("section 5", ["s5_clampoff"]), ("sections 9, 10", ["tm_s9s10_b"]),
          ("sections 1, 5, 9", ["tm_row1"]), ("sections 5, 6, 9, 10", ["tm_s5s6s9s10"]),
          ("nine sections", ["ws4x_b"]),
          ("twelve sections", ["wsfull_1", "wsfull_2", "wsfull_3", "wsfull_4", "wsfull_5"]),
          ("edge to edge", ["edge_1", "edge_2", "edge_3", "edge_4", "edge_5"])]
# edge to edge: the 3 Oct head-to-head rectangle moved to slot 3, 168 fields, 1,272 mm2 (9 Oct, 54f6806)
WHOLE = "wsfull_1"
OUTNAME = "fourx_timing_final.json"


def read(tag):
    log = (RUNS / tag / "data" / "fathomscan.log").read_text(encoding="utf-8", errors="replace")
    m = re.search(r"scan started: \d+ x \d+ tiles \((\d+) positions\).*?area ([\d.]+) mm\^2", log)
    t = re.search(r"total (?:(\d+) min )?(\d+) s from Start", log)
    fin = re.search(r"then (?:(\d+) min )?(\d+) s finishing", log)
    return (int(m.group(1)), float(m.group(2)), (int(t.group(1) or 0) * 60 + int(t.group(2))),
            (int(fin.group(1) or 0) * 60 + int(fin.group(2))) if fin else None)


out = {"scans": [], "note": "4x/0.20, FathomScan with the 4x calibration and flats, laser off; Start to stitched images, 3 channels"}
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
