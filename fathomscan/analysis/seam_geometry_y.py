"""Y seams again, with the pairwise referee's overlap floor at 5 %.

stitchcheck.correlate ignores shifts that leave under 10 % of the frame
overlapping; this scan's Y seams overlap 8.3 %, so the default referee could
only ever return that bound. Same prepare / correlate / refine_shift, floor
lowered.
"""
import json, math, statistics as st, sys
from pathlib import Path
import numpy as np, tifffile
sys.path.insert(0, r"C:\Users\USER\FathomScan")
from fathomscan.stitchcheck import prepare, correlate, refine_shift, DEFAULT_DOWNSAMPLE

SCAN = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\scan_20260929_160445\area1")
d = json.loads(Path("seam_geometry.json").read_text())
acq = json.loads((SCAN / "acquisition.json").read_text())
recs = {(r["row"], r["col"]): r for r in acq["records"] if r["channel"] == "385"}
def load(rc):
    return tifffile.imread(str(SCAN / recs[tuple(rc)]["file"])).astype(np.float32)
for p in d["pairs"]:
    if p["axis"] != "Y":
        continue
    A, B = load(p["a"]), load(p["b"])
    a, b = prepare(A, DEFAULT_DOWNSAMPLE), prepare(B, DEFAULT_DOWNSAMPLE)
    dy, dx, peak = correlate(a, b, min_overlap=0.05)
    dx, dy = dx * DEFAULT_DOWNSAMPLE, dy * DEFAULT_DOWNSAMPLE
    got = refine_shift(A, B, int(dx), int(dy))
    refined = got is not None
    if refined:
        dx, dy = dx + got[0], dy + got[1]
    p.update(along=dy, across=dx, peak=peak, refined=refined)
Path("seam_geometry.json").write_text(json.dumps(d, indent=1))
ys = [p for p in d["pairs"] if p["axis"] == "Y" and p["peak"] >= 0.1]
print("Y textured", len(ys), "refined", sum(p["refined"] for p in ys))
print(sorted(round(p["along"], 1) for p in ys)[:8], "...", sorted(round(p["along"], 1) for p in ys)[-5:])
