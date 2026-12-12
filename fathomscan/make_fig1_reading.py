"""Fig. 1a step 4 (4 Dec 2026): the reading of the section of steps 4-5 (run E, slide 2, AP 6.0 mm) by the latest
DEPTH, taken from the replay's own atlas cache (replay_runElobe, FathomScan e35bd90). The same arrays as
fig_assets_v9.py's section-24 part, which read run E's 16 Oct cache (DEPTH 0.3.0).
    python make_fig1_reading.py <replay folder> <AP um of the section>"""
import glob
import pickle
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures" / "v9" / "assets"
R, AP = Path(sys.argv[1]), float(sys.argv[2])


def stretch(a, lo=1, hi=99.7):
    v = a[a > 0]
    p0, p1 = np.percentile(v, [lo, hi]) if v.size else (0, 1)
    return np.clip((a - p0) / max(p1 - p0, 1e-6), 0, 1)


best, bd = None, 1e9
for f in sorted(glob.glob(str(R / "slot2" / "atlas_cache" / "depth_*.pkl"))):
    for r in pickle.load(open(f, "rb")):
        if isinstance(r, dict) and "plane" in r and "pred" in r:
            d = abs(r["plane"]["ap_c"] - AP)
            if d < bd:
                best, bd = r, d
r = best
print("nearest reading:", round(bd, 1), "um off;", r["plane"])
raw = r["raw6"].astype(np.float32)
M = r["M"]
canvas = np.zeros((512, 512), np.float32)
yy, xx = np.mgrid[0:512, 0:512]
sx = (xx - M[0, 2]) / M[0, 0]
sy = (yy - M[1, 2]) / M[1, 1]
ok = (sx >= 0) & (sy >= 0) & (sx < raw.shape[1] - 1) & (sy < raw.shape[0] - 1)
canvas[ok] = raw[sy[ok].astype(int), sx[ok].astype(int)]
np.save(OUT / "s1_canvas.npy", (stretch(canvas, 1, 99.5) * 255).astype(np.uint8))
np.save(OUT / "s1_raw.npy", (stretch(raw, 1, 99.5) * 255).astype(np.uint8))
p = r["pred"]
np.savez(OUT / "s1_pred.npz", ccf=p["ccf"], log_b=p["log_b"], tissue=p["tissue"], tissue_fine=p["tissue_fine"],
         side=p["side_aux"], cells=r["cells"])
