"""Tile rows of a VS120 scan from the brightness step on tissue (568 nm): profile over rows of the mean log ratio
across each row boundary, folded at the period; for slides whose background shading is too faint for vs120_seamgrid.
Updates WORK/grid_<S>.json's y entry (period, phase, bands = one band with the found phase)."""
import json
import sys

import numpy as np

sys.path.insert(0, r"C:\Users\gpurunner")
from vs120_common import WORK, load  # noqa: E402

S = sys.argv[1]
_, c12 = load(f"scanC12_{S}")
_, dp = load(f"scan_{S}")
img = c12[1, 0]
H, W = img.shape
p20 = float(np.percentile(np.asarray(img[::16, ::16]), 20))
d20 = float(np.percentile(np.asarray(dp[0, 0][::16, ::16]), 20))
prof = np.zeros(H)
cnt = np.zeros(H)
for x0 in range(0, W, 4096):
    a = np.asarray(img[:, x0:x0 + 4096], np.float32)
    t = np.asarray(dp[0, 0][:, x0:x0 + 4096], np.float32) > 3 * d20
    L = np.log(np.maximum(a, 1))
    up = np.zeros_like(L)
    dn = np.zeros_like(L)
    for k in range(2, 6):
        up[:-k] += L[k:] / 4
        dn[k - 1:] += L[:H - k + 1] / 4
    ok = t & (a > 1.5 * p20)
    s = np.abs(up - dn)
    prof += (s * ok).sum(1)
    cnt += ok.sum(1)
prof = prof / np.maximum(cnt, 1)
prof[cnt < 200] = np.nan
good = ~np.isnan(prof)
best = None
for P in np.arange(450.0, 467.0, 0.05):
    ph = np.floor(np.arange(H) % P).astype(int)
    n = int(round(P)) + 1
    f = np.bincount(ph[good], prof[good], minlength=n) / np.maximum(np.bincount(ph[good], minlength=n), 1)
    i = int(np.argmax(f[:int(P)]))
    sc = f[i] / np.median(f[:int(P)])
    if best is None or sc > best[2]:
        best = (float(P), i, float(sc))
P, phase, sc = best
print(S, "y from tissue: period", round(P, 2), "phase", phase, "peak/median", round(sc, 2))
if len(sys.argv) > 2:
    sys.exit()
g = json.loads((WORK / f"grid_{S}.json").read_text())
g["y_shading"] = g["y"]
# the step profile peaks on the row just above the boundary (dn ends at r, up starts at r+2): boundary ~ r + 0.5
g["y"] = {"period": P, "phase_maxstep": phase, "bands": [], "from": "tissue step"}
(WORK / f"grid_{S}.json").write_text(json.dumps(g))
