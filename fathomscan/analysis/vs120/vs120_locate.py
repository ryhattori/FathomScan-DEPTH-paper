"""Locate each VS120 z-stack within its slide's automatic scan (both half resolution, DAPI) and save previews.
Coarse: NCC at 1/8 of half resolution of the stack's sharpest plane over the scan. Writes WORK/locate.json and
WORK/preview/*.npy (1/8 bins)."""
import json
import sys

import numpy as np

sys.path.insert(0, r"C:\Users\gpurunner")
from vs120_common import HALF, WORK, binmean, load, ncc_fft, metrics  # noqa: E402

F = 8
PRE = WORK / "preview"
PRE.mkdir(exist_ok=True)
out = {}
for S in ("S2", "S3", "S4", "S5"):
    si, scan = load(f"scan_{S}")
    sc = binmean(scan[0, 0], F)
    np.save(PRE / f"scan_{S}.npy", sc.astype(np.float32))
    lsc = np.log1p(sc)
    for k in "abc":
        tag = f"stack_{S}_{k}"
        if not (HALF / f"{tag}.json").exists():
            continue
        ti, st = load(tag)
        # sharpest plane by Brenner on a 1/2 bin
        br = [metrics(binmean(st[0, z], 2))["brenner"] for z in range(ti["Z"])]
        zb = int(np.argmax(br))
        pl = binmean(st[0, zb], F)
        np.save(PRE / f"{tag}.npy", pl.astype(np.float32))
        lp = np.log1p(pl)
        py, px_ = lp.shape
        bg = float(np.median(lsc))
        big = np.pad(lsc, ((py, py), (px_, px_)), constant_values=bg)
        m = ncc_fft(big, lp)
        # require at least half of the stack's area to overlap the scan
        yy, xx = np.mgrid[0:m.shape[0], 0:m.shape[1]]
        oy_, ox_ = yy - py, xx - px_
        ovy = np.clip(np.minimum(oy_ + py, lsc.shape[0]) - np.maximum(oy_, 0), 0, None)
        ovx = np.clip(np.minimum(ox_ + px_, lsc.shape[1]) - np.maximum(ox_, 0), 0, None)
        m = np.where(ovy * ovx >= 0.5 * py * px_, m, -1)
        iy, ix = np.unravel_index(int(np.argmax(m)), m.shape)
        iy, ix = iy - py, ix - px_
        srt = np.sort(m.ravel())
        out[tag] = {"slide": S, "zbest_index": zb, "brenner": br, "z_um": ti["z_um"],
                    "offset_half_px": [int(iy * F), int(ix * F)], "ncc": float(m.max()),
                    "ncc_second": float(srt[-200]), "stack_shape": [ti["Y"], ti["X"]],
                    "scan_shape": [si["Y"], si["X"]], "um_per_px": ti["um_per_px"]}
        print(tag, out[tag]["offset_half_px"], round(out[tag]["ncc"], 3), "z best", ti["z_um"][zb], flush=True)
(WORK / "locate.json").write_text(json.dumps(out, indent=1))
