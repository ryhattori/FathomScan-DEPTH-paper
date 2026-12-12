"""Fig. 1a step 1 (9 Dec 2026, Ryoma): the four slides of the brain that step 6 rebuilds in 3D (scan of 19 Oct 2026,
16:24; 77 sections, olfactory bulb to cerebellum), in place of the 47-section series' slides. Same processing as
fig_assets_v9.py's slides: merged 385 (cyan) / 473 (green) / 568 (red), every 12th pixel (20 um), 1-99.7 percentile.
    python fig1a_step1_wholebrain.py -> figures/v9/assets/wb_slide{1-4}_rgb.npy"""
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures" / "v9" / "assets"
SCAN = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\scan_20261019_162453")


def stretch(a, lo=1, hi=99.7):
    v = a[a > 0]
    p0, p1 = np.percentile(v, [lo, hi]) if v.size else (0, 1)
    return np.clip((a - p0) / max(p1 - p0, 1e-6), 0, 1)


for s in range(1, 5):
    chans = {}
    for ch in ("385", "473", "568"):
        m = tifffile.memmap(str(SCAN / f"slot{s}" / f"stitched_ch{ch}.tif"), mode="r")
        chans[ch] = stretch(np.asarray(m[::12, ::12], np.float32))
    c, g, r = chans["385"], chans["473"], chans["568"]
    rgb = np.stack([np.clip(0.9 * r, 0, 1), np.clip(0.8 * g + 0.6 * c, 0, 1), np.clip(0.9 * c, 0, 1)], -1)
    np.save(OUT / f"wb_slide{s}_rgb.npy", (rgb * 255).astype(np.uint8))
    print("slide", s, rgb.shape)
