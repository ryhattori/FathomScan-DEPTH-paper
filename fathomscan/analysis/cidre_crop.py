"""Fig. 3f's junction under CIDRE's correction (13 Nov 2026): the same four fields, crop and display range as
fig4_crops.py's "flat|..." crops (scan e3_B1, 568 nm), the tiles corrected as the CIDRE plugin corrects them, (I - z) / v,
with the model cidre_flat.py fitted on the scan's own tiles as scanned. Writes figures/assets/fig3_cidre_crop.npz.
    <fsbench-venv>/python cidre_crop.py"""
import json
import re
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage

HERE = Path(__file__).resolve().parent
ASSETS = HERE.parent / "figures" / "assets"
R = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
S = next((R / "e3_B1" / "scans").glob("scan_*/area1"))
M = Path(r"C:\FathomScan-tmp\cidre\models\e3_B1_568_raw")
H, W = 1500, 2048
meta = json.loads((ASSETS / "fig4_crops.json").read_text())
quad = [tuple(k) for k in meta["junction"]]
pos = {}
for line in (S / "TileConfiguration_ch385.txt").read_text().splitlines():
    m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)\)", line.strip())
    if m:
        pos[(int(m.group(1)), int(m.group(2)))] = np.array([float(m.group(3)), float(m.group(4))])
v = np.loadtxt(str(M / "cidre_model_v.csv"), delimiter=",", dtype=np.float32)
z = np.loadtxt(str(M / "cidre_model_z.csv"), delimiter=",", dtype=np.float32)
P = v / v.mean()
centres = {k: pos[k] + np.array([W / 2, H / 2]) for k in quad}
jx = np.mean([centres[k][0] for k in quad])
jy = np.mean([centres[k][1] for k in quad])
half = meta["flat_px"] // 2
gx, gy = np.meshgrid(np.arange(jx - half, jx + half), np.arange(jy - half, jy + half))
own = np.argmin(np.stack([np.hypot(gx - centres[k][0], gy - centres[k][1]) for k in quad]), 0)
img = np.zeros(gx.shape, np.float32)
for i, k in enumerate(quad):
    corr = (tifffile.imread(str(S / f"r{k[0]:03d}_c{k[1]:03d}_ch568.tif")).astype(np.float32) - z) / P
    lx, ly = gx - pos[k][0], gy - pos[k][1]
    m = (own == i) & (lx >= 0) & (lx < W - 1) & (ly >= 0) & (ly < H - 1)
    img[m] = ndimage.map_coordinates(corr, [ly[m], lx[m]], order=1)
old = np.load(ASSETS / "fig4_crops.npz")
print("check against the kept crops: none", float(np.median(old["flat|none"])), "FathomScan", float(np.median(old["flat|FathomScan"])),
      "CIDRE", float(np.median(img)), "shape", img.shape, old["flat|none"].shape)
np.savez_compressed(ASSETS / "fig3_cidre_crop.npz", **{"flat|CIDRE": img})
print("wrote fig3_cidre_crop.npz")
