"""Full-resolution crops of the stitched 385-nm image across seams, 5 % vs 10 % overlap.

    python overlap_seam_crops.py <out.png>

For each scan, the seams nearest the slide centre with tissue on both sides:
two X seams (vertical lines) and two Y seams (horizontal lines), each crop
centred on the seam, from the stitched TIFF FathomScan wrote during the scan.
Tile positions come from the scan's TileConfiguration (calibrated stage
lattice); the crop is 480 px (0.8 mm) square and the seam runs through its
middle. Each crop is displayed from its own 1st to 99.7th percentile.
"""
import glob
import re
import sys
from pathlib import Path

import numpy as np
import tifffile
from PySide6.QtGui import QImage

GUI = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30\fathomscan_runs")
SCANS = {"5%": "ov5", "10%": "bench_default"}
HALF = 240
TW, TH = 2048, 1500                                  # tile size, px


def layout(folder):
    pos = {}
    for line in (folder / "TileConfiguration_ch385.txt").read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.]+), ([-\d.]+)\)", line.strip())
        if m:
            pos[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))
    return pos


rows_out = []
for label, tag in SCANS.items():
    folder = Path(glob.glob(str(GUI / tag / "scans" / "scan_*" / "area1"))[0])
    pos = layout(folder)
    img = tifffile.memmap(str(folder / "stitched_ch385.tif"))
    nr = 1 + max(r for r, _ in pos)
    mid = nr // 2
    seams = []
    for r, c in ((mid, 1), (mid + 1, 3)):            # X seams: between (r, c) and (r, c+1)
        x = 0.5 * (pos[(r, c + 1)][0] + pos[(r, c)][0] + TW)
        y = pos[(r, c)][1] + TH / 2
        seams.append(("X", x, y))
    for r, c in ((mid, 2), (mid - 2, 1)):            # Y seams: between (r, c) and (r+1, c)
        x = pos[(r, c)][0] + TW / 2
        y = 0.5 * (pos[(r, c)][1] + pos[(r + 1, c)][1] + TH)
        seams.append(("Y", x, y))
    crops = []
    for axis, x, y in seams:
        x, y = int(round(x)), int(round(y))
        cr = np.asarray(img[y - HALF:y + HALF, x - HALF:x + HALF], np.float32)
        lo, hi = np.percentile(cr, 1.0), np.percentile(cr, 99.7)
        crops.append(np.clip((cr - lo) / max(hi - lo, 1.0), 0, 1))
        print(f"{label}: {axis} seam at ({x}, {y}) px")
    gap = np.ones((2 * HALF, 12), np.float32)
    rows_out.append(np.concatenate(sum([[c, gap] for c in crops], [])[:-1], axis=1))
sheet = np.concatenate([rows_out[0], np.ones((12, rows_out[0].shape[1]), np.float32), rows_out[1]], axis=0)
b = (sheet * 255).astype(np.uint8)
QImage(b.tobytes(), b.shape[1], b.shape[0], b.shape[1], QImage.Format_Grayscale8).save(sys.argv[1])
print("rows: 5% overlap (top), 10% default (bottom); crops: X, X, Y, Y seams")
