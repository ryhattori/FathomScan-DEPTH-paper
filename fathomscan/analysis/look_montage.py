"""Which plane is in focus where the two reference measures disagree?

    python look_montage.py

For each field of benchmark/replicate/look_385.json (z-stacks saved frame by
frame, experiments/zstack_truth.py save=1), three crops of the same place:
the plane FathomScan imaged (the median of rep1-3), the Brenner best plane and
FathomScan-score's best plane. One contrast stretch per row, so only sharpness
differs. The crop is the most textured 480 x 480 px window of the FathomScan
plane (bin 2, 1.69 um/px, so 0.81 mm across). Writes look_montage.png.
"""
import json
from pathlib import Path

import numpy as np
import tifffile
from PySide6.QtCore import QRectF, Qt
from PySide6.QtGui import QColor, QFont, QGuiApplication, QImage, QPainter
from scipy import ndimage as ndi

HERE = Path(__file__).resolve().parent
REP = HERE.parent / "benchmark" / "replicate"
look = json.loads((REP / "look_385.json").read_text())
FR = REP / "look_385_run" / "frames"
CROP = 480
STEP = look["step"]


def frame(f, dz):
    d = round(dz / STEP) * STEP
    d = max(-look["half"], min(look["half"], d))
    return tifffile.imread(str(FR / f"r{f['row']:02d}c{f['col']:02d}_z{d:+05.1f}.tif")).astype(np.float32), d


app = QGuiApplication([])
cell, gap, head, lab = CROP, 12, 70, 44
cols = 3
W = cols * cell + (cols + 1) * gap
H = head + len(look["fields"]) * (cell + lab + gap) + gap
img = QImage(W, H, QImage.Format_RGB32)
img.fill(QColor("#ffffff"))
p = QPainter(img)
p.setRenderHint(QPainter.TextAntialiasing)
p.setFont(QFont("Segoe UI", 15, QFont.DemiBold))
p.setPen(QColor("#111111"))
p.drawText(QRectF(gap, 8, W - 2 * gap, 30), Qt.AlignLeft | Qt.AlignVCenter,
           "385 nm, same place at three focus heights (one stretch per row)")
p.setFont(QFont("Segoe UI", 12))
p.setPen(QColor("#555555"))
p.drawText(QRectF(gap, 36, W - 2 * gap, 26), Qt.AlignLeft | Qt.AlignVCenter,
           "left: where FathomScan imaged  ·  middle: Brenner's best plane  ·  right: FathomScan score's best plane")
y = head
for f in look["fields"]:
    z0 = f["z0"]
    planes = [("FathomScan imaged", 0.0),
              ("Brenner best", f["best"]["brenner"] - z0),
              ("own-score best", f["best"]["fathomscan"] - z0)]
    ims = [frame(f, dz) for _, dz in planes]
    base = ims[0][0]
    hp = base - ndi.gaussian_filter(base, 8)
    tex = ndi.uniform_filter(hp * hp, CROP // 2)
    m = CROP // 2
    tex[:m, :], tex[-m:, :], tex[:, :m], tex[:, -m:] = 0, 0, 0, 0
    cy, cx = np.unravel_index(np.argmax(tex), tex.shape)
    sl = (slice(cy - m, cy + m), slice(cx - m, cx + m))
    crops = [im[sl] for im, _ in ims]
    lo, hi = np.percentile(np.concatenate([c.ravel() for c in crops]), [0.5, 99.7])
    for k, ((name, _), (_, d), c) in enumerate(zip(planes, ims, crops)):
        a = np.clip((c - lo) / max(hi - lo, 1e-6) * 255, 0, 255).astype(np.uint8)
        q = QImage(np.ascontiguousarray(a).tobytes(), CROP, CROP, CROP, QImage.Format_Grayscale8).copy()
        x = gap + k * (cell + gap)
        p.drawImage(x, y, q)
        br = [r["brenner"] for r in f["scores"]]
        i = int(np.argmin([abs(z - (z0 + d)) for z in f["zs"]]))
        p.setPen(QColor("#111111"))
        p.setFont(QFont("Segoe UI", 11, QFont.DemiBold))
        p.drawText(QRectF(x, y + cell + 2, cell, 20), Qt.AlignLeft | Qt.AlignVCenter,
                   f"r{f['row']:02d}c{f['col']:02d}  {name}")
        p.setFont(QFont("Segoe UI", 10))
        p.setPen(QColor("#555555"))
        p.drawText(QRectF(x, y + cell + 22, cell, 18), Qt.AlignLeft | Qt.AlignVCenter,
                   f"{d:+.0f} um from FathomScan's height · Brenner {br[i] / max(br):.2f} of its best")
    y += cell + lab + gap
p.end()
out = REP / "look_montage.png"
img.save(str(out))
print("->", out)
