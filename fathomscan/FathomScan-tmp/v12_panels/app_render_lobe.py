"""The same sections as FathomScan 21dfb60 placed them in the app's replay (replay_fast1cdt1): DEPTH's pose inside
FathomScan (unsnapped) and the final placement with the outline fit, drawn as make_oct29_panels does."""
import sys
from pathlib import Path
import numpy as np
from PIL import Image
sys.path.insert(0, "C:/Users/USER/FathomScan")
from PySide6.QtGui import QGuiApplication
app = QGuiApplication([])
from fathomscan import atlas as A
from scipy import ndimage
R = Path("C:/FathomScan-tmp/replay_nov25_5596722"); OUT = Path("C:/FathomScan-tmp/v12_panels/app")
entries = []
for s in ("slot1", "slot2", "slot3", "slot4"):
    sl, ss, name, _ = A.load_registration(R / s / "atlas_registration.json")
    entries.append(A.SlideEntry(R / s, sl, ss))
atlas = A.Atlas.load(name)
by_n = {it.number: it for it in A.series_items(entries)}
GREY = np.array((150, 150, 150))
def grey(img):
    lo, hi = np.percentile(img, [1, 99.7]); v = np.clip((img - lo) / max(hi - lo, 1e-6), 0, 1)
    g = (255 * (1 - 0.85 * v)).astype(np.uint8); return np.stack([g, g, g], -1)
def outline(rgb, lab, col):
    lab = lab[:rgb.shape[0], :rgb.shape[1]]; out = rgb.copy()
    b = A.boundaries(lab) & (lab > 0); out[b] = (0.5 * out[b] + 0.5 * GREY).astype(np.uint8)
    e = ndimage.binary_dilation(A.boundaries((lab > 0).astype(np.int32)), iterations=1); out[e] = col; return out
def labels_for(it, pl, upx):
    keep = it.section.placement; it.section.placement = pl
    try: lab, _h, _u = A.section_labels(it.slide, it.section, atlas, upx, margin_um=0.0)
    finally: it.section.placement = keep
    return lab
for n in map(int, sys.argv[1:]):
    it = by_n[n]; img, upx = A.snap_image(it.slide, it.section, "385"); g = grey(img)
    pl = it.section.placement
    Image.fromarray(outline(g, labels_for(it, A._unsnapped(pl), upx), (0, 114, 178))).save(OUT / f"s{n:03d}_app_depth.png")
    Image.fromarray(outline(g, labels_for(it, pl, upx), (213, 94, 0))).save(OUT / f"s{n:03d}_app_final.png")
    print(n, "ap", round(pl.ap_um / 1000, 2), A.real_section(it.section).note[:90], flush=True)
