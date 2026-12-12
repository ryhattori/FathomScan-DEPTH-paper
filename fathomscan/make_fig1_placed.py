"""Fig. 1a step 5 and Fig. 4b (right): the damaged section of step 4 (AP 6.0 mm, hemispheres apart; the 47-section
series) as placed, with the atlas outline fitted ("snapped") to the tissue, each hemisphere on its own (user, 13 Nov
2026: the screenshot used before showed the placement without the outline fit). From the series' registration replayed
on 21 Oct 2026 (replay_runE), read with the current FathomScan; nothing is re-registered.
    python make_fig1_placed.py   -> figures/v9/assets/s1_placed_snapped.png (+ .json)"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, "C:/Users/USER/FathomScan")
from PySide6.QtGui import QGuiApplication  # noqa: E402

app = QGuiApplication([])
from fathomscan import atlas as A  # noqa: E402
from PIL import Image  # noqa: E402
from scipy import ndimage  # noqa: E402

R = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(r"E:\Ryoma\FathomScan-data\tmp_from_C_20261021\replay_runE")
OUT = Path(__file__).resolve().parent / "figures" / "v9" / "assets"
entries, doc0 = [], None
for s in ("slot1", "slot2", "slot3", "slot4"):
    sl, ss, name, doc = A.load_registration(R / s / "atlas_registration.json")
    doc0 = doc0 or (name, doc)
    entries.append(A.SlideEntry(R / s, sl, ss))
items = A.series_items(entries)
atlas = A.Atlas.load(doc0[0])
placed = [it for it in items if it.section.placement is not None]
it = min(placed, key=lambda q: abs(q.section.placement.ap_um - 6005.0))
pl = it.section.placement
img, upx = A.snap_image(it.slide, it.section, "385")
tissue = A.tissue_mask(img, upx)


def labels_for(p):
    keep = it.section.placement
    it.section.placement = p
    try:
        lab, _h, _u = A.section_labels(it.slide, it.section, atlas, upx, margin_um=0.0)
    finally:
        it.section.placement = keep
    return lab


def dice(lab):
    h, w = min(lab.shape[0], tissue.shape[0]), min(lab.shape[1], tissue.shape[1])
    a, b = lab[:h, :w] > 0, tissue[:h, :w]
    return float(2 * (a & b).sum() / max(1, a.sum() + b.sum()))


la, lb = labels_for(pl), labels_for(A._unsnapped(pl))
lo, hi = np.percentile(img, [1, 99.7])
v = np.clip((img - lo) / max(hi - lo, 1e-6), 0, 1)
g = (255 * v).astype(np.uint8)                                   # tissue bright on black, as step 4 shows it
rgb = np.stack([g, g, g], -1).astype(float)
lab = la[:rgb.shape[0], :rgb.shape[1]]
inner = A.boundaries(lab) & (lab > 0)
rgb[inner] = 0.45 * rgb[inner] + 0.55 * np.array((240, 228, 66))    # atlas regions, yellow
edge = ndimage.binary_dilation(A.boundaries((lab > 0).astype(np.int32)), iterations=1)
rgb[edge] = (240, 228, 66)
im = Image.fromarray(rgb.astype(np.uint8))
im = im.resize((im.width * 2, im.height * 2), Image.NEAREST)
im.save(OUT / "s1_placed_snapped.png")
meta = {"section_number": it.number, "slide": it.slide_index, "ap_mm": pl.ap_um / 1000.0, "um_per_px": upx / 2,
        "dice_unsnapped": dice(lb), "dice_snapped": dice(la), "pieces": len(pl.pieces), "image_px": [im.height, im.width],
        "note": getattr(A.real_section(it.section), "note", "")}
json.dump(meta, open(OUT / "s1_placed_snapped.json", "w"), indent=1)
print(json.dumps(meta))
