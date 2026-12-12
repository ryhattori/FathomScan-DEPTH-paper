"""Fig. 6e images: three sections of the 12 Nov brain, tdTomato (red, over the section's own background: 0 at it,
full at SAT times above it) over DAPI (grey-blue), the atlas's outlines as registered. Saves npy RGB arrays and a
preview PNG in round25/."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, "C:/Users/USER/FathomScan")
from PySide6.QtGui import QGuiApplication  # noqa: E402
app = QGuiApplication([])
from fathomscan import atlas as A  # noqa: E402

R = Path("C:/FathomScan-tmp/replay_nov12_5596722")
OUT = Path("C:/FathomScan-tmp/round26_5596722")
UM = 10.0
SAT = 3.0                                   # red full at 3 x above background (the injection saturates; axons show)
J = json.load(open(OUT / "fig6e.json"))
glass = {int(k): v for k, v in json.load(open(OUT / "signal.json"))["glass"].items()}
base = {tuple(int(x) for x in k.split("/")): v for k, v in J["base"].items()}
atlas = A.Atlas.load("kim_ccfbulb_mouse_25um")
items, off = [], 0
for k, slot in enumerate(("slot1", "slot2", "slot3", "slot4"), 1):
    sl, secs, name, doc = A.load_registration(R / slot / "atlas_registration.json")
    items += [(k, it) for it in A.slide_items(sl, secs, k, off)]
    off += len(secs)
import re  # noqa: E402
_area = {}


def area_id(v: int) -> int:
    """A cortical layer's area (its parent), else the region itself."""
    if v not in _area:
        _area[v] = v
        if v and re.search(r"-(1|2/3|2|3|4|5|6a|6b|6)$", atlas.acronym(v)):
            path = atlas.path_of(v)
            _area[v] = path[-2] if len(path) > 1 else v
    return _area[v]


picks = [float(a) for a in sys.argv[1].split(",")] if len(sys.argv) > 1 else [4.0, 4.88, 7.38]
from PIL import Image  # noqa: E402
prev = []
meta = []
for ap in picks:
    k, it = min(items, key=lambda ki: abs(ki[1].section.placement.ap_um / 1000 - ap) if ki[1].section.placement else 1e9)
    red, upx = A.section_image(it.slide, it.section, "568", UM, margin_um=150.0, average=True)
    dapi, _u = A.section_image(it.slide, it.section, "385", UM, margin_um=150.0, average=True)
    labels, hemi, _u2 = A.section_labels(it.slide, it.section, atlas, UM, margin_um=150.0)
    h, w = min(red.shape[0], labels.shape[0]), min(red.shape[1], labels.shape[1])
    red, dapi, labels = red[:h, :w], dapi[:h, :w], labels[:h, :w]
    b = base[(k, it.number)]
    s = (red - glass[k]["568"]) / b - 1.0
    rch = np.clip(s / SAT, 0, 1) ** 0.7
    tissue = A.tissue_mask(dapi, upx)
    d = np.clip((dapi - glass[k]["385"]) / np.percentile(dapi[tissue] - glass[k]["385"], 99.5), 0, 1) if tissue is not None else dapi * 0
    rgb = np.dstack([0.32 * d, 0.36 * d, 0.48 * d])
    rgb = 1 - (1 - rgb) * (1 - np.dstack([rch, 0.18 * rch, 0.12 * rch]))            # red screened over DAPI
    area_ids = np.zeros_like(labels)                 # cortical layers merged into their areas: their outlines only
    for v in np.unique(labels):
        area_ids[labels == v] = area_id(int(v))
    edge = A.boundaries(area_ids) & (labels > 0)
    rgb[edge] = rgb[edge] * 0.45 + np.array([1.0, 1.0, 1.0]) * 0.55          # colour rule 4 Dec 2026: white outlines
    # the atlas's orientation (as the explorer draws it): the animal's left on the right
    hw = hemi[:h, :w]
    left_on_left = np.mean(hw[:, : w // 2][labels[:, : w // 2] > 0] > 0) > 0.5
    if left_on_left:
        rgb = rgb[:, ::-1]
    np.save(OUT / f"fig6e_ap{ap:.2f}.npy", (np.clip(rgb, 0, 1) * 255).astype(np.uint8))
    meta.append({"ap_mm": round(it.section.placement.ap_um / 1000, 2), "slide": k, "section": it.number,
                 "um_per_px": upx, "shape": [h, w], "mirrored": it.section.placement.mirrored,
                 "flipped_to_atlas_view": bool(left_on_left)})
    im = Image.fromarray((np.clip(rgb, 0, 1) * 255).astype(np.uint8))
    im.thumbnail((900, 900))
    prev.append(im)
    print(meta[-1], flush=True)
json.dump({"sat": SAT, "um": UM, "sections": meta}, open(OUT / "fig6e_images.json", "w"), indent=1)
W = sum(p.width for p in prev) + 20 * (len(prev) - 1)
canvas = Image.new("RGB", (W, max(p.height for p in prev)), (0, 0, 0))
x = 0
for p in prev:
    canvas.paste(p, (x, 0))
    x += p.width + 20
canvas.save(OUT / "fig6e_preview.png")
