"""Fig. 1c (4 Dec 2026): the section of steps 4-5 (run E, slide 2, AP 6.0 mm), DeepSlice's single plane and DEPTH's
placement, both at 10 um per pixel on white, on canvases of one size and scale, wide enough that DeepSlice's outline
(which runs past the tissue) is not cut.
  DeepSlice: the section as it lies (v12_export_nov25.py), DeepSlice 1.2.8 series.json (ds_run.py).
  DEPTH: the pipeline's final placement in replay_runElobe (FathomScan e35bd90), on the image the pipeline fits.
    python runE_fig1c.py  -> runE/render/fig1c_deepslice.png, fig1c_depth.png, fig1c.json"""
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage

sys.path.insert(0, "C:/Users/USER/FathomScan")
from PySide6.QtGui import QGuiApplication  # noqa: E402

app = QGuiApplication([])
from fathomscan import atlas as A  # noqa: E402

N = 24
UPX = 10.135412436724424
D = Path("C:/FathomScan-tmp/v12_panels/runE")
R = Path("C:/FathomScan-tmp/replay_runElobe")
OUT = D / "render"
VERM, BLUE, GREY = (213, 94, 0), (0, 114, 178), np.array((165, 165, 165))
PAD = 90                                     # px (0.9 mm) of glass added round the export


def grey(img, glass):
    """Tissue dark on white: the glass level -> white, the 99.7th percentile -> 15% grey."""
    hi = np.percentile(img, 99.7)
    v = np.clip((img - glass) / max(hi - glass, 1e-6), 0, 1)
    g = (255 * (1 - 0.85 * v)).astype(np.uint8)
    return np.stack([g, g, g], -1)


def draw(rgb, lab, col):
    """Region borders grey; the brain's outline in the method's colour: the atlas mask with its holes filled and
    specks under 0.02 mm2 dropped, so only outer outlines are drawn (no coloured dots)."""
    out = rgb.copy()
    b = A.boundaries(lab) & (lab > 0)
    out[b] = (0.55 * out[b] + 0.45 * GREY).astype(np.uint8)
    m = ndimage.binary_fill_holes(lab > 0)
    cl, k = ndimage.label(m)
    sizes = ndimage.sum(m, cl, range(1, k + 1)) * UPX ** 2
    m = np.isin(cl, [i + 1 for i, a in enumerate(sizes) if a >= 0.02e6])
    e = ndimage.binary_dilation(A.boundaries(m.astype(np.int32)), iterations=2)
    out[e] = col
    return out


# ---- DeepSlice, on the section as it lies, padded with glass so the outline fits
atlas = A.Atlas.load("kim_ccfbulb_mouse_25um")
g0 = np.asarray(Image.open(D / "img" / f"nov25_s{N:03d}.png"), np.float32)
H0, W0 = g0.shape
edge = np.concatenate([g0[:8].ravel(), g0[-8:].ravel(), g0[:, :8].ravel(), g0[:, -8:].ravel()])
glass = float(np.percentile(edge, 98))
padv = float(np.median(edge))
g = np.pad(g0, PAD, constant_values=padv)
H, W = g.shape
ds = {s["filename"]: s for s in json.load(open(D / "series.json"))["slices"]}[f"nov25_s{N:03d}.png"]
pl = A.placement_from_quicknii(ds["anchoring"], ds["width"], ds["height"], UPX * W0 / ds["width"])
xs = (np.arange(W) + 0.5) * UPX - W * UPX / 2
ys = (np.arange(H) + 0.5) * UPX - H * UPX / 2
lab_ds, _h = A.plane_labels(pl, atlas, xs, ys, (W * UPX / 2, H * UPX / 2))
img_ds = draw(grey(g, glass), lab_ds, BLUE)   # colour rule 4 Dec: DeepSlice blue

# ---- DEPTH, the pipeline's final placement, on the image the pipeline fits, at the same 10 um
entries = []
for s in ("slot1", "slot2", "slot3", "slot4"):
    sl, ss, name, _ = A.load_registration(R / s / "atlas_registration.json")
    entries.append(A.SlideEntry(R / s, sl, ss))
atlas2 = A.Atlas.load(name)
it = {q.number: q for q in A.series_items(entries)}[N]
img, upx = A.snap_image(it.slide, it.section, "385", UPX)
lab, _h, _u = A.section_labels(it.slide, it.section, atlas2, upx, margin_um=0.0)
gl2 = float(np.percentile(np.concatenate([img[:6].ravel(), img[-6:].ravel(), img[:, :6].ravel(), img[:, -6:].ravel()]), 98))
lab = lab[:img.shape[0], :img.shape[1]]
img_dp = draw(grey(img, gl2), lab, VERM)   # DEPTH vermilion


# ---- one canvas size: each cropped to what it draws (+0.3 mm), centred on a common white canvas
def content(rgb):
    m = (rgb < 245).any(-1)
    r, c = np.nonzero(m)
    k = 30
    return rgb[max(0, r.min() - k):r.max() + k + 1, max(0, c.min() - k):c.max() + k + 1]


a, b = content(img_ds), content(img_dp)
Hc, Wc = max(a.shape[0], b.shape[0]), max(a.shape[1], b.shape[1])
for name_, im in (("deepslice", a), ("depth", b)):
    can = np.full((Hc, Wc, 3), 255, np.uint8)
    y0, x0 = (Hc - im.shape[0]) // 2, (Wc - im.shape[1]) // 2
    can[y0:y0 + im.shape[0], x0:x0 + im.shape[1]] = im
    Image.fromarray(can).save(OUT / f"fig1c_{name_}.png")
info = {"um_per_px": UPX, "canvas_px": [Hc, Wc], "ap_mm": it.section.placement.ap_um / 1000.0,
        "upx_depth": float(upx)}
json.dump(info, open(OUT / "fig1c.json", "w"), indent=1)
print(info)
