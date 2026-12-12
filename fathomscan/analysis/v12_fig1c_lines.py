"""Fig. 1c, area boundaries that read at the printed size (6 Dec 2026): the two sections
of v12_fig1c_pick.py redrawn with the inner boundaries in the row's colour, opaque, thinner than the outer outline;
the tissue lighter; optionally a coarser level of the atlas. Variants written side by side for choosing:
    python analysis/v12_fig1c_lines.py  -> C:/FathomScan-tmp/fig1c_lines/<variant>/ (the files fig1c_two reads)"""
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

UPX = 10.135412436724424
VERM, BLUE = (213, 94, 0), (0, 114, 178)
PAD = 90
# name: (ontology depth drawn, or None for every area; inner line px; outer line px; tissue darkness 0-1)
VARIANTS = {"all_areas": (None, 4, 9, 0.60), "depth7": (7, 5, 9, 0.60), "depth6": (6, 4, 9, 0.60),
            "depth5": (5, 5, 9, 0.60)}
DISK = ndimage.generate_binary_structure(2, 1)


def grey(img, glass, dark):
    hi = np.percentile(img, 99.7)
    v = np.clip((img - glass) / max(hi - glass, 1e-6), 0, 1)
    g = (255 * (1 - dark * v)).astype(np.uint8)
    return np.stack([g, g, g], -1)


def coarse(lab, atlas, depth):
    if depth is None:
        return lab
    ids = np.unique(lab)
    to = np.array([atlas.at_depth(int(i), depth) or int(i) if i else 0 for i in ids])
    return to[np.searchsorted(ids, lab)]


def thick(b, px):
    return ndimage.binary_dilation(b, DISK, iterations=max(0, (px - 1) // 2)) if px > 2 else b


def draw(rgb, lab, col, atlas, depth, wi, wo):
    out = rgb.copy()
    labc = coarse(lab, atlas, depth)
    out[thick(A.boundaries(labc) & (lab > 0), wi)] = col
    m = ndimage.binary_fill_holes(lab > 0)
    cl, k = ndimage.label(m)
    sizes = ndimage.sum(m, cl, range(1, k + 1)) * UPX ** 2
    m = np.isin(cl, [i + 1 for i, a in enumerate(sizes) if a >= 0.02e6])
    out[thick(A.boundaries(m.astype(np.int32)), wo)] = col
    return out


# ---- Fig. 1c, two sections (Ryoma's pick 5 Dec 2026 from paper/figures/v12/fig1c_candidates.png: 3 and 7)
D = Path("C:/FathomScan-tmp/v12_panels/nov25")            # DeepSlice 1.2.8 ensemble on the 25 Nov brain
R = Path("C:/FathomScan-tmp/replay_nov25_5596722")        # the 25 Nov brain placed with DEPTH 5596722 (9 Dec 2026; before: replay_nov25_a26f2ea; was replay_fast1c_main, FathomScan 430ac46)
ROOT = Path("C:/FathomScan-tmp/fig1c_lines")
PICK = (13, 59)
atlas = A.Atlas.load("kim_ccfbulb_mouse_25um")
DS = {s["filename"]: s for s in json.load(open(D / "series.json"))["slices"]}
entries = []
for s in ("slot1", "slot2", "slot3", "slot4"):
    sl, ss, name, _ = A.load_registration(R / s / "atlas_registration.json")
    entries.append(A.SlideEntry(R / s, sl, ss))
atlas2 = A.Atlas.load(name)
items = {q.number: q for q in A.series_items(entries)}


def content(rgb):
    m = (rgb < 245).any(-1)
    r, c = np.nonzero(m)
    k = 30
    return rgb[max(0, r.min() - k):r.max() + k + 1, max(0, c.min() - k):c.max() + k + 1]


infos = {v: {"um_per_px": UPX, "sections": []} for v in VARIANTS}
for N in PICK:
    fn = f"nov25_s{N:03d}.png"
    g0 = np.asarray(Image.open(D / "img" / fn), np.float32)
    H0, W0 = g0.shape
    edge = np.concatenate([g0[:8].ravel(), g0[-8:].ravel(), g0[:, :8].ravel(), g0[:, -8:].ravel()])
    glass, padv = float(np.percentile(edge, 98)), float(np.median(edge))
    g = np.pad(g0, PAD, constant_values=padv)
    H, W = g.shape
    ds = DS[fn]
    pl = A.placement_from_quicknii(ds["anchoring"], ds["width"], ds["height"], UPX * W0 / ds["width"])
    xs = (np.arange(W) + 0.5) * UPX - W * UPX / 2
    ys = (np.arange(H) + 0.5) * UPX - H * UPX / 2
    lab_ds, _ = A.plane_labels(pl, atlas, xs, ys, (W * UPX / 2, H * UPX / 2))
    it = items[N]
    img, upx = A.snap_image(it.slide, it.section, "385", UPX)
    lab, _h, _u = A.section_labels(it.slide, it.section, atlas2, upx, margin_um=0.0)
    gl2 = float(np.percentile(np.concatenate([img[:6].ravel(), img[-6:].ravel(), img[:, :6].ravel(), img[:, -6:].ravel()]), 98))
    for v, (depth, wi, wo, dark) in VARIANTS.items():
        OUT = ROOT / v
        OUT.mkdir(parents=True, exist_ok=True)
        info = infos[v]
        a = content(draw(grey(g, glass, dark), lab_ds, BLUE, atlas, depth, wi, wo))
        b = content(draw(grey(img, gl2, dark), lab[:img.shape[0], :img.shape[1]], VERM, atlas2, depth, wi, wo))
        Hc, Wc = max(a.shape[0], b.shape[0]), max(a.shape[1], b.shape[1])
        for nm, im in (("deepslice", a), ("depth", b)):
            can = np.full((Hc, Wc, 3), 255, np.uint8)
            y0, x0 = (Hc - im.shape[0]) // 2, (Wc - im.shape[1]) // 2
            can[y0:y0 + im.shape[0], x0:x0 + im.shape[1]] = im
            Image.fromarray(can).save(OUT / f"s{N:03d}_{nm}.png")
        info["sections"].append({"n": N, "ap_mm": round(it.section.placement.ap_um / 1000.0, 2), "canvas_px": [Hc, Wc]})
for v in VARIANTS:
    json.dump(infos[v], open(ROOT / v / "fig1c2.json", "w"), indent=1)
print({v: infos[v]["sections"] for v in VARIANTS})
