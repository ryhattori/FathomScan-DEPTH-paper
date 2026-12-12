"""The injection in 3D (12 Nov brain): the series rebuilt in the atlas's space (25 um, nearest section), tdTomato as
signal over each section's unlabelled tissue (fig6e.json's bases) - 1; the voxels above 1 (twice background) and
above 5, their centre and extent along AP, DV and ML, each hemisphere's share; and the three projections (max over
each axis) of the signal for the figure. Writes extent3d.json and proj_*.npy."""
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
VOX = 25.0
J = json.load(open(OUT / "fig6e.json"))
glass = {int(k): v for k, v in json.load(open(OUT / "signal.json"))["glass"].items()}
base = {tuple(int(x) for x in k.split("/")): v for k, v in J["base"].items()}
atlas = A.Atlas.load("kim_ccfbulb_mouse_25um")
entries = []
for s in sorted(p.name for p in R.iterdir() if (p / "atlas_registration.json").exists()):
    sl, ss, name, doc = A.load_registration(R / s / "atlas_registration.json")
    entries.append(A.SlideEntry(R / s, sl, ss))
items = [it for it in A.series_items(entries) if it.section.placement is not None]
vol = A.reconstruct(items, atlas, ["385", "568"], voxel_um=VOX, fill="nearest", tissue_channel="385")
red = vol.channels["568"].astype(np.float32)
src = vol.source
inside = src >= 0
# each voxel's signal: its section's glass off, over that section's unlabelled red
gl = np.array([glass[it.slide_index]["568"] for it in vol.items], np.float32)
bs = np.array([base.get((it.slide_index, it.number), np.nan) for it in vol.items], np.float32)
sig = np.full(red.shape, np.nan, np.float32)
sig[inside] = (red[inside] - gl[src[inside]]) / bs[src[inside]] - 1.0
tissue = inside & (red > 0)
o, v = vol.origin_um, vol.voxel_um
mid = atlas.midline_ml_um


def coords(mask):
    z, y, x = np.nonzero(mask)
    return o[0] + (z + 0.5) * v, o[1] + (y + 0.5) * v, o[2] + (x + 0.5) * v


out = {"voxel_um": v, "midline_ml_um": mid, "levels": {}}
for lvl in (1.0, 5.0):
    m = tissue & (sig > lvl)
    ap, dv, ml = coords(m)
    w = sig[m] - lvl
    left = ml > mid                              # the atlas's +ML side is the animal's left (plane_labels)
    out["levels"][str(lvl)] = {
        "volume_mm3": round(float(m.sum()) * (v / 1000) ** 3, 3),
        "centre_mm": {"AP": round(float(np.average(ap, weights=w)) / 1000, 2),
                      "DV": round(float(np.average(dv, weights=w)) / 1000, 2),
                      "ML_from_midline": round(float(np.average(ml - mid, weights=w)) / 1000, 2)},
        "extent_mm_5_95": {"AP": [round(float(np.percentile(ap, q)) / 1000, 2) for q in (5, 95)],
                           "DV": [round(float(np.percentile(dv, q)) / 1000, 2) for q in (5, 95)],
                           "ML_from_midline": [round(float(np.percentile(ml - mid, q)) / 1000, 2) for q in (5, 95)]},
        "left_share": round(float(left.mean()), 3)}
    print(lvl, json.dumps(out["levels"][str(lvl)]), flush=True)
# where the core lies in the atlas: the share of the >5 voxels in each region (areas, layers merged)
m = tissue & (sig > 5.0)
z, y, x = np.nonzero(m)
pts = np.stack([o[0] + (z + 0.5) * v, o[1] + (y + 0.5) * v, o[2] + (x + 0.5) * v], -1)
lab = atlas.sample(pts, "annotation").astype(np.int64)
import re  # noqa: E402
names = {}
for L in lab:
    a = re.sub(r"-(1|2/3|2|3|4|5|6a|6b|6)$", "", atlas.acronym(int(L))) if L else "outside"
    names[a] = names.get(a, 0) + 1
tot = sum(names.values())
out["core_regions"] = {k: round(c / tot, 3) for k, c in sorted(names.items(), key=lambda kv: -kv[1])[:8]}
print("core (>5) by region:", out["core_regions"])
# projections of the signal for the figure (max along each axis), and the brain's outline
s0 = np.where(tissue, np.nan_to_num(sig, nan=0.0), 0.0)
s0 = np.clip(s0, 0, 25)                          # the mean over each axis's tissue (a speck in one section fades)
for ax_, nm in ((0, "coronal"), (1, "horizontal"), (2, "sagittal")):
    n_ = tissue.sum(axis=ax_)
    np.save(OUT / f"proj_{nm}.npy", np.where(n_ > 0, s0.sum(axis=ax_) / np.maximum(n_, 1), 0).astype(np.float32))
    np.save(OUT / f"proj_{nm}_tissue.npy", tissue.any(axis=ax_))
# the target (Cg1 + Cg2: the atlas's A24 (Cg) - A24b, A24b2, A24a2): how much of it the injection fills, and how much
# of the injection lies in it - each voxel's atlas label on the volume's grid, where tissue was rebuilt
cz, cy, cx = (o[i] + (np.arange(n) + 0.5) * v for i, n in enumerate(sig.shape))
labs = A._grid_labels(atlas, {0: cz, 1: cy, 2: cx})
def grp(acr):
    return {sid for sid, st in atlas.structures.items()
            if acr in [atlas.acronym(x) for x in atlas.path_of(sid)]}
GROUPS = {"Cg1 (A24b, A24b2)": grp("A24b (Cg1)") | grp("A24b2 (Cg1)"), "Cg2 (A24a2)": grp("A24a2 (Cg2)"),
          "A24b (Cg1)": grp("A24b (Cg1)"), "A24b2 (Cg1)": grp("A24b2 (Cg1)"), "A24a2 (Cg2)": grp("A24a2 (Cg2)"),
          "A24a (atlas: IL)": grp("A24a (IL)"), "A32 (PrL)": grp("A32 (PrL)"), "M2": grp("M2"),
          "A25 (DP)": grp("A25 (DP)")}
GROUPS["target: Cg1 + Cg2"] = GROUPS["Cg1 (A24b, A24b2)"] | GROUPS["Cg2 (A24a2)"]
ml_side = np.where((o[2] + (np.arange(sig.shape[2]) + 0.5) * v) > mid, "left", "right")
out["target"] = {}
for lvl in (1.0, 5.0):
    m = tissue & (sig > lvl)
    res = {}
    for g, ids in GROUPS.items():
        inr = np.isin(labs, np.fromiter(ids, np.int64)) & tissue
        for side in ("left", "right", "both"):
            sm = inr if side == "both" else inr & (ml_side == side)[None, None, :]
            tot = int(sm.sum())
            if tot == 0:
                continue
            res.setdefault(g, {})[side] = {"region_mm3": round(tot * (v / 1000) ** 3, 3),
                                          "filled_pct": round(100 * float((m & sm).sum()) / tot, 1),
                                          "share_of_injection_pct": round(100 * float((m & sm).sum()) / max(1, int(m.sum())), 1)}
    out["target"][str(lvl)] = res
    print(f"level >{lvl:g} x background:")
    for g, d in res.items():
        print(f"  {g:22s} " + "  ".join(f"{sd}: {x['filled_pct']:5.1f}% filled of {x['region_mm3']:.2f} mm3, "
                                         f"{x['share_of_injection_pct']:4.1f}% of injection" for sd, x in d.items()))
# the outlines for the figure's projections: the atlas's brain, the target, the core (>5) - each along each axis
brain = labs > 0
target = np.isin(labs, np.fromiter(GROUPS["target: Cg1 + Cg2"], np.int64))
core5 = tissue & (sig > 5.0)
for ax_, nm in ((0, "coronal"), (1, "horizontal"), (2, "sagittal")):
    np.save(OUT / f"proj_{nm}_brain.npy", brain.any(axis=ax_))
    np.save(OUT / f"proj_{nm}_target.npy", target.any(axis=ax_))
    np.save(OUT / f"proj_{nm}_core.npy", core5.any(axis=ax_))
out["origin_um"] = [float(a) for a in o]
out["shape"] = list(s0.shape)
json.dump(out, open(OUT / "extent3d.json", "w"), indent=1)
