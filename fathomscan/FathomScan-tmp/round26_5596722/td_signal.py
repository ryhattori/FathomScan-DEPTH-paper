"""Fig. 6e (12 Nov brain, AAV-tdTomato in ACC): per area and hemisphere, tdTomato signal = red/DAPI (each slide's
glass taken off both) over its slide's unlabelled tissue (the area-weighted median of red/DAPI over all its regions),
minus 1 - 0 is background, 1 is twice it. Cortical layers merged into their areas."""
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, "C:/Users/USER/FathomScan")
from PySide6.QtGui import QGuiApplication  # noqa: E402
app = QGuiApplication([])
from scipy import ndimage  # noqa: E402
from fathomscan import atlas as A  # noqa: E402

R = Path("C:/FathomScan-tmp/replay_nov12_5596722")
OUT = Path("C:/FathomScan-tmp/round26_5596722")
atlas = A.Atlas.load("kim_ccfbulb_mouse_25um")

glass = {}
for k, slot in enumerate(sorted(p for p in R.iterdir() if (p / "atlas_registration.json").exists()), 1):
    sl = A.Slide.from_folder(slot)
    H, W = sl.shape
    ref = sl.crop_mean("385", 0, H, 0, W, 1, 16)
    t = A.tissue_mask(ref, 16 * sl.um_per_px)
    far = ~ndimage.binary_dilation(t, iterations=20) if t is not None else ref < np.percentile(ref, 20)
    glass[k] = {ch: float(np.median(sl.crop_mean(ch, 0, H, 0, W, 1, 16)[far])) for ch in ("385", "568")}
    print("slide", k, {c: round(v) for c, v in glass[k].items()}, flush=True)

rows = [r for r in csv.DictReader(open(OUT / "measure/regions.csv", encoding="utf-8")) if r["385_mean"] and r["568_mean"]]
for r in rows:
    g = glass[int(r["slide"])]
    d = float(r["385_mean"]) - g["385"]
    r["ratio"] = (float(r["568_mean"]) - g["568"]) / d if d > 50 else np.nan
    r["a"] = float(r["area_mm2"])
base = {}
for k in glass:
    v = np.array([(r["ratio"], r["a"]) for r in rows if int(r["slide"]) == k and np.isfinite(r["ratio"]) and r["a"] > 0.005])
    o = np.argsort(v[:, 0])
    c = np.cumsum(v[o, 1])
    base[k] = float(v[o, 0][np.searchsorted(c, c[-1] / 2)])
print("each slide's unlabelled red/DAPI:", {k: round(v, 3) for k, v in base.items()})


def area_of(rid):
    """A cortical leaf's area (its layer taken off), else the leaf; and its major division."""
    acr = atlas.acronym(rid)
    path = [atlas.acronym(x) for x in atlas.path_of(rid)]
    major = next((m for m in ("Isocortex", "OLF", "HPF", "CTXsp", "STR", "PAL", "TH", "HY", "MB", "P", "MY", "CB")
                  if m in path), "other")
    if major in ("Isocortex", "HPF", "OLF", "CTXsp"):
        acr = re.sub(r"-(1|2/3|2|3|4|5|6a|6b|6)$", "", acr)
    return acr, major


acc = defaultdict(lambda: np.zeros(3))      # (area, side) -> area mm2, sum signal*a, sections
names, majors = {}, {}
for r in rows:
    if not np.isfinite(r["ratio"]) or r["a"] <= 0:
        continue
    ar, mj = area_of(int(r["region_id"]))
    s = r["ratio"] / base[int(r["slide"])] - 1.0
    acc[(ar, r["hemisphere"])] += np.array([r["a"], s * r["a"], 0])
    names[ar] = re.sub(r"-(1|2/3|2|3|4|5|6a|6b|6)$", "", r["region"]) if mj in ("Isocortex", "HPF", "OLF", "CTXsp") else r["region"]
    majors[ar] = mj
out = [{"area": a, "name": names[a], "major": majors[a], "hemisphere": h, "area_mm2": round(v[0], 3),
        "signal": round(v[1] / v[0], 3)} for (a, h), v in acc.items() if v[0] >= 0.3]
out.sort(key=lambda o: -o["signal"])
print(f"{len(out)} area x hemisphere rows (>= 0.3 mm2 measured); top 30:")
for o in out[:30]:
    print(f"  {o['area']:28s} {o['hemisphere']:5s} {o['major']:9s} {o['area_mm2']:6.2f} mm2  signal {o['signal']:+.2f}")
json.dump({"glass": glass, "base": base, "areas": out}, open(OUT / "signal.json", "w"), indent=1)
