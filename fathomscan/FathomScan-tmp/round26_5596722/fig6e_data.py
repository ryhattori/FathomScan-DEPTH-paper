"""Fig. 6e data, 12 Nov brain (AAV-tdTomato into ACC): tdTomato signal per area and hemisphere, and along AP in the
injected areas. Signal = red (each slide's glass off) over its section's unlabelled tissue (the area-weighted median
red of the section's regions) - 1: 0 is background, 1 twice it. DAPI finds the tissue and places the sections; red
is not divided by it (sections' DAPI varied 4-fold, their background red 1.6-fold, the two not together - r -0.2 to
-0.5 within slides). Each area's value: the area-weighted median over its sections (one bright speck in one
section - slide 3, section 55, V1M - carries none). Writes fig6e.json."""
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, "C:/Users/USER/FathomScan")
from fathomscan import atlas as A  # noqa: E402

OUT = Path("C:/FathomScan-tmp/round26_5596722")
atlas = A.Atlas.load("kim_ccfbulb_mouse_25um")
glass = {int(k): v for k, v in json.load(open(OUT / "signal.json"))["glass"].items()}
rows = [r for r in csv.DictReader(open(OUT / "measure/regions.csv", encoding="utf-8")) if r["385_mean"] and r["568_mean"]
        and float(r["area_mm2"]) > 0]


def wmed(v, w):
    v, w = np.asarray(v, float), np.asarray(w, float)
    o = np.argsort(v)
    c = np.cumsum(w[o])
    return float(v[o][np.searchsorted(c, c[-1] / 2)])


for r in rows:
    k = int(r["slide"])
    r["a"] = float(r["area_mm2"])
    r["red"] = float(r["568_mean"]) - glass[k]["568"]
    r["dapi"] = float(r["385_mean"]) - glass[k]["385"]
sec_red = {}
for key in {(int(r["slide"]), int(r["section"])) for r in rows}:
    rr = [r for r in rows if (int(r["slide"]), int(r["section"])) == key]
    sec_red[key] = wmed([r["red"] for r in rr], [r["a"] for r in rr])
base = sec_red
for r in rows:
    r["s"] = r["red"] / sec_red[(int(r["slide"]), int(r["section"]))] - 1.0
print("sections' unlabelled red (median of each section's tissue):", round(min(sec_red.values())), "-", round(max(sec_red.values())))

CTX = ("Isocortex", "HPF", "OLF", "CTXsp")


def area_of(rid, name):
    path = [atlas.acronym(x) for x in atlas.path_of(rid)]
    major = next((m for m in ("Isocortex", "OLF", "HPF", "CTXsp", "STR", "PAL", "TH", "HY", "MB", "P", "MY", "CB")
                  if m in path), "other")
    acr, nm = atlas.acronym(rid), name
    if major in CTX:
        acr = re.sub(r"-(1|2/3|2|3|4|5|6a|6b|6)$", "", acr)
        nm = re.sub(r",? ?layer .*$", "", re.sub(r"-(1|2/3|2|3|4|5|6a|6b|6)$", "", nm))
    return acr, nm, major


acc = defaultdict(lambda: np.zeros(2))      # (area, side, section) -> area, signal x area
info = {}
for r in rows:
    ar, nm, mj = area_of(int(r["region_id"]), r["region"])
    acc[(ar, r["hemisphere"], (int(r["slide"]), int(r["section"])))] += np.array([r["a"], r["s"] * r["a"]])
    info[ar] = (nm, mj)
per = defaultdict(list)                      # (area, side) -> [(section's signal, its area)]
for (ar, h, _sec), v in acc.items():
    per[(ar, h)].append((v[1] / v[0], v[0]))
areas = defaultdict(dict)
for (ar, h), lst in per.items():             # the median over the area's sections: one bright speck carries none
    areas[ar][h] = {"mm2": round(float(sum(w for _s, w in lst)), 3), "sections": len(lst),
                    "signal": round(wmed([s_ for s_, _w in lst], [w for _s, w in lst]), 3)}
ranked = sorted((a for a in areas if min(d["mm2"] for d in areas[a].values()) >= 0.4 and len(areas[a]) == 2),
                key=lambda a: -max(d["signal"] for d in areas[a].values()))
print("top areas (left / right):")
for a in ranked[:22]:
    print(f"  {a:24s} {info[a][1]:9s} L {areas[a]['left']['signal']:+6.2f}  R {areas[a]['right']['signal']:+6.2f}"
          f"   {info[a][0]}")

# along AP: the injected areas' signal per section (both sides), and where it is above 1 (twice background)
INJ = [a for a in ranked[:12] if info[a][1] == "Isocortex" and re.match(r"A2[45]", a)]
prof = defaultdict(lambda: np.zeros(2))
for r in rows:
    ar = area_of(int(r["region_id"]), r["region"])[0]
    if ar in INJ:
        prof[(float(r["section_ap_um"]), r["hemisphere"])] += np.array([r["a"], r["s"] * r["a"]])
ap = sorted({k[0] for k in prof})
profile = [{"ap_um": a, **{h: round(float(prof[(a, h)][1] / prof[(a, h)][0]), 3)
                           for h in ("left", "right") if prof[(a, h)][0] > 0.02}} for a in ap]
above = [p["ap_um"] for p in profile if max(p.get("left", 0), p.get("right", 0)) > 1.0]
print("injected areas:", INJ, "| signal > 1 from AP", min(above) if above else None, "to", max(above) if above else None,
      "| peak", max(profile, key=lambda p: max(p.get("left", 0), p.get("right", 0))))
json.dump({"method": __doc__, "base": {f"{k[0]}/{k[1]}": v for k, v in base.items()}, "areas": {a: {**areas[a], "name": info[a][0], "major": info[a][1]}
                                                     for a in ranked}, "ranked": ranked, "injected": INJ,
           "profile": profile}, open(OUT / "fig6e.json", "w"), indent=1)
