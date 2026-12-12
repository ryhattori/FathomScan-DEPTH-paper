"""How thin can the overlap be? Seams of the same region scanned at 5 % and at the 10 % default.

    python overlap_seams.py

For every adjacent pair of each scan (385 nm, the nuclear stain):
  measured  - the pair's displacement from FathomScan's full-resolution
              pairwise correlation (stitchcheck.measure_pair), searched down
              to half the overlap the stage step implies, so a thin seam is
              not excluded by the search itself
  predicted - the displacement from calibrated stage geometry alone (the
              scan's TileConfiguration: stage position x calibrated scale and
              rotation)
  residual  - measured - predicted, in um: what registration has to fix
  score     - seamscore.pair_score at the stage-predicted placement:
              sharpness of the 50/50 blend over the sharpness of tile A alone
              in the overlap (1.0 = the seam costs no detail)
A pair counts as measurable when its correlation peak reaches MIN_PEAK.
"""
import glob
import json
import math
import re
import statistics as st
import sys
from pathlib import Path

import numpy as np
import tifffile

sys.path.insert(0, r"C:\Users\USER\FathomScan")
from fathomscan.seamscore import pair_score  # noqa: E402
from fathomscan.stitchcheck import MIN_PEAK, measure_pair  # noqa: E402

RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30\fathomscan_runs")
SCANS = {"5%": "ov5", "10% (default)": "bench_default"}
CH = "385"
UPP = 1.690                                    # um per pixel (binned), calibrated


def tile_config(folder):
    pos = {}
    for line in (folder / f"TileConfiguration_ch{CH}.txt").read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.]+), ([-\d.]+)\)", line.strip())
        if m:
            pos[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))
    return pos


def pct(v, q):
    v = sorted(v)
    return v[int(q * (len(v) - 1))] if v else float("nan")


out = {}
for label, tag in SCANS.items():
    hits = glob.glob(str(RUNS / tag / "scans" / "scan_*" / "area1" / "acquisition.json"))
    if not hits:
        print(f"{label}: no scan yet")
        continue
    folder = Path(hits[0]).parent
    acq = json.loads(Path(hits[0]).read_text())
    g = acq["grid"]
    pos = tile_config(folder)
    files = {(r["row"], r["col"]): folder / r["file"] for r in acq["records"] if r["channel"] == CH}
    cache = {}

    def img(rc):
        if rc not in cache:
            if len(cache) > 30:
                cache.clear()
            cache[rc] = tifffile.imread(str(files[rc])).astype(np.float32)
        return cache[rc]

    res = {"X": [], "Y": []}
    for (r, c) in sorted(files):
        for axis, nb in (("X", (r, c + 1)), ("Y", (r + 1, c))):
            if nb not in files or (r, c) not in pos or nb not in pos:
                continue
            a, b = img((r, c)), img(nb)
            h, w = a.shape
            px, py = pos[nb][0] - pos[(r, c)][0], pos[nb][1] - pos[(r, c)][1]
            frame = w if axis == "X" else h
            step = abs(px) if axis == "X" else abs(py)
            expected = max(0.0, 1.0 - step / frame)
            along, across, peak = measure_pair(a, b, axis, min_overlap=max(0.01, 0.5 * expected))
            # measure_pair: along/across in the pair's own axis frame
            mx, my = (along, across) if axis == "X" else (across, along)
            resid = math.hypot(mx - px, my - py) * UPP
            score = pair_score(a, b, int(round(px)), int(round(py)))
            res[axis].append({"a": [r, c], "b": list(nb), "overlap": expected, "peak": peak,
                              "resid_um": resid, "score": score})
    summ = {"fields": g["n_tiles"], "grid": f"{g['n_cols']} x {g['n_rows']}",
            "overlap_x": g["overlap_x"], "overlap_y": g["overlap_y"],
            "seconds": acq["summary"]["elapsed_s"]}
    for axis in ("X", "Y"):
        p = res[axis]
        ok = [q for q in p if q["peak"] >= MIN_PEAK]
        sc = [q["score"] for q in p if q["score"] is not None]
        summ[axis] = {"pairs": len(p), "measurable": len(ok),
                      "resid_med_um": st.median(q["resid_um"] for q in ok) if ok else None,
                      "resid_p90_um": pct([q["resid_um"] for q in ok], 0.9) if ok else None,
                      "within_2px": (sum(q["resid_um"] <= 2 * UPP for q in ok) / len(ok)) if ok else None,
                      "score_med": st.median(sc) if sc else None,
                      "score_p10": pct(sc, 0.1) if sc else None, "n_scored": len(sc)}
    out[label] = {"summary": summ, "pairs": res}
    s = summ
    print(f"== {label}: {s['grid']} = {s['fields']} fields, overlap {100 * s['overlap_x']:.1f}% x "
          f"{100 * s['overlap_y']:.1f}%, scan {s['seconds']:.0f} s")
    for axis in ("X", "Y"):
        a = s[axis]
        f = lambda v, fmt: "n/a" if v is None else format(v, fmt)  # noqa: E731
        print(f"   {axis}: {a['measurable']}/{a['pairs']} measurable; residual vs calibrated stage "
              f"median {f(a['resid_med_um'], '.2f')} um, p90 {f(a['resid_p90_um'], '.2f')} um, "
              f"within 2 px {f(a['within_2px'] and 100 * a['within_2px'], '.0f')}%; seam score "
              f"median {f(a['score_med'], '.3f')}, p10 {f(a['score_p10'], '.3f')} (n {a['n_scored']})")
Path(__file__).with_suffix(".json").write_text(json.dumps(out, indent=1))
