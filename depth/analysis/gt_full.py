"""The full pipeline (DEPTH as FathomScan runs it, analysis/fs_pipeline.py) on DeepSlice's ground truth.

FathomScan knows its pixel size; these images do not carry one (and were resized to 1024 px wide whatever the
section's size: within a brain it varies by up to a third). Each image's slide is given the pixel size DEPTH alone
estimated for it label-free (analysis/gt_depth.py, series step), in atlas micrometres per pixel - so nothing of the
reference is used. The brightfield images are inverted (FathomScan is
a fluorescence scanner: tissue brighter than the glass); the tissue mask is the scoring mask (tools/gt_check.py) at
every pixel. Every brain is one series, its images in section-number order ("order", FathomScan's default). All
steps run, at FathomScan's defaults. Writes fs_full.pkl.

    python analysis/gt_full.py --gt .../deepslice_gt --depth .../out/gt/depth_rules.json --work .../work/gt_full \
        --out .../out/gt
"""
from __future__ import annotations

import argparse
import json
import logging
import pickle
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

import common as C
import fs_pipeline as FS


def tissue_full(img: np.ndarray) -> np.ndarray:
    """tools/gt_check.tissue_points' mask at every pixel."""
    from scipy import ndimage as ndi
    from skimage.filters import threshold_otsu
    g = ndi.gaussian_filter(img.astype(float), 2)
    m = g < threshold_otsu(g)
    m = ndi.binary_fill_holes(ndi.binary_opening(m, iterations=2))
    if m.mean() < 0.05:
        m[:] = True
    return m


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gt", required=True)
    ap.add_argument("--depth", required=True, help="gt_depth.py's depth_rules.json (the pixel sizes)")
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant", default="full", choices=["full"])
    ap.add_argument("--brains", nargs="*", default=None)
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(message)s")
    dep = json.loads(Path(a.depth).read_text())["slices"]
    secs = C.gt_sections(a.gt)
    by_brain = defaultdict(list)
    for s in secs:
        by_brain[s["brain"]].append(s)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res, t0 = {}, time.time()
    for brain, ss in sorted(by_brain.items()):
        if a.brains and brain not in a.brains:
            continue
        px = {}
        for s in ss:
            e = dep[f"{s['series']}/{s['image']}"]
            px[s["image"]] = C.anchoring_px_um(e["anchoring"], e["width"], e["height"])
        items = []
        for s in sorted(ss, key=lambda s: s["number"]):
            g = C.load_grey(s["path"])
            items.append({"key": f"{s['series']}/{s['image']}", "number": s["number"],
                          "img": 255.0 - g.astype(np.float32), "tissue": tissue_full(g), "um_per_px": px[s["image"]]})
        recs = FS.run_series(items, Path(a.work) / "full" / brain.replace(":", "_"), "order")
        for s, it, r in zip(sorted(ss, key=lambda s: s["number"]), items, recs):
            xy = C.tissue_points(C.load_grey(s["path"]))
            pred = FS.pred_at(r, xy)
            keep = {k: v for k, v in r.items() if k not in ("rows", "cols", "ccf")}
            res[r["key"]] = {**keep, "um_per_px": it["um_per_px"], "xy": xy.astype(np.float32), "pred": pred.astype(np.float32),
                             "coverage": float(np.isfinite(pred[:, 0]).mean())}
        print(brain, len(ss), "sections", f"{time.time() - t0:.0f} s", flush=True)
    with open(out / "fs_full.pkl", "wb") as f:
        pickle.dump({"meta": {"variant": "full", "px": "depth", "seconds": time.time() - t0}, "sections": res}, f)
    print("done", len(res), flush=True)


if __name__ == "__main__":
    main()
