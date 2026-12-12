"""DEPTH alone on DeepSlice's ground truth: the depth_registration package as released (its v0.3.0 code and network,
int8 ONNX on the CPU), every brain of the 7 series in its own folder with FathomScan-style names (..._sNNN.png), the
pixel size estimated label-free (DEPTH's 3 passes), the series step as FathomScan asks for it ("rules") and, besides,
each section on its own ("none"). Writes one JSON of DEPTH's output per mode: {series/image: slice}.

    python analysis/gt_depth.py --gt .../data/deepslice_gt --work .../paper/work/gt_depth --out .../paper/out/gt_depth
"""
from __future__ import annotations

import argparse
import json
import shutil
import time
from pathlib import Path

import common as C


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gt", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--modes", nargs="+", default=["rules", "none"])
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    import depth_registration as D
    work, out = Path(a.work), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    secs = C.gt_sections(a.gt)
    names = {}
    shutil.rmtree(work, ignore_errors=True)
    for s in secs:                                         # one folder per brain (the half-brains apart)
        d = work / s["brain"].replace(":", "_")
        d.mkdir(parents=True, exist_ok=True)
        nm = f"{s['image']}_s{s['number']:04d}{s['path'].suffix}" if s["series"] == "Calb1" else s["path"].name
        shutil.copy(s["path"], d / nm)
        names[(d.name, nm)] = f"{s['series']}/{s['image']}"
    for mode in a.modes:
        res, t0 = {}, time.time()
        for d in sorted(p for p in work.iterdir() if p.is_dir()):
            r = D.place_folder(d, None, mode, a.threads)
            for sl in r["slices"]:
                res[names[(d.name, sl["filename"])]] = sl
        meta = {"depth": r["depth"], "aligner": r["aligner"], "mode": mode,
                "seconds_per_section": (time.time() - t0) / max(1, len(res)), "threads": a.threads}
        (out / f"depth_{mode}.json").write_text(json.dumps({"meta": meta, "slices": res}, indent=0))
        print(mode, len(res), "sections", f"{meta['seconds_per_section']:.2f} s/section", flush=True)


if __name__ == "__main__":
    main()
