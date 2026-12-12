"""DeepSlice 1.2.8 on DeepSlice's ground truth, in DeepSlice's own environment (TF / Keras, CPU), every brain in its
own folder with FathomScan-style names (..._sNNN.png), two ways:
  single     predict(folder, ensemble=False, section_numbers=True): one network pass per image, no series step
  ensemble   predict(folder, ensemble=True, section_numbers=True), propagate_angles(), enforce_index_order(): the
             published ensemble with the series step (as FathomScan called DeepSlice before DEPTH)
  single_ai, ensemble_ai   predict(...) and propagate_angles() only: the settings of DeepSlice's published runs AI and
             MENS-AI (angle integration, no cutting-index step), to compare 1.2.8 with those runs (--ways)
Writes deepslice_<way>.json: {series/image: {filename, width, height, anchoring}}. Needs only the standard library,
numpy and pandas besides DeepSlice (the GT index is rebuilt here, not imported from secreg).

    <deepslice-env>/python analysis/gt_deepslice.py --gt .../deepslice_gt --work .../work/gt_deepslice --out .../out/gt
"""
from __future__ import annotations

import argparse
import json
import re
import shutil
import time
from pathlib import Path

import pandas as pd

SERIES = {"Calb1": "ISH", "CamKII": "CAMKII", "GLT1a": "GLTa", "Myelin": "Myelin", "PcP2": "PCP2", "Pitx3": "PITX3",
          "bAmyloid": "DAB"}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gt", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ways", nargs="+", default=["single", "ensemble"],
                    choices=["single", "ensemble", "single_ai", "ensemble_ai"])
    a = ap.parse_args()
    from DeepSlice import DSModel
    import DeepSlice
    gt, work, out = Path(a.gt), Path(a.work), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ops = gt / "Human_Operator_Alignments" / "Operator_Alignments"
    half = {}
    for f in (gt / "DeepSlice_Alignments" / "DeepSlice_Alignments" / "AI").glob("*-half_brain_*.csv"):
        series, h = f.stem.split("-")
        for fn in pd.read_csv(f)["Filenames"]:
            half[(series, Path(str(fn)).stem)] = h
    shutil.rmtree(work, ignore_errors=True)
    names = {}
    for series, op in SERIES.items():
        both = set.intersection(*[{Path(str(x)).stem for x in pd.read_csv(ops / e / f"{op}.csv")["Filenames"]}
                                  for e in ("Expert_1", "Expert_2")])
        for p in sorted(q for q in (gt / series).rglob("*") if q.suffix.lower() in (".png", ".jpg", ".jpeg")):
            if p.stem not in both:
                continue
            if series == "Calb1":
                num, brain = int(p.stem[:4]), series
                nm = f"{p.stem}_s{num:04d}{p.suffix}"
            else:
                m = re.search(r"_s(\d+)", p.stem)
                h = half.get((series, p.stem))
                brain, nm = series + "_" + p.stem[:m.start()] + ("_" + h if h else ""), p.name
            d = work / brain
            d.mkdir(parents=True, exist_ok=True)
            shutil.copy(p, d / nm)
            names[(brain, Path(nm).stem)] = f"{series}/{p.stem}"
    model = DSModel("mouse")
    ways = [w for w in a.ways if not (out / f"deepslice_{w}.json").exists()]
    steps = {"single": (), "ensemble": ("propagate_angles", "enforce_index_order"), "single_ai": ("propagate_angles",),
             "ensemble_ai": ("propagate_angles",)}
    for way in ways:
        res, t0, failed = {}, time.time(), {}
        for d in sorted(p for p in work.iterdir() if p.is_dir()):
            model.predict(str(d), ensemble=way.startswith("ensemble"), section_numbers=True)
            if steps[way]:                         # DeepSlice's own steps; one that fails on a brain is recorded
                for step in steps[way]:
                    try:
                        getattr(model, step)()
                    except Exception as exc:       # noqa: BLE001
                        failed.setdefault(d.name, []).append(f"{step}: {type(exc).__name__}: {exc}")
                        print(d.name, step, "failed:", exc, flush=True)
            for _, r in model.predictions.iterrows():
                key = names[(d.name, Path(str(r["Filenames"])).stem)]
                if "width" in r and "height" in r:
                    wh = float(r["width"]), float(r["height"])
                else:
                    from PIL import Image
                    with Image.open(d / Path(str(r["Filenames"])).name) as im:
                        wh = float(im.width), float(im.height)
                res[key] = {"filename": Path(str(r["Filenames"])).name, "width": wh[0], "height": wh[1],
                            "anchoring": [float(r[c]) for c in ("ox", "oy", "oz", "ux", "uy", "uz", "vx", "vy", "vz")]}
        meta = {"aligner": f"DeepSlice {getattr(DeepSlice, '__version__', '1.2.8')}", "way": way,
                "seconds_per_section": (time.time() - t0) / max(1, len(res)), "failed_steps": failed}
        (out / f"deepslice_{way}.json").write_text(json.dumps({"meta": meta, "slices": res}, indent=0))
        print(way, len(res), f"{meta['seconds_per_section']:.2f} s/section", flush=True)


if __name__ == "__main__":
    main()
