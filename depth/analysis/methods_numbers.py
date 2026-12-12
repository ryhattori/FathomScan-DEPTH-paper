"""Numbers for the Methods: the data DEPTH 0.3.0's network was trained on, counted the way training read it
(tools/train_stage_a.py: Pool over the shards, the Allen sections cleaned with the run's --clean-allen), by Allen
product (ISH / connectivity) and split, the specimens per split, and the checkpoints the shipped weights average.

    python analysis/methods_numbers.py --run .../runs/curve_d3t_rim --out .../methods_numbers.json
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from secreg import samples as SM  # noqa: E402
from secreg.allen import PRODUCTS  # noqa: E402

PRODUCT_NAME = {v: k for k, v in PRODUCTS.items()}


def count_pool(paths, clean_atlas, max_outside):
    d = SM.load_shards(paths)
    meta = d["meta"]
    keep = np.ones(len(meta), bool)
    if clean_atlas is not None:
        from secreg.allen_clean import clean
        keep, _, _ = clean(SM.canonical_face_up(d["coords"]), d["tissue"], clean_atlas, max_outside=max_outside)
    prod = Counter(PRODUCT_NAME.get(m.get("product"), str(m.get("product"))) for m in meta)
    prod_kept = Counter(PRODUCT_NAME.get(m.get("product"), str(m.get("product"))) for m, k in zip(meta, keep) if k)
    spec = {m.get("specimen_id") for m, k in zip(meta, keep) if k}
    spec_all = {m.get("specimen_id") for m in meta}
    return {"sections": len(meta), "kept": int(np.sum(keep)), "by_product": dict(prod),
            "kept_by_product": dict(prod_kept), "specimens": len(spec_all), "specimens_kept": len(spec)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    run = Path(a.run)
    args = json.loads((run / "args.json").read_text())
    from secreg.synth import Atlas
    catlas = Atlas(args["atlas"], device="cuda")
    allen = Path(args["allen"])
    res = {"run": str(run), "args": args}
    for split in ("train", "val", "test", "series"):
        paths = sorted(allen.glob(f"allen_{split}_*.npz"))
        if split == "train":
            paths = paths[:args["max_allen_shards"]]
        if paths:
            res[f"allen_{split}"] = count_pool(paths, catlas if split in ("train", "val") else None, args["clean_allen"])
            print(split, res[f"allen_{split}"], flush=True)
    synth = [p for s in args["synth"] for p in sorted(Path(s).glob("train_*.npz"))[:args["max_synth_shards"]]]
    def n_meta(ps):
        return int(sum(len(json.loads(Path(str(p)[:-4] + ".json").read_text())) for p in ps))
    res["synth_train"] = n_meta(synth)
    res["synth_val"] = n_meta(sorted(Path(args["synth"][-1]).glob("val_*.npz")))
    swa = torch.load(run / "swa.pt", map_location="cpu", weights_only=False)
    res["swa_steps"] = swa.get("step")
    res["swa_from"] = [Path(p).name for p in swa.get("averaged", [])]
    print({k: v for k, v in res.items() if k != "args"}, flush=True)
    Path(a.out).write_text(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
