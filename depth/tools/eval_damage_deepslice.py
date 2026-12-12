"""DeepSlice on the damage benchmark's images (written by tools/eval_damage_gt.py --dump), scored like our models.
Runs in DeepSlice's own environment (needs only numpy / pandas there). DeepSlice gives one anchoring per image, so
every piece of a damaged image is scored with that one placement (as FathomScan would get it); mirrored pieces after
reflecting ML, as for our models.

    <deepslice-env>/python tools/eval_damage_deepslice.py --dump .../damage_dump --out .../damage_deepslice.csv
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def qn_to_ccf(q):
    return 25.0 * np.stack([528.0 - q[:, 1], 320.0 - q[:, 2], 456.0 - q[:, 0]], -1)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ensemble", action="store_true", help="DeepSlice's ensemble (FathomScan uses it)")
    a = ap.parse_args()
    from DeepSlice import DSModel
    model = DSModel("mouse")
    rows = []
    for d in sorted(p for p in Path(a.dump).iterdir() if p.is_dir()):
        model.predict(str(d), ensemble=a.ensemble, section_numbers=False)
        pr = model.predictions
        for _, r in pr.iterrows():
            stem = Path(r["Filenames"]).stem
            z = np.load(d / f"{stem}.npz")
            W, H = z["wh"]
            o = np.array([r["ox"], r["oy"], r["oz"]], float)
            u = np.array([r["ux"], r["uy"], r["uz"]], float)
            v = np.array([r["vx"], r["vy"], r["vz"]], float)
            xy = np.column_stack([z["vx"] + 0.5, z["vy"] + 0.5])
            q = o + np.outer(xy[:, 0] / W, u) + np.outer(xy[:, 1] / H, v)
            mir = z["mir"].astype(bool)
            q[mir, 0] = 456.0 - q[mir, 0]
            err = np.linalg.norm(qn_to_ccf(q) - z["truth"], axis=1)
            series, image = stem.split("__", 1)
            rows.append({"series": series, "image": image, "type": d.name, "model": "DeepSlice",
                         "med_um": float(np.median(err))})
        print(d.name, "done", len(pr), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(a.out, index=False)
    g = df.groupby("type").med_um
    print(pd.DataFrame({"median": g.median(), "mean": g.mean(), "p90": g.quantile(0.9)}).round(0).to_string())


if __name__ == "__main__":
    main()
