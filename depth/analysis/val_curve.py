"""Item 08: validation error against training step for the run behind DEPTH 0.3.0's network (runs/curve_d3t_rim), from
its training log (log.jsonl: an evaluation every 5,000 steps on the synthetic validation set and the Allen validation
split - never the test set). Marks the checkpoints the shipped weights average.

    python analysis/val_curve.py --log .../runs/curve_d3t_rim/log.jsonl --swa 20000 30000 40000 50000 60000 --out .../08
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--log", required=True)
    ap.add_argument("--swa", type=int, nargs="+", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = []
    for line in Path(a.log).read_text().splitlines():
        d = json.loads(line)
        if "synth_val" not in d:
            continue
        r = {"step": d["step"], "in_average": d["step"] in a.swa}
        for vs in ("synth_val", "allen_val"):
            for k, v in d[vs].items():
                r[f"{vs}_{k}"] = v
        rows.append(r)
    df = pd.DataFrame(rows).drop_duplicates("step", keep="last").sort_values("step")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / "validation_curve.csv", index=False, float_format="%.2f")
    print(df[["step", "in_average", "synth_val_plane_med", "allen_val_plane_med", "synth_val_dense_med",
              "allen_val_dense_med"]].round(1).to_string(index=False))


if __name__ == "__main__":
    main()
