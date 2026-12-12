"""Item 17: each join's verdict from joins.csv's boxes (no rerun): where the stray's pixels lie in the truth
(a true section / the lab's unsure truth / glass), and whether it went to the true section it belongs to.
    python analysis/item17_verdicts.py dump_dir out_dir"""
import ast
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from item11_grouping import RT, SLIDES, PX_UM, to_truth_grid, as_16bit  # noqa: E402


def where(img16, bx, um, truth, ign):
    pm, _ = RT.targets(img16.astype(np.float32), [bx], um)
    m = to_truth_grid(pm, um, truth.shape) == 0
    n = max(int(m.sum()), 1)
    sec = m & ~ign & (truth >= 0)
    ids, c = np.unique(truth[sec], return_counts=True)
    return dict(px=int(m.sum()), on_truth=round(sec.sum() / n, 3), on_unsure=round((m & ign).sum() / n, 3),
                on_glass=round((m & ~ign & (truth < 0)).sum() / n, 3),
                truth=int(ids[c.argmax()]) if len(ids) else -1)


def main(dump, out):
    dump, out = Path(dump), Path(out)
    meta = json.loads((SLIDES / "slides.json").read_text())["truth"]
    j = pd.read_csv(out / "joins.csv")
    rows = []
    for _, r in j.iterrows():
        sub = "real" if r.set.startswith("real") else r.set
        z = np.load(dump / sub / f"{r.slide}.npz")
        truth, ign = z["section"].astype(np.int64), z["ignore"]
        if sub == "real":
            img16, um = tifffile.imread(SLIDES / meta[r.slide]["files"]["385"]), meta[r.slide]["um_per_px"]
        else:
            img16, um = as_16bit(z["raw"] if "raw" in z.files else z["image"]), PX_UM
        s = where(img16, ast.literal_eval(r.stray_boxes), um, truth, ign)
        t = where(img16, ast.literal_eval(r.target_boxes), um, truth, ign)
        if s["on_truth"] >= 0.5:
            v = "right" if s["truth"] == t["truth"] else "wrong"
        elif s["on_unsure"] >= 0.5:
            v = "unsure truth"
        else:
            v = "not a section (glass in the truth)"
        rows.append({**{k: r[k] for k in ("set", "series", "slide", "round", "stray_slide_number", "stray_number",
                                            "stray_area_mm2", "target_slide_number", "target_number",
                                            "target_area_mm2", "slide_median_area_mm2", "union_share")
                        if k in r},
                     "stray_on_truth": s["on_truth"], "stray_on_unsure": s["on_unsure"], "stray_on_glass": s["on_glass"],
                     "stray_truth_section": s["truth"], "target_truth_section": t["truth"], "verdict": v})
    d = pd.DataFrame(rows)
    d.to_csv(out / "joins_list.csv", index=False)
    print(d.drop(columns=["series"]).to_string())
    print(d.groupby(["set", "verdict"]).size())


if __name__ == "__main__":
    main(*sys.argv[1:3])
