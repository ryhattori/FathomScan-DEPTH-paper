"""ED 4c: DeepSlice outlines of the ten good examples from DeepSlice run 1 (predict(ensemble=True) +
propagate_angles(), deepslice_ensemble_ai.json; 11 Dec 2026). Same drawing as
item27_tables.py (worst_sections.outline), same npz format, written to a new folder."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

sys.path.insert(0, r"E:\section_registration_model\paper\code\paper")
import common as C  # noqa: E402
from worst_sections import outline, thick  # noqa: E402

R = Path(r"E:\section_registration_model")
Z = Path(r"Z:\People\Ryoma\DEPTH-paper-data")
out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
gt = R / "data" / "deepslice_gt"
secs = {f"{s['series']}/{s['image']}": s for s in C.gt_sections(gt)}
ann = np.load(R / "data" / "atlas" / "annotation_25.npy")
ds_all = json.loads((R / "paper/out/gt050/deepslice_ensemble_ai.json").read_text())
print("deepslice meta", ds_all.get("meta"))
ds = ds_all["slices"]
old_dir = Z / "27_testset_on_main"
v = pd.read_csv(Z / "02_fig4d_errors" / "deepslice_versions" / "per_section_errors.csv").set_index(
    ["series_id", "section_id"])
good = pd.read_csv(Z / "13_depth_0_5_0" / "item12" / "good_examples.csv")
rows = []
for _, r in good.iterrows():
    key = f"{r.series_id}/{r.section_id}"
    s, e = secs[key], ds[key]
    g = C.load_grey(s["path"])
    h, w = g.shape
    tag = f"good{int(r['rank']):02d}_{r.selection}_{r.series_id}_{r.section_id}"
    bd, brain = outline(ann, e["anchoring"], w, h)
    be, _ = outline(ann, s["ref"], w, h)
    np.savez_compressed(out / f"{tag}_deepslice_outlines.npz", deepslice_boundary=bd, deepslice_brain=brain,
                        experts_boundary=be)
    rgb = np.dstack([g] * 3).astype(np.uint8)
    rgb[thick(bd)] = (40, 90, 255)
    rgb[thick(be)] = (30, 200, 30)
    Image.fromarray(rgb).save(out / f"{tag}_deepslice_overlay.png")
    xy = C.tissue_points(g)
    chk = C.section_error(C.anchoring_ccf(e["anchoring"], e["width"], e["height"], xy * [e["width"] / w, e["height"] / h]),
                          C.anchoring_ccf(s["ref"], w, h, xy))
    o = np.load(old_dir / f"{tag}_deepslice_outlines.npz")
    x = v.loc[(r.series_id, r.section_id)]
    rows.append({"rank": int(r["rank"]), "series_id": r.series_id, "section_id": r.section_id,
                 "err_ds_ensemble_ai": round(float(x.err_ds_ensemble_ai), 1),
                 "err_deepslice_ensemble": round(float(x.err_deepslice_ensemble), 1),
                 "recomputed": round(chk, 1),
                 "boundary_px_changed_vs_item27": int((o["deepslice_boundary"] != bd).sum()),
                 "experts_identical": bool((o["experts_boundary"] == be).all())})
t = pd.DataFrame(rows)
t.to_csv(out / "good_examples_deepslice_run1.csv", index=False)
print(t.to_string())
