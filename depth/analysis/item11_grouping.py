"""DEPTH-paper-data item 11: grouping a slide's pieces into sections - the slide model against FathomScan's rules, on
the slides tools/paper_slide_dump.py wrote (real tuning + held-out, Allen test_v3, synth v8c).

Methods, scored alike (slide_model.score, copied below: exact = one found section holds >= 80 % of the true one and
is >= 80 % it; false / missed joins at 20 %; the real slides' unsure truth unscored):
  model_pixels      the slide model's own section map (DEPTH slides.section_map's grouping, 25 um/px)
  fathomscan_model  FathomScan's found pieces (find_sections on its overview, as the atlas window finds them),
                    grouped by DEPTH's slide model (group_pieces, GROUP_BY_MODEL) - the pipeline as it runs
  fathomscan_rules  the same found pieces grouped by FathomScan's rules (GROUP_BY_MODEL off)
FathomScan's sections are taken back to pixels as the grouping truth was (real_slide_targets.targets: each piece of
tissue to the box holding it), on the slide's own grid, then to the 25-um truth grid. The real slides are their
10.1-um DAPI overviews (slides_for_model); the others exist only at 25 um/px (written as 16-bit images).

    python analysis/item11_grouping.py dump_dir out_dir
(env: FathomScan and DEPTH on the path, DEPTH's models installed; no torch.)
"""
import os
import json
import sys
import tempfile
import time
import types
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage as ndi

sys.modules.setdefault("secreg", types.ModuleType("secreg"))
sys.modules.setdefault("secreg.slides", types.ModuleType("secreg.slides"))      # targets() needs neither
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import real_slide_targets as RT  # noqa: E402

from fathomscan import atlas as A  # noqa: E402

SLIDES = Path(os.environ.get("DEPTH_SLIDES", "slides_for_model"))
PX_UM = 25.0
SHARE = 0.2


def score_detail(pred_map, true_map, share=SHARE):
    """slide_model.score (the same counts) and each true section's outcome: missed (< 50 % of it found), exact,
    split (>= share of it in each of two found sections), joined (its found section holds >= share of another true
    section too), else partial."""
    t_ids = np.unique(true_map[true_map >= 0])
    p_ids = np.unique(pred_map[pred_map >= 0])
    both = (true_map >= 0) & (pred_map >= 0)
    if len(t_ids) == 0:
        return {"true": 0, "found": len(p_ids), "exact": 0, "false_joins": 0, "missed_joins": 0, "missed": 0}, {}
    nt, npd = int(true_map.max()) + 1, int(max(pred_map.max(), 0)) + 1
    cm = np.zeros((nt, npd), np.int64)
    np.add.at(cm, (true_map[both], pred_map[both]), 1)
    t_size = np.bincount(true_map[true_map >= 0], minlength=nt)
    p_size = np.bincount(pred_map[pred_map >= 0], minlength=npd)
    ft = cm / np.maximum(t_size[:, None], 1)
    fp = cm / np.maximum(p_size[None], 1)
    ex = ((ft >= 0.8) & (fp >= 0.8)).any(1)
    s = {"true": len(t_ids), "found": len(p_ids), "exact": int(ex[t_ids].sum()),
         "false_joins": int(sum(max(0, int((ft[:, j] >= share).sum()) - 1) for j in p_ids)),
         "missed_joins": int(sum(max(0, int((ft[i] >= share).sum()) - 1) for i in t_ids)),
         "missed": int((ft[t_ids].sum(1) < 0.5).sum())}
    out = {}
    for i in t_ids:
        held = np.nonzero(ft[i] >= share)[0]
        if ft[i].sum() < 0.5:
            out[int(i)] = "missed"
        elif ex[i]:
            out[int(i)] = "exact"
        elif len(held) >= 2:
            out[int(i)] = "split"
        elif any((ft[:, j] >= share).sum() >= 2 for j in held):
            out[int(i)] = "joined"
        else:
            out[int(i)] = "partial"
    return s, out


def as_16bit(x):
    lo, hi = np.percentile(x, [0.1, 99.9])
    return (np.clip((x - lo) / max(hi - lo, 1e-6), 0, 1) * 60000 + 200).astype(np.uint16)


def fathomscan(img16, um, by_model):
    """FathomScan's sections on one slide image: found pieces, grouped; [[piece boxes] per section], timing."""
    from fathomscan.atlaswindow import OVERVIEW_PX
    with tempfile.TemporaryDirectory(prefix="item11_") as d:
        p = Path(d) / "stitched_ch385.tif"
        tifffile.imwrite(str(p), img16)
        slide = A.Slide({"385": p}, um_per_px=um)
        ov, step = slide.overview("385", OVERVIEW_PX)
        found = A.find_sections(ov, step, um)
        A.GROUP_BY_MODEL = by_model
        t0 = time.perf_counter()
        secs = A.group_pieces(slide, found, "385")
        dt = time.perf_counter() - t0
        n_pieces = len(found)
        del slide
    return [[pc.box for pc in s.pieces] if s.pieces else [s.box] for s in secs], n_pieces, dt


def to_truth_grid(pm, um, shape):
    z = um / PX_UM
    if abs(z - 1) > 1e-3:
        pm = ndi.zoom(pm, z, order=0)
    h, w = shape
    pm = pm[:h, :w]
    return np.pad(pm, ((0, h - pm.shape[0]), (0, w - pm.shape[1])), constant_values=-1)


def main(dump, out, only=None):
    dump, out = Path(dump), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    meta = json.loads((SLIDES / "slides.json").read_text())["truth"]
    rows, per = [], []
    plan = [("real", f) for f in sorted((dump / "real").glob("*.npz"))] + \
        [(s, f) for s in ("allen_test_v3", "synth_v8c") for f in sorted((dump / s).glob("*.npz"))]
    if only:                                                     # a trial run: these slides only
        plan = [(n, f) for n, f in plan if f.stem in only.split(",")]
    groups = {}
    for k, (name, f) in enumerate(plan):
        z = np.load(f)
        truth, ign = z["section"].astype(np.int64), z["ignore"]
        if name == "real":
            m = meta[f.stem]
            setname = "real_held_out" if m["part"] == "held-out" else "real_tuning"
            img16, um = tifffile.imread(SLIDES / m["files"]["385"]), m["um_per_px"]
        else:
            setname = name
            img16, um = as_16bit(z["raw"] if "raw" in z.files else z["image"]), PX_UM
        maps = {"model_pixels": z["model"].astype(np.int64)}
        for method, by_model in (("fathomscan_model", True), ("fathomscan_rules", False)):
            secs, n_pieces, dt = fathomscan(img16, um, by_model)
            pm, _ = RT.targets(img16.astype(np.float32), secs, um)
            maps[method] = to_truth_grid(pm, um, truth.shape).astype(np.int64)
            groups.setdefault(setname, {}).setdefault(f.stem, {})[method] = {"pieces": n_pieces, "sections": secs,
                                                                             "seconds": round(dt, 2)}
        for method, pm in maps.items():
            pm = pm.copy()
            pm[ign] = -1
            s, outcome = score_detail(pm, truth)
            rows.append({"set": setname, "slide": f.stem, "method": method, **s})
            per += [{"set": setname, "slide": f.stem, "section": i, "method": method, "outcome": o}
                    for i, o in outcome.items()]
        print(k + 1, len(plan), setname, f.stem, {r["method"]: r["exact"] for r in rows[-3:]},
              "true", rows[-1]["true"], flush=True)
    import pandas as pd
    pd.DataFrame(rows).to_csv(out / "grouping_per_slide.csv", index=False)
    pd.DataFrame(per).to_csv(out / "grouping_per_section.csv", index=False)
    (out / "fathomscan_sections.json").write_text(json.dumps(groups, default=lambda v: v.item()))
    tot = pd.DataFrame(rows).groupby(["set", "method"])[["true", "found", "exact", "false_joins", "missed_joins",
                                                         "missed"]].sum().reset_index()
    tot["exact_frac"] = (tot.exact / tot.true).round(4)
    tot.to_csv(out / "grouping_scores.csv", index=False)
    print(tot.to_string())


if __name__ == "__main__":
    main(*sys.argv[1:4])
