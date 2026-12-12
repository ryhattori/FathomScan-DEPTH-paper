"""DEPTH-paper-data item 11, the slide-model schematic: one real slide (a tuning slide) as the slide model sees it, its
per-pixel output and section map, FathomScan's found pieces with the section each is put in by the slide model and by
FathomScan's rules, and both groupings as section maps; plus the training-data examples (synthetic slides of the
final preset as the training loop lays them out, and Allen val slides) as PNG + NPZ.

    python analysis/item11_schematic.py dump_dir out_dir [slide]
(env as item11_grouping.py.)
"""
import copy
import csv
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent))
import item11_grouping as G  # noqa: E402

from fathomscan import atlas as A  # noqa: E402

PALETTE = np.array([[230, 25, 75], [60, 180, 75], [255, 225, 25], [0, 130, 200], [245, 130, 48], [145, 30, 180],
                    [70, 240, 240], [240, 50, 230], [210, 245, 60], [250, 190, 212], [0, 128, 128], [220, 190, 255],
                    [170, 110, 40], [255, 250, 200], [128, 0, 0], [170, 255, 195], [128, 128, 0], [255, 215, 180],
                    [0, 0, 128], [255, 255, 255]], np.float32)


def grey(x, lo=None, hi=None):
    lo, hi = (np.percentile(x, [0.5, 99.5]) if lo is None else (lo, hi))
    return (np.clip((x - lo) / max(hi - lo, 1e-6), 0, 1) * 255).astype(np.uint8)


def overlay(g, sec):
    rgb = np.repeat(g[..., None], 3, -1).astype(np.float32)
    for k in np.unique(sec[sec >= 0]):
        m = sec == k
        rgb[m] = 0.45 * rgb[m] + 0.55 * PALETTE[k % len(PALETTE)]
    return rgb.astype(np.uint8)


def schematic(dump, out, name):
    from fathomscan.atlaswindow import OVERVIEW_PX
    meta = json.loads((G.SLIDES / "slides.json").read_text())["truth"][name]
    um = meta["um_per_px"]
    z = np.load(Path(dump) / "real" / f"{name}.npz")
    truth, ign, model = z["section"].astype(np.int64), z["ignore"], z["model"].astype(np.int64)
    img16 = tifffile.imread(G.SLIDES / meta["files"]["385"])
    out.mkdir(parents=True, exist_ok=True)
    Image.fromarray(grey(img16)).save(out / "slide_dapi_overview.png")
    Image.fromarray(grey(z["image"], -0.5, 3.0)).save(out / "slide_model_input_25um.png")
    Image.fromarray(overlay(grey(z["image"], -0.5, 3.0), model)).save(out / "slide_model_sections_25um.png")
    Image.fromarray(overlay(grey(z["image"], -0.5, 3.0), np.where(ign, -1, truth))).save(out / "slide_truth_25um.png")
    np.savez_compressed(out / "slide_model_output.npz", image=z["image"], output=z["output"], sections=model.astype(
        np.int16), truth=truth.astype(np.int16), ignore=ign, um_per_px=25.0)
    # FathomScan's found pieces, then the same pieces grouped by the model and by the rules
    import tempfile
    with tempfile.TemporaryDirectory(prefix="item11s_") as d:
        p = Path(d) / "stitched_ch385.tif"
        tifffile.imwrite(str(p), img16)
        slide = A.Slide({"385": p}, um_per_px=um)
        ov, step = slide.overview("385", OVERVIEW_PX)
        found = A.find_sections(ov, step, um)
        boxes = [tuple(int(v) for v in (getattr(s, "rim_box", None) or s.box)) for s in found]
        area = [s.area_mm2 for s in found]
        grouped = {}
        for method, by_model in (("model", True), ("rules", False)):
            A.GROUP_BY_MODEL = by_model
            secs = A.group_pieces(slide, copy.deepcopy(found), "385")
            of = {}
            for k, s in enumerate(secs):
                for b in ([pc.box for pc in s.pieces] if s.pieces else [s.box]):
                    b = tuple(int(v) for v in b)
                    j = boxes.index(b) if b in boxes else int(np.argmax([_iou(b, c) for c in boxes]))
                    of[j] = k + 1
            grouped[method] = (secs, of)
        del slide
    f = 25.0 / um
    rows = []
    for j, (b, a) in enumerate(zip(boxes, area)):
        r0, c0, r1, c1 = (int(v / f) for v in b)
        t = truth[r0:r1 + 1, c0:c1 + 1]
        t = t[t >= 0]
        rows.append({"piece": j + 1, "r0": b[0], "c0": b[1], "r1": b[2], "c1": b[3], "area_mm2": round(a, 3),
                     "section_model": grouped["model"][1].get(j, ""), "section_rules": grouped["rules"][1].get(j, ""),
                     "truth_section": int(np.bincount(t).argmax()) + 1 if t.size else ""})
    with open(out / "pieces_to_sections.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    maps = {}
    for method, (secs, _) in grouped.items():
        pm, _ = G.RT.targets(img16.astype(np.float32), [[pc.box for pc in s.pieces] if s.pieces else [s.box]
                                                         for s in secs], um)
        maps[method] = G.to_truth_grid(pm, um, truth.shape).astype(np.int16)
        Image.fromarray(overlay(grey(z["image"], -0.5, 3.0), maps[method])).save(
            out / f"slide_fathomscan_{method}_25um.png")
        s, _ = G.score_detail(np.where(ign, -1, maps[method]).astype(np.int64), truth)
        print(method, s)
    s, _ = G.score_detail(np.where(ign, -1, model), truth)
    print("model_pixels", s)
    np.savez_compressed(out / "slide_groupings_25um.npz", fathomscan_model=maps["model"],
                        fathomscan_rules=maps["rules"], model_pixels=model.astype(np.int16), truth=truth.astype(
                            np.int16), ignore=ign, um_per_px=25.0)
    (out / "slide.json").write_text(json.dumps({"slide": name, "part": meta["part"], "dapi_um_per_px": um,
                                                "model_um_per_px": 25.0, "source": meta["source"]}, indent=1))


def _iou(a, b):
    r0, c0, r1, c1 = max(a[0], b[0]), max(a[1], b[1]), min(a[2], b[2]), min(a[3], b[3])
    inter = max(0, r1 - r0) * max(0, c1 - c0)
    ua = (a[2] - a[0]) * (a[3] - a[1]) + (b[2] - b[0]) * (b[3] - b[1]) - inter
    return inter / max(ua, 1)


def training_examples(dump, out):
    out.mkdir(parents=True, exist_ok=True)
    k = 0
    for f in sorted((Path(dump) / "train_examples").glob("*.npz")):
        z = np.load(f)
        k += 1
        stem = f"synthetic_v8_{k}"
        Image.fromarray(grey(z["raw"])).save(out / f"{stem}_image.png")
        Image.fromarray(overlay(grey(z["raw"]), z["section"])).save(out / f"{stem}_sections.png")
        np.savez_compressed(out / f"{stem}.npz", image=z["raw"], image_normalised=z["image"], section=z["section"],
                            um_per_px=25.0)
    for f in sorted((Path(dump) / "allen_val_examples").glob("*.npz")):
        z = np.load(f)
        stem = f"allen_val_{f.stem}"
        Image.fromarray(grey(z["image"], -0.5, 3.0)).save(out / f"{stem}_image.png")
        Image.fromarray(overlay(grey(z["image"], -0.5, 3.0), z["section"])).save(out / f"{stem}_sections.png")
        np.savez_compressed(out / f"{stem}.npz", image_normalised=z["image"], section=z["section"], um_per_px=25.0)
    print("examples", k, "synthetic +", len(list((Path(dump) / "allen_val_examples").glob("*.npz"))), "Allen")


if __name__ == "__main__":
    d, o = Path(sys.argv[1]), Path(sys.argv[2])
    schematic(d, o / "schematic_slide", sys.argv[3] if len(sys.argv) > 3 else "lab_9oct_area1")
    training_examples(d, o / "training_examples")
