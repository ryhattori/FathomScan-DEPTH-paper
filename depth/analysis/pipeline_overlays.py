"""DEPTH-paper-data item 15: the full pipeline's placement of the good examples drawn as a map, like the
DEPTH-alone overlays: every image pixel takes its CCFv3 label (25-um annotation) from the pipeline's final placement
(outline fit's warp included) evaluated at that pixel - not from the scored pixels or the tissue mask.

The placements are a finished gt_full.py run's (its fs_full.pkl: FathomScan's Placement per section), not placed
again. What the run did not keep - the section's box on its slide - is found again as fs_pipeline.run_series found
it (the same image, inverted, the series' turn; find_sections + group_pieces + the section holding most tissue:
deterministic). Then every pixel of the slide's view gets section micrometres from the box centre (as fs_pipeline
reads a frame), Placement.atlas_points, and the view's row / column channels say which image pixel it is. Checked
against the run's own CCF points at its scored pixels (check_um: median distance; ~0 when the box is the run's).

    python analysis/pipeline_overlays.py --examples .../12_good_examples --full .../fs_full.pkl --gt .../deepslice_gt \
        --atlas .../data/atlas --table .../per_section_errors.csv --err-col err_full_pipeline --out .../15_pipeline_overlays
"""
from __future__ import annotations

import argparse
import pickle
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

import common as C
import fs_pipeline as FS
from gt_full import tissue_full
from worst_sections import outline, thick


def placed_labels(rec, g, ann, work, chunk=400000):
    """(CCFv3 label per image pixel through the pipeline's placement, 0 off the brain and -1 where no view pixel
    shows the image pixel; the median distance (um) to the run's own points at its scored pixels)."""
    import fathomscan.atlas as A
    img = 255.0 - g.astype(np.float32)
    h, w = g.shape
    if True:                                                  # the slide's files in `work` (memory-mapped: kept)
        paths = FS.write_slide(Path(work), img, np.ones(g.shape, bool))
        sl = A.Slide(paths, rec["um_per_px"], 0)
        sl.turn = int(rec.get("turn", 0))
        ov, step = sl.overview(FS.IMG, 2400)
        found = A.group_pieces(sl, A.find_sections(ov, step, sl.um_per_px), FS.IMG)
        tissue_view = np.rot90(tissue_full(g), -sl.turn) if sl.turn else tissue_full(g)
        main, _n = FS._main_section(found, tissue_view)
        view, vsec = A.section_view(sl, main)
        r0, c0, r1, c1 = vsec.box
        um = view.um_per_px
        vh, vw = view.shape
        rows = view.crop(FS.ROW, 0, vh, 0, vw, 1)
        cols = view.crop(FS.COL, 0, vh, 0, vw, 1)
        if hasattr(view, "piece_cover"):                      # a frame of pieces: only where a piece is
            gr, gc = np.meshgrid(np.arange(vh) + 0.5, np.arange(vw) + 0.5, indexing="ij")
            cover = view.piece_cover(gr, gc).any(0)
        else:
            cover = np.ones((vh, vw), bool)
        del sl
    pl = A.Placement.from_dict(rec["placement"])
    half = ((c1 - c0) * um / 2.0, (r1 - r0) * um / 2.0)
    vy, vx = np.nonzero(cover)
    xy = np.column_stack([(vx - c0 + 0.5) * um - half[0], (vy - r0 + 0.5) * um - half[1]])
    ccf = np.concatenate([pl.atlas_points(xy[s:s + chunk], half) for s in range(0, len(xy), chunk)])
    ir = np.rint(rows[vy, vx]).astype(int)
    ic = np.rint(cols[vy, vx]).astype(int)
    ok = (ir >= 0) & (ir < h) & (ic >= 0) & (ic < w)
    vox = np.floor(ccf / 25.0).astype(int)
    inside = np.all((vox >= 0) & (vox < ann.shape), axis=1)
    lab = np.zeros(len(ccf), np.int64)
    lab[inside] = ann[vox[inside, 0], vox[inside, 1], vox[inside, 2]]
    out = np.full((h, w), -1, np.int64)
    out[ir[ok], ic[ok]] = lab[ok]
    pts = np.full((h, w, 3), np.nan)
    pts[ir[ok], ic[ok]] = ccf[ok]
    sx = np.clip(np.floor(rec["xy"][:, 0]).astype(int), 0, w - 1)
    sy = np.clip(np.floor(rec["xy"][:, 1]).astype(int), 0, h - 1)
    mine, theirs = pts[sy, sx], rec["pred"].astype(float)
    good = np.isfinite(mine[:, 0]) & np.isfinite(theirs[:, 0])
    check = float(np.median(np.linalg.norm(mine[good] - theirs[good], axis=1))) if good.any() else float("nan")
    return out, check, float(good.mean())


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--examples", required=True, help="the good examples' folder (good_examples.csv)")
    ap.add_argument("--full", required=True)
    ap.add_argument("--gt", required=True)
    ap.add_argument("--atlas", required=True)
    ap.add_argument("--table", required=True)
    ap.add_argument("--err-col", default="err_full_pipeline")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    from skimage.segmentation import find_boundaries
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ann = np.load(Path(a.atlas) / "annotation_25.npy")
    full = pickle.load(open(a.full, "rb"))["sections"]
    secs = {f"{s['series']}/{s['image']}": s for s in C.gt_sections(a.gt)}
    good = pd.read_csv(Path(a.examples) / "good_examples.csv")
    errs = pd.read_csv(a.table).set_index(["series_id", "section_id"])
    rows = []
    for _, r in good.iterrows():
        key = f"{r.series_id}/{r.section_id}"
        s, rec = secs[key], full[key]
        g = C.load_grey(s["path"])
        h, w = g.shape
        tag = f"good{int(r['rank']):02d}_{r.selection}_{r.series_id}_{r.section_id}"
        lab, check, matched = placed_labels(rec, g, ann, out / "work" / tag)
        brain = lab > 0
        bp = find_boundaries(np.where(lab < 0, 0, lab), mode="inner") & brain
        be, _ = outline(ann, s["ref"], w, h)
        np.savez_compressed(out / f"{tag}_pipeline_outlines.npz", pipeline_boundary=bp, pipeline_brain=brain,
                            experts_boundary=be)
        rgb = np.dstack([g] * 3).astype(np.uint8)
        rgb[thick(bp)] = (40, 90, 255)
        rgb[thick(be)] = (30, 200, 30)
        Image.fromarray(rgb).save(out / f"{tag}_pipeline_overlay.png")
        e = errs.loc[(r.series_id, r.section_id)]
        rows.append({"rank": int(r["rank"]), "selection": r.selection, "series_id": r.series_id,
                     "section_id": r.section_id, f"err_depth_{C.DEPTH_TAG}": r[f"err_depth_{C.DEPTH_TAG}"],
                     "err_full_pipeline": e[a.err_col], "snapped": bool(rec.get("snapped")),
                     "landmarks": rec.get("landmarks"), "turned_over": bool(rec.get("turned_over")),
                     "mirrored": bool(rec.get("mirrored")), "pieces": rec.get("pieces"),
                     "check_um": round(check, 2), "check_share": round(matched, 3)})
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(out / "good_examples_pipeline.csv", index=False)
    import gc
    import shutil
    gc.collect()
    shutil.rmtree(out / "work", ignore_errors=True)


if __name__ == "__main__":
    main()
