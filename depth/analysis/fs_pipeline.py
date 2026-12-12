"""DEPTH as FathomScan runs it ("the full pipeline"), headless: FathomScan's own code at a pinned commit, the steps its
atlas window takes for "Place automatically" with DEPTH and its default settings, then every section pixel read back
in atlas coordinates through FathomScan's final placement (pieces, mirroring, landmark warp included).

Each section image becomes a slide of its own (stitched-style TIFFs at the given pixel size), so a series is a list of
slides, as in the app. The steps (fathomscan.atlaswindow: _find_on, _upright_turn, the 'Place automatically' work()):
  1. find_sections + group_pieces on each slide (pieces that came apart grouped into one section), turned upright
     by the series' majority (upright_turn); of what is found on one image the section holding most of its tissue is
     the image's section, numbered as in the series - anything else found is left disabled, as a user would
  2. place_items_depth(series="order", atlas=default atlas): DEPTH's readings and series step, the series-scale
     correction, each section's pieces fitted to the atlas brain, unsure single pieces from their neighbours
  3. detect_face_down + turn_over (the "Find sections mounted face down" box, ticked by default)
  4. snap_all (the "Snap the outlines to the tissue" box, ticked by default)

Reading the result: the slides carry three more channels besides the image - each pixel's own row and column in the
image as given, and the image's tissue mask - which FathomScan carries through its piece frames like any channel
(PiecedSlide), so every frame pixel says which image pixel it shows. Only the image channel is named to any step.
"""
from __future__ import annotations

import logging
import time
from pathlib import Path

import numpy as np

log = logging.getLogger("fs_pipeline")
IMG, ROW, COL, TIS = "img", "row", "col", "tis"
LAST = {}                         # the last run_series' items and atlas (for re-running a step with other settings)


def write_slide(folder: Path, img: np.ndarray, tissue: np.ndarray) -> dict:
    """The image and its three index channels as stitched_*.tif files; {channel: path}, the image first."""
    import tifffile
    folder.mkdir(parents=True, exist_ok=True)
    h, w = img.shape
    rr, cc = np.mgrid[0:h, 0:w].astype(np.float32)
    paths = {}
    for ch, a in ((IMG, np.asarray(img, np.float32)), (ROW, rr), (COL, cc), (TIS, tissue.astype(np.float32))):
        p = folder / f"stitched_{ch}.tif"
        tifffile.imwrite(str(p), a)
        paths[ch] = p
    return paths


def _main_section(found: list, tissue_px: np.ndarray) -> tuple:
    """The found section whose box holds most of the image's tissue, and how many were found."""
    best, cover = None, -1
    for s in found:
        r0, c0, r1, c1 = (int(round(v)) for v in s.box)
        n = int(tissue_px[max(0, r0):max(0, r1), max(0, c0):max(0, c1)].sum())
        if n > cover:
            best, cover = s, n
    return best, len(found)


def run_series(sections: list, work: Path, series: str = "order", fit: bool = True, faces: bool = True,
               snap: bool = True, check: bool = False) -> list:
    """sections: dicts with key, number, img (2-D, tissue brighter than the glass), tissue (bool, same shape) and
    um_per_px. `fit`, `faces`, `snap` False leave out step 2's fits, step 3, step 4. Returns one dict per section:
    key, found (how many sections FathomScan found on its image), placed,
    the rows / cols / ccf (N, 3; CCF um) of its frame's tissue pixels, and what each step did."""
    import fathomscan.atlas as A
    atlas = A.Atlas.load(A.DEFAULT_ATLAS)
    t0 = time.time()
    slides, overviews = [], []
    for s in sections:
        paths = write_slide(work / s["key"].replace("/", "__").replace(":", "_"), s["img"], s["tissue"])
        sl = A.Slide(paths, s["um_per_px"], 0)
        ov, step = sl.overview(IMG, 2400)
        slides.append(sl)
        overviews.append(A.upright_turn(A.find_sections(ov, step, sl.um_per_px), sl.um_per_px))
    turn = max(set(overviews), key=lambda t: (overviews.count(t), t)) if overviews else 0   # the series' majority, a tie to the higher turn (_series_turn)
    items, info = [], {}
    for s, sl in zip(sections, slides):
        sl.turn = turn
        ov, step = sl.overview(IMG, 2400)
        found = A.group_pieces(sl, A.find_sections(ov, step, sl.um_per_px), IMG)
        tissue_view = np.rot90(s["tissue"], -turn) if turn else s["tissue"]
        main, n = _main_section(found, tissue_view)
        info[s["key"]] = {"found": n, "turn": turn}
        for f in found:
            f.enabled = f is main
        if main is not None:
            items.append(A.Item(*A.section_view(sl, main), s["number"], len(items) + 1))
            info[s["key"]]["item"] = items[-1]
            info[s["key"]]["pieces_found"] = len([p for p in A.real_section(items[-1].section).pieces
                                                  if getattr(p, "used", True)]) or 1
    t_find = time.time() - t0
    real, readings = A.depth_readings, {}

    def capture(its, *args, **kw):               # DEPTH's own reading of each section, by section number
        got = real(its, *args, **kw)
        readings.update({it.number: r for it, (r, _upx) in zip(its, got)})
        return got
    A.depth_readings = capture
    try:
        n, flags = A.place_items_depth(items, IMG, series, atlas=atlas, fit=fit)
    finally:
        A.depth_readings = real
    t_place = time.time() - t0 - t_find
    LAST.update(items=items, atlas=atlas, readings=readings)
    flipped = []
    if faces and len(items) > 1:
        import os
        kw = {k: f(os.environ[e]) for k, e, f in (("min_z", "FS_FACE_Z", float), ("reach", "FS_FACE_REACH", int))
              if e in os.environ}             # a proposed setting, else FathomScan's defaults
        got = A.detect_face_down(items, atlas, [IMG], mask_channel=IMG, **kw)
        flipped = [f.item for f in got if f.flip]
        A.turn_over(items, atlas, flipped)
    reps = A.snap_all(items, atlas, IMG) if snap else [{} for _ in items]
    t_all = time.time() - t0
    flipped_ids = {id(A.real_section(it.section)) for it in flipped}
    snapped = {id(A.real_section(it.section)): bool(r.get("snapped")) for it, r in zip(items, reps)}
    out = []
    for s, sl in zip(sections, slides):
        d = info[s["key"]]
        it = d.pop("item", None)
        rec = {"key": s["key"], **d, "placed": False}
        if it is not None and A.real_section(it.section).placement is not None:
            sec = A.real_section(it.section)
            view, vsec = A.section_view(sl, sec)
            pl = sec.placement
            r0, c0, r1, c1 = vsec.box
            um = view.um_per_px
            maps = {ch: view.crop(ch, r0, r1, c0, c1, 1) for ch in (ROW, COL, TIS)}
            h, w = maps[TIS].shape
            half = ((c1 - c0) * um / 2.0, (r1 - r0) * um / 2.0)
            xs = (np.arange(w) + 0.5) * um - half[0]
            ys = (np.arange(h) + 0.5) * um - half[1]
            keep = maps[TIS] >= 0.99
            if hasattr(view, "piece_cover"):      # a frame: only where a placed piece's tissue is (elsewhere every
                fr = np.arange(r0, r1) + 0.5      # channel holds its glass level, which for the tissue channel can
                fc = np.arange(c0, c1) + 0.5      # be 1)
                gr, gc = np.meshgrid(fr, fc, indexing="ij")
                keep &= view.piece_cover(gr, gc).any(0)
            gy, gx = np.nonzero(keep)
            xy = np.column_stack([xs[gx], ys[gy]])
            ccf = pl.atlas_points(xy, half)
            if check:                   # the read-back checked against FathomScan's own reading of the same frame
                img = view.crop(IMG, r0, r1, c0, c1, 1)[keep]
                src = s["img"][np.clip(np.rint(maps[ROW][keep] - 0.0).astype(int), 0, s["img"].shape[0] - 1),
                               np.clip(np.rint(maps[COL][keep]).astype(int), 0, s["img"].shape[1] - 1)]
                labels, _, _ = A.section_labels(view, vsec, atlas, um)
                vox = np.floor(ccf / np.asarray(atlas.resolution)).astype(int)
                ann = np.asarray(atlas.annotation)
                ok = np.all((vox >= 0) & (vox < ann.shape), axis=1)
                mine = np.zeros(len(ccf), np.int64)
                mine[ok] = ann[vox[ok, 0], vox[ok, 1], vox[ok, 2]]
                rec["check_img_absdiff_median"] = float(np.median(np.abs(img - src)))
                rec["check_labels_equal"] = float(np.mean(mine == labels[keep]))
            used = [p for p in sec.pieces if getattr(p, "used", True)]
            rec.update(placed=True, rows=maps[ROW][keep], cols=maps[COL][keep], ccf=ccf,
                       mirrored=bool(pl.mirrored), landmarks=len(pl.landmarks), pieces=len(used) or 1,
                       pieces_mirrored=sum(bool(p.mirror) for p in used),
                       turned_over=id(sec) in flipped_ids, snapped=snapped.get(id(sec), False),
                       flagged=any(A.real_section(fl.item.section) is sec for fl in flags),
                       placement=pl.to_dict())
        out.append(rec)
    log.info("series of %d: %d placed; find %.1f s, DEPTH + fit %.1f s, all %.1f s", len(sections), n, t_find,
             t_place, t_all)
    for r in out:
        r["series_seconds"] = t_all / max(1, len(sections))
    return out


def pred_at(rec: dict, xy: np.ndarray, reach_px: float = 1.5) -> np.ndarray:
    """FathomScan's CCF um at image pixels xy (N, 2; x, y as given): the frame pixel that shows each (nearest within
    `reach_px`); NaN where none does (tissue no placed section shows)."""
    out = np.full((len(xy), 3), np.nan)
    if not rec.get("placed") or not len(rec["rows"]):
        return out
    from scipy.spatial import cKDTree
    tree = cKDTree(np.column_stack([rec["cols"] + 0.5, rec["rows"] + 0.5]))
    d, j = tree.query(np.asarray(xy, float), distance_upper_bound=reach_px)
    ok = np.isfinite(d)
    out[ok] = rec["ccf"][j[ok]]
    return out
