"""E8: the atlas point FathomScan's placement gives a pixel of the slide (full-resolution rows, columns of the turned
view), for a section as it lay on the slide - also a section made of pieces, whose placement is in its frame (each
piece turned, mirrored and moved into it: Piece.to_source maps frame -> slide). 2 Dec 2026: the first E8 overlays and
score_e8.py sent slide pixels through the placement directly, which is right only for sections not in pieces.

slide_atlas_points(slide, section, rows, cols, warp) -> (asr um (N, 3), valid (N,)): for a pieced section, each slide
point goes back into the frame through every used piece whose box holds it, and is kept where the frame shows that
piece there (PiecedSlide.piece_index, as FathomScan draws the frame); valid False where no piece does (glass, or a
piece not used)."""
from __future__ import annotations

import sys

import numpy as np

sys.path.insert(0, r"C:/Users/USER/FathomScan")
from fathomscan import atlas as A  # noqa: E402


def _place(section, xy_frame_px, frame_box, um, warp):
    r0, c0, r1, c1 = frame_box
    half = ((c1 - c0) * um / 2.0, (r1 - r0) * um / 2.0)
    xy = np.stack([(xy_frame_px[1] - (c0 + c1) / 2.0) * um, (xy_frame_px[0] - (r0 + r1) / 2.0) * um], axis=1)
    pl = section.placement
    return pl.atlas_points(xy, half) if warp else pl.plane_points(xy)


def slide_atlas_points(slide, section, rows, cols, warp=True):
    rows, cols = np.asarray(rows, float).ravel(), np.asarray(cols, float).ravel()
    um = slide.um_per_px
    sec = A.real_section(section)
    if not sec.pieces or not sec.frame:
        return _place(sec, (rows, cols), sec.box, um, warp), np.ones(len(rows), bool)
    view, vsec = A.section_view(slide, sec)
    fr = np.full(len(rows), np.nan)
    fc = np.full(len(rows), np.nan)
    for k, p in enumerate(sec.pieces):
        if not p.used:
            continue
        pr0, pc0, pr1, pc1 = p.box
        inside = (rows >= pr0) & (rows < pr1) & (cols >= pc0) & (cols < pc1) & np.isnan(fr)
        if not inside.any():
            continue
        # invert to_source: slide = centre + M (frame - at), with M acting on (x, y)
        m = p.matrix()
        cy, cx = p.centre
        d = np.linalg.solve(m, np.stack([cols[inside] - cx, rows[inside] - cy]))     # (dx, dy) in the frame
        r_f, c_f = p.at[0] + d[1], p.at[1] + d[0]
        # 8 Dec 2026: the piece's own tissue, also where another piece lies over it in the frame (DEPTH measures
        # that tissue too, LayeredFrame) - before, only where the frame showed this piece
        keep, ms = view._outline(k)
        sy, sx = rows[inside], cols[inside]
        mi = np.clip(((sy - pr0) // ms).astype(np.int64), 0, keep.shape[0] - 1)
        mj = np.clip(((sx - pc0) // ms).astype(np.int64), 0, keep.shape[1] - 1)
        shows = keep[mi, mj]
        idx = np.flatnonzero(inside)[shows]
        fr[idx], fc[idx] = r_f[shows], c_f[shows]
    valid = ~np.isnan(fr)
    out = np.full((len(rows), 3), np.nan)
    if valid.any():
        out[valid] = _place(sec, (fr[valid], fc[valid]), vsec.box, um, warp)
    return out, valid


def roundtrip_check(slide, section, n=4000, seed=0):
    """Frame points that show a piece -> slide (Piece.to_source, FathomScan's own map) -> slide_atlas_points: the
    largest distance (um) from the atlas point the frame point has directly. ~0 when the inversion is right."""
    sec = A.real_section(section)
    if not sec.pieces:
        return 0.0
    view, vsec = A.section_view(slide, sec)
    h, w = sec.frame
    rng = np.random.default_rng(seed)
    r, c = rng.uniform(0, h, n), rng.uniform(0, w, n)
    k = view.piece_index(r, c)
    r, c, k = r[k >= 0], c[k >= 0], k[k >= 0]
    direct = _place(sec, (r, c), vsec.box, slide.um_per_px, True)
    sy, sx = np.empty(len(r)), np.empty(len(r))
    for j in np.unique(k):
        sel = k == j
        sy[sel], sx[sel] = sec.pieces[j].to_source(r[sel], c[sel])
    back, valid = slide_atlas_points(slide, sec, sy, sx, True)
    # a slide point under two overlapping pieces goes to the first that shows it: compare where the same piece
    return float(np.nanmax(np.linalg.norm(back[valid] - direct[valid], axis=1))) if valid.any() else float("nan"), \
        float(valid.mean())
