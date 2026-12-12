"""Image assets for the two DEPTH schematics (training data; placement), in two phases:

  read   (FathomScan's environment, DEPTH 0.3.0 importable): DEPTH's reading of the four-piece benchmark image
         (item 03, type 3) with its internals - the canvas the network saw, per-cell coordinates, error scale, side,
         tissue, the pieces, which are unsure - and its placements; plus each test series' own and series-step AP
         (from gt_depth.py's outputs). Writes reading.npz and series.json.
  draw   (the training environment: matplotlib, secreg, the atlas): small PNGs for the schematics from items 01, 03,
         04 and reading.npz, and the sagittal cut of the atlas for the synthetic example.

    python analysis/schematic_assets.py read --dmg .../03_fig5a_damage_examples --runs .../out/gt --out OUT
    python analysis/schematic_assets.py draw --data .../DEPTH-paper-data --atlas .../data/atlas --out OUT
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

EXAMPLE = "type3_image.png"         # item 03: four pieces (cortical halves + olfactory halves), GLT1a s024


def read(a) -> None:
    from depth_registration import place as P
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    img = P.load_grey(Path(a.dmg) / EXAMPLE)
    net = P.stage_a(P._models(None), 4, False)
    P._MASK_DIR[0] = P._models(None)
    seen = []

    def cap(canvas, cmask):
        pred = net(canvas, cmask)
        seen.append((np.array(canvas, np.float32), pred["ccf"]))
        return pred
    sec = P.read_section(P._prepare(img, None), None, cap)
    canvas = next(c for c, ccf in seen if ccf is sec["pred"]["ccf"])
    sec.update(file=Path(EXAMPLE), name=EXAMPLE, nr=None, index=0)
    pred, cells = sec["pred"], sec["cells"]
    fits = P.fit_pieces(pred, cells)
    fits, info = P.place_unsure(fits, pred, cells)
    lab = np.full(cells.shape, -1, np.int16)
    for i, (_, c) in enumerate(fits):
        lab[c] = i
    entry = P.make_entries([sec])[0]
    side = pred.get("side_aux", pred.get("side"))      # 0.3.0's side head: side_aux (logit, the animal's right)
    np.savez_compressed(out / "reading.npz", image=img.astype(np.uint8), canvas=canvas, ccf=pred["ccf"],
                        log_b=pred["log_b"], tissue=pred["tissue"],
                        side=side if side is not None else np.zeros_like(pred["log_b"]), cells=cells, pieces=lab,
                        unsure=np.array([i["unsure"] for i in info]),
                        by_outline=np.array([i["placed_by_outline"] for i in info]),
                        whole=np.array(entry["anchoring"]),
                        piece_anch=np.array([p["anchoring"] for p in entry["pieces"]]),
                        piece_cells=np.array([p["cells"] for p in entry["pieces"]]), M=np.asarray(sec["M"]))
    print("pieces", len(fits), "unsure", [i["unsure"] for i in info], "by outline",
          [i["placed_by_outline"] for i in info])
    runs = Path(a.runs)
    own = json.loads((runs / "depth_none.json").read_text())["slices"]
    ser = json.loads((runs / "depth_rules.json").read_text())["slices"]
    rows = {key: {"own_ap": own[key]["plane"]["ap_c"] if key in own else e.get("own_ap_c"),
                  "series_ap": e["plane"]["ap_c"], "outlier": bool(e.get("series_outlier", False)), "nr": e.get("nr")}
            for key, e in ser.items()}
    (out / "series.json").write_text(json.dumps(rows, indent=0))
    print("series rows", len(rows))


# ------------------------------------------------------------------------------------------- draw

def _png(path, rgba):
    from PIL import Image
    Image.fromarray(np.clip(rgba * 255, 0, 255).astype(np.uint8)).save(path)


def _crop(mask, pad=4):
    ys, xs = np.nonzero(mask)
    return slice(max(ys.min() - pad, 0), ys.max() + pad + 1), slice(max(xs.min() - pad, 0), xs.max() + pad + 1)


def _cmap(name, v, lo, hi, mask):
    import matplotlib
    rgba = matplotlib.colormaps[name](np.clip((v - lo) / (hi - lo), 0, 1))
    rgba[..., 3] = mask.astype(float)
    return rgba


def _grey(img, mask=None, invert=False):
    g = img.astype(float)
    g = (g - np.percentile(g, 1)) / max(np.percentile(g, 99.5) - np.percentile(g, 1), 1e-6)
    g = np.clip(1 - g if invert else g, 0, 1)
    rgba = np.dstack([g, g, g, np.ones_like(g)])
    if mask is not None:
        rgba[..., 3] = mask.astype(float)
    return rgba


def _coords(prefix, npz, out, crop=True):
    d = np.load(npz)
    m = d["mask"] & np.isfinite(d["ap"])
    sl = _crop(m) if crop else (slice(None), slice(None))
    ap, dv, ml = d["ap"], d["dv"], d["ml"]          # the animal's true side (face-down pieces not reflected)
    lo = np.nanpercentile(ap[m], 1), np.nanpercentile(ap[m], 99)
    _png(out / f"{prefix}_ap.png", _cmap("turbo", ap, *lo, m)[sl])
    _png(out / f"{prefix}_dv.png", _cmap("turbo", dv, np.nanmin(dv[m]), np.nanmax(dv[m]), m)[sl])
    _png(out / f"{prefix}_ml.png", _cmap("RdBu_r", ml - 5700.0, -4500, 4500, m)[sl])
    pc = d["piece"]
    cols = np.array([[0.27, 0.51, 0.71], [0.93, 0.55, 0.20], [0.40, 0.65, 0.33], [0.62, 0.42, 0.75],
                     [0.80, 0.35, 0.40], [0.55, 0.55, 0.55]])
    rgba = np.zeros(pc.shape + (4,))
    for k in range(int(pc.max()) + 1):
        rgba[pc == k] = [*cols[k % len(cols)], 1.0]
    _png(out / f"{prefix}_piece.png", rgba[sl])
    return sl, {"ap_range_um": [float(lo[0]), float(lo[1])]}


def _outline(labels):
    b = np.zeros(labels.shape, bool)
    b[:-1] |= labels[:-1] != labels[1:]
    b[:, :-1] |= labels[:, :-1] != labels[:, 1:]
    return b


def draw(a) -> None:
    import sys
    from PIL import Image
    from scipy import ndimage as ndi
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import common as C
    data, out = Path(a.data), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    meta = {}
    # -- training data: real (item 01) --------------------------------------------------------------------------
    t01 = data / "01_fig4b_training_examples"
    for k, name in ((1, "allen_ish"), (2, "allen_conn")):
        img = np.asarray(Image.open(t01 / f"tile{k:02d}_image.png").convert("L"))
        d = np.load(t01 / f"tile{k:02d}_coords.npz")
        m = d["mask"]
        sl = _crop(m)
        _png(out / f"t_{name}.png", _grey(img)[sl])
        if k == 1:                       # the training target: per 100-um cell (4 px), as stored
            cell = np.full((128, 128), np.nan)
            ap = d["ap"]
            for i in range(128):
                for j in range(128):
                    blk = ap[4 * i:4 * i + 4, 4 * j:4 * j + 4]
                    if np.isfinite(blk).mean() >= 0.5:
                        cell[i, j] = np.nanmean(blk)
            cm = np.isfinite(cell)
            big = np.kron(np.nan_to_num(cell), np.ones((4, 4)))
            bm = np.kron(cm, np.ones((4, 4), bool))
            lo = np.nanpercentile(cell, 1), np.nanpercentile(cell, 99)
            _png(out / "t_allen_target_ap.png", _cmap("turbo", big, *lo, bm)[sl])
            # all three coordinates as one colour, as Fig. 1a's step 4 (ML red, DV green, AP blue; atlas extent)
            cc = []
            for key, span in (("ml", 11400.0), ("dv", 8000.0), ("ap", 13200.0)):
                v = d[key]
                cv_ = np.full((128, 128), np.nan)
                for i in range(128):
                    for j in range(128):
                        blk = v[4 * i:4 * i + 4, 4 * j:4 * j + 4]
                        if np.isfinite(blk).mean() >= 0.5:
                            cv_[i, j] = np.nanmean(blk)
                cc.append(np.kron(np.nan_to_num(cv_) / span, np.ones((4, 4))))
            rgb = np.clip(np.dstack(cc), 0, 1)
            rgb = (rgb - rgb[bm].min(0)) / np.maximum(rgb[bm].max(0) - rgb[bm].min(0), 1e-6)
            _png(out / "t_allen_target_rgb.png", np.dstack([np.clip(rgb, 0, 1), bm.astype(float)])[sl])
    # -- training data: synthetic (item 04, tile05 and its render-only twin) ------------------------------------
    t04 = data / "04_edfig11_synthetic_gallery"
    for name, base in (("t_synth_render", t04 / "render_only"), ("t_synth_damaged", t04)):
        img = np.asarray(Image.open(base / "tile05_image.png").convert("L"))
        d = np.load(base / "tile05_coords.npz")
        sl = _crop(d["mask"], pad=10)
        _png(out / f"{name}.png", _grey(img)[sl])
    sl, info = _coords("t_synth_lab", t04 / "tile05_coords.npz", out)
    d = np.load(t04 / "tile05_coords.npz")
    _png(out / "t_synth_lab_mask.png", np.dstack([np.ones(d["mask"].shape)] * 3 + [d["mask"].astype(float)])[sl])
    meta["synth"] = info
    # the cut through the atlas: sagittal Nissl near the midline, with the section's plane (fit to its exact points)
    nissl = np.load(Path(a.atlas) / "nissl_25.npy").astype(np.float32)           # (AP, DV, ML) at 25 um
    r = np.load(t04 / "render_only" / "tile05_coords.npz")
    m = r["mask"] & np.isfinite(r["ap"])
    P3 = np.column_stack([r["ap"][m], r["dv"][m], r["ml"][m]])
    near = np.abs(P3[:, 2] - 5700.0 - 1000.0) < 300                              # a parasagittal band, ML +1 mm
    coef = np.polyfit(P3[near, 1], P3[near, 0], 1)                               # AP = c0 * DV + c1 along the cut
    ml_i = int(round((5700.0 + 1000.0) / 25))
    sag = nissl[:, :, ml_i].T                                                     # (DV, AP)
    g = sag / np.percentile(sag[sag > 0], 99.5)
    rgba = np.dstack([np.clip(g, 0, 1)] * 3 + [np.ones_like(g)])
    rgba[..., :3] = 1 - rgba[..., :3] * 0.85                                       # dark cells on white, like a stain
    dv = np.arange(sag.shape[0]) * 25.0
    ap_line = np.polyval(coef, dv) / 25.0
    inb = ndi.binary_fill_holes(ndi.gaussian_filter(sag, 2) > 0.05 * sag.max())
    for i, x in enumerate(ap_line):
        xi = int(round(x))
        if 0 <= xi < sag.shape[1] - 2 and inb[i, max(xi - 1, 0):xi + 2].any():
            rgba[i, xi - 1:xi + 2, :3] = [0.84, 0.15, 0.16]
    _png(out / "t_atlas_sagittal.png", rgba)
    meta["atlas_cut"] = {"ml_um_from_midline": 1000, "ap_at_dv": coef.tolist(),
                         "plane_ap_um": 5058.0, "dv_tilt_deg": 9.72, "ml_tilt_deg": 0.02}
    # -- placement: DEPTH's reading of the four-piece image (reading.npz from the read phase) ------------------
    rd = np.load(Path(a.reading) / "reading.npz")
    img = rd["image"].astype(float)
    h, w = img.shape
    cells = rd["cells"]
    _png(out / "p_input.png", _grey(img))
    cv = rd["canvas"]
    cv = cv[0] if cv.ndim == 3 else cv
    csl = _crop(cv > np.percentile(cv, 60), pad=12)
    _png(out / "p_canvas.png", _grey(cv)[csl])
    big = lambda z: np.kron(z, np.ones((4, 4)))                                  # noqa: E731  cell -> canvas px
    bm = big(cells.astype(float)) > 0.5
    ccf = rd["ccf"]
    ap = big(ccf[0])
    lo = np.percentile(ccf[0][cells], 1), np.percentile(ccf[0][cells], 99)
    _png(out / "p_ap.png", _cmap("turbo", ap, *lo, bm)[csl])
    _png(out / "p_dv.png", _cmap("turbo", big(ccf[1]), ccf[1][cells].min(), ccf[1][cells].max(), bm)[csl])
    _png(out / "p_ml.png", _cmap("RdBu_r", big(ccf[2]) - 5700.0, -4500, 4500, bm)[csl])
    b = np.exp(np.clip(rd["log_b"], 1, 9))
    _png(out / "p_b.png", _cmap("magma_r", big(b), 50, 700, bm)[csl])
    _png(out / "p_side.png", _cmap("RdBu_r", big(1 / (1 + np.exp(-rd["side"]))), 0, 1, bm)[csl])
    pcs = big(rd["pieces"].astype(float))
    cols = np.array([[0.27, 0.51, 0.71], [0.93, 0.55, 0.20], [0.40, 0.65, 0.33], [0.62, 0.42, 0.75],
                     [0.80, 0.35, 0.40], [0.55, 0.55, 0.55]])
    rgba = np.zeros(pcs.shape + (4,))
    for k in range(int(rd["pieces"].max()) + 1):
        rgba[pcs == k] = [*cols[k % len(cols)], 1.0]
    _png(out / "p_pieces.png", rgba[csl])
    meta["placement"] = {"pieces": int(rd["pieces"].max()) + 1, "unsure": rd["unsure"].tolist(),
                         "placed_by_outline": rd["by_outline"].tolist(), "piece_cells": rd["piece_cells"].tolist(),
                         "ap_range_um": [float(lo[0]), float(lo[1])]}
    # atlas regions each placement puts on the image: per piece (pixels of that piece) vs one placement for all
    ann = np.load(Path(a.atlas) / "annotation_25.npy")
    s = max(1, max(h, w) // 700)
    ys, xs = np.mgrid[0:h:s, 0:w:s]
    xy = np.column_stack([xs.ravel() + 0.5, ys.ravel() + 0.5])
    tissue = _crop_mask(img[::s, ::s])

    def labels_of(anch):
        p = np.round(C.anchoring_ccf(anch, w, h, xy) / 25.0).astype(int)
        ok = np.all((p >= 0) & (p < np.array(ann.shape)), axis=1)
        lab = np.zeros(len(p), np.int64)
        lab[ok] = ann[p[ok, 0], p[ok, 1], p[ok, 2]]
        return lab.reshape(ys.shape)
    # each image pixel's piece: its canvas cell through DEPTH's own image -> canvas map
    M = rd["M"]
    cxy = np.column_stack([xy, np.ones(len(xy))]) @ M[:2].T
    ci = np.clip((cxy // 4).astype(int), 0, cells.shape[0] - 1)
    pix_piece = rd["pieces"][ci[:, 1], ci[:, 0]].reshape(ys.shape)
    pix_piece = np.where(tissue, pix_piece, -1)
    per = np.zeros(ys.shape, np.int64)
    for k in range(len(rd["piece_anch"])):
        L = labels_of(rd["piece_anch"][k])
        per[pix_piece == k] = L[pix_piece == k]
    meta["placement"]["tissue_px_without_piece"] = float(((pix_piece < 0) & tissue).sum() / tissue.sum())
    for name, L in (("p_place_pieces", per), ("p_place_whole", labels_of(rd["whole"]))):
        rgba = _grey(img[::s, ::s], invert=False)
        edge = _outline(L) & ndi.binary_dilation(tissue, iterations=3)
        rgba[edge, :3] = [0.85, 0.65, 0.05]
        _png(out / f"{name}.png", rgba)
    (out / "assets.json").write_text(json.dumps(meta, indent=1))
    print("wrote", sorted(p.name for p in out.glob("*.png")))


def _crop_mask(g):
    """Tissue of a brightfield benchmark image (dark on white), as tools/gt_check.tissue_points."""
    from scipy import ndimage as ndi
    from skimage.filters import threshold_otsu
    s = ndi.gaussian_filter(g.astype(float), 2)
    m = s < threshold_otsu(s)
    return ndi.binary_fill_holes(ndi.binary_opening(m, iterations=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("phase", choices=["read", "draw"])
    ap.add_argument("--dmg")
    ap.add_argument("--runs")
    ap.add_argument("--data")
    ap.add_argument("--atlas")
    ap.add_argument("--reading", help="folder with reading.npz (draw); default --out")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    a.reading = a.reading or a.out
    read(a) if a.phase == "read" else draw(a)


if __name__ == "__main__":
    main()
