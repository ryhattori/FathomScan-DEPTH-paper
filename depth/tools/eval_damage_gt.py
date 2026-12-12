"""Damage-robustness benchmark on DeepSlice's ground truth: every GT image is damaged the way sections come off a slide,
with exact labels (each output pixel remembers its source pixel, whose CCF point the experts' mean anchoring gives),
then placed by each model; every piece's own plane fit is scored on its own pixels.

Damage types (one fixed random draw per image and type, the same for every model):
  intact          the image as given
  midline_split   the two hemispheres apart, each turned / moved / possibly mirrored on its own
  four_piece      frontal-style: cortex halves + olfactory halves apart (sections with olfactory tissue; else midline)
  one_hemisphere  only one half on the slide
  fragment        only a wedge of 30-60 % of the tissue
  tears_holes     tears and holes, nothing moved
  combined        midline split + tears + holes
Mirrored pieces are read face-up by design: scored after reflecting ML (FathomScan's face-down call assumed right).
Per section: median error (um) over its tissue pixels; per model and type: median / mean / p90 over sections.

    python tools/eval_damage_gt.py --ckpt name=a.pt name2=b.pt --gt .../deepslice_gt --atlas .../atlas --out .../damage.csv
"""
from __future__ import annotations

import argparse
import math
import sys
import zlib
from pathlib import Path

import cv2
import numpy as np
import torch
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from secreg import fit as FT  # noqa: E402
from secreg import geometry as G  # noqa: E402
from secreg import quicknii_io as Q  # noqa: E402
from secreg import samples as SM  # noqa: E402
from secreg.model import CoordNet  # noqa: E402
from tools import eval_deepslice_gt as E  # noqa: E402
from tools.gt_check import SERIES, load_grey  # noqa: E402

TYPES = ["intact", "midline_split", "four_piece", "one_hemisphere", "fragment", "tears_holes", "combined"]


def tissue_mask_bf(img):
    g = ndi.gaussian_filter(img.astype(float), 2)
    from skimage.filters import threshold_otsu
    m = g < threshold_otsu(g)
    m = ndi.binary_fill_holes(ndi.binary_opening(m, iterations=2))
    return m


def smooth_noise(rng, h, w, cells):
    c = rng.standard_normal((cells + 1, cells + 1)).astype(np.float32)
    return cv2.resize(c, (w, h), interpolation=cv2.INTER_CUBIC)


def damage(img, ccf, tis, olf, kind, rng):
    """img (h, w) grey brightfield; ccf (h, w, 3) GT CCF um; tis tissue mask; olf olfactory mask.
    Returns the damaged image, its source map (H, W, 2) int (-1 = background), and per-pixel piece id + mirror flags."""
    h, w = img.shape
    bgv = float(np.median(np.concatenate([img[:4].ravel(), img[-4:].ravel(), img[:, :4].ravel(), img[:, -4:].ravel()])))
    if kind == "intact":                                  # the image as given
        yy, xx = np.mgrid[0:h, 0:w]
        return img.astype(np.float32), np.stack([xx, yy], -1).astype(np.int32), np.where(tis, 0, -1).astype(np.int16), [False]
    right = ccf[..., 2] < SM.ML_MID_UM
    keep = tis.copy()
    if kind in ("tears_holes", "combined"):
        for _ in range(int(rng.integers(1, 3))):
            f = smooth_noise(rng, h, w, int(rng.integers(3, 7)))
            keep &= ~(np.abs(f - rng.uniform(-0.5, 0.5)) < rng.uniform(0.02, 0.05))
        for _ in range(int(rng.integers(1, 4))):
            f = smooth_noise(rng, h, w, int(rng.integers(8, 20)))
            keep &= ~(f > rng.uniform(2.0, 2.6))
    if kind == "one_hemisphere":
        keep &= right if rng.random() < 0.5 else ~right
    if kind == "fragment":
        ys, xs = np.nonzero(tis)
        c = np.array([xs.mean(), ys.mean()])
        a0 = rng.uniform(0, 2 * math.pi)
        span = rng.uniform(0.3, 0.6) * 2 * math.pi
        yy, xx = np.mgrid[0:h, 0:w]
        ang = (np.arctan2(yy - c[1], xx - c[0]) - a0) % (2 * math.pi)
        keep &= ang < span
    if keep.sum() < 0.1 * max(1, tis.sum()):          # a draw that left almost nothing: keep the tissue
        keep = tis.copy()
    regions = [keep]
    if kind in ("midline_split", "combined"):
        regions = [keep & right, keep & ~right]
    if kind == "four_piece":
        if olf[keep].mean() > 0.08 and (~olf[keep]).mean() > 0.08:
            regions = [keep & olf & right, keep & olf & ~right, keep & ~olf & right, keep & ~olf & ~right]
        else:
            regions = [keep & right, keep & ~right]
    regions = [ndi.binary_opening(r, iterations=2) for r in regions]
    regions = [r for r in regions if r.sum() > 0.03 * max(1, tis.sum())] or [keep]
    moved = len(regions) > 1
    # output canvas: generous margin; pieces placed one by one, pushed apart until clear (never overlapping)
    pad = int(0.6 * max(h, w))
    H, W = h + 2 * pad, w + 2 * pad
    src = np.full((H, W, 2), -1, np.int32)
    out = np.full((H, W), bgv, np.float32)
    pid = np.full((H, W), -1, np.int16)
    mirrors = []
    occupied = np.zeros((H, W), bool)
    cen_all = np.array(np.nonzero(keep)[::-1], float).mean(1)
    for k, r in enumerate(regions):
        ys, xs = np.nonzero(r)
        c = np.array([xs.mean(), ys.mean()])
        th = math.radians(rng.uniform(-180, 180) if rng.random() < 0.3 else rng.normal(0, 20)) if moved else 0.0
        mir = bool(moved and rng.random() < 0.4)
        R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
        if mir:
            R = R @ np.diag([-1.0, 1.0])
        away = c - cen_all
        away = away / (np.linalg.norm(away) + 1e-6) if np.linalg.norm(away) > 1 else rng.normal(0, 1, 2)
        away /= np.linalg.norm(away) + 1e-9
        d = away * (rng.uniform(10, 60) if moved else 0.0)
        for _ in range(40):
            p = (np.column_stack([xs, ys]) - c) @ R.T + c + d + pad                    # forward map of the piece
            pi = np.round(p).astype(int)
            ok = (pi[:, 0] >= 0) & (pi[:, 0] < W) & (pi[:, 1] >= 0) & (pi[:, 1] < H)
            if not moved or not occupied[pi[ok, 1], pi[ok, 0]].any():
                break
            d = d + away * 25
        # backward fill (no holes from rounding): every output pixel of the piece's footprint looks up its source
        foot = np.zeros((H, W), bool)
        foot[pi[ok, 1], pi[ok, 0]] = True
        foot = ndi.binary_closing(foot, iterations=1) & ~occupied
        oy, ox = np.nonzero(foot)
        q = (np.column_stack([ox, oy]) - pad - d - c) @ np.linalg.inv(R).T + c
        qi = np.round(q).astype(int)
        inside = (qi[:, 0] >= 0) & (qi[:, 0] < w) & (qi[:, 1] >= 0) & (qi[:, 1] < h)
        qi, ox, oy = qi[inside], ox[inside], oy[inside]
        good = r[qi[:, 1], qi[:, 0]]
        qi, ox, oy = qi[good], ox[good], oy[good]
        out[oy, ox] = img[qi[:, 1], qi[:, 0]]
        src[oy, ox] = qi
        pid[oy, ox] = k
        occupied[oy, ox] = True
        mirrors.append(mir)
    ys, xs = np.nonzero(pid >= 0)
    y0, y1, x0, x1 = max(0, ys.min() - 20), min(H, ys.max() + 21), max(0, xs.min() - 20), min(W, xs.max() + 21)
    return out[y0:y1, x0:x1], src[y0:y1, x0:x1], pid[y0:y1, x0:x1], mirrors


def place_pieces(models, img_u8, dev, qx, qy):
    """The research pipeline (label-free scale, upright) -> predicted CCF um (N, 3) at image pixels (qx, qy), each
    from the plane fit of the piece it falls in (nearest piece)."""
    g = E.to_fluor(img_u8)
    E.place(models, g, dev)
    p, Minv = E.place.last["pred"], E.place.last["Minv"]
    fits = FT.fit_prediction(p["ccf"], p["log_b"], p["tissue"], pieces=True)
    n = p["ccf"].shape[-1]
    lab = np.zeros((n, n), np.int32)
    for k, (_, cm) in enumerate(fits):
        lab[cm & (lab == 0)] = k + 1
    if (lab > 0).any():
        _, (iy, ix) = ndi.distance_transform_edt(lab == 0, return_indices=True)
        lab = lab[iy, ix]
    xy = np.column_stack([qx + 0.5, qy + 0.5])
    cxy = xy @ Minv[:2, :2].T + Minv[:2, 2]
    ci = np.clip((cxy / SM.STRIDE).astype(int), 0, n - 1)
    piece = lab[ci[:, 1], ci[:, 0]] - 1
    out = np.full((len(xy), 3), np.nan)
    for k, (A, _) in enumerate(fits):
        sel = piece == k
        out[sel] = np.column_stack([cxy[sel], np.ones(sel.sum())]) @ A
    return out


def main() -> None:
    import pandas as pd
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", nargs="*", default=[], help="name=checkpoint")
    ap.add_argument("--dump", default=None, help="also write every damaged image (+ its scoring pixels) here, one "
                                                 "folder per damage type - for other tools (DeepSlice)")
    ap.add_argument("--gt", required=True)
    ap.add_argument("--atlas", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--work-px", type=int, default=1200, help="long side the GT images are reduced to")
    ap.add_argument("--max-images", type=int, default=100000, help="per series (smoke tests)")
    ap.add_argument("--qc", default=None, help="write a gallery of damaged images with their truth outlines here")
    a = ap.parse_args()
    dev = torch.device("cuda")
    E.UPRIGHT = True
    models = {}
    for spec in a.ckpt:
        name, path = spec.split("=", 1)
        ck = torch.load(path, map_location="cpu", weights_only=False)
        m = CoordNet(ck["backbone"], pretrained=False).to(dev).to(memory_format=torch.channels_last).eval()
        m.load_state_dict(ck["model"])
        models[name] = m
    ann = np.load(Path(a.atlas) / "annotation_25.npy")
    from secreg.synth import Atlas
    at = Atlas(a.atlas, device="cpu")
    olf_ids = set().union(*(at.desc.get(x, set()) for x in ("MOB", "AOB", "onl", "AON", "TT", "DP", "lotg", "aco")))
    olf_lut = np.isin(np.arange(int(ann.max()) + 1), sorted(i for i in olf_ids if i <= ann.max()))
    gt = Path(a.gt)
    ops = gt / "Human_Operator_Alignments" / "Operator_Alignments"
    rows, qc = [], []
    for series, (op_stem, _) in SERIES.items():
        e1, e2 = Q.read_csv(ops / "Expert_1" / f"{op_stem}.csv"), Q.read_csv(ops / "Expert_2" / f"{op_stem}.csv")
        for j, ip in enumerate(sorted(p for p in (gt / series).rglob("*") if p.suffix.lower() in (".png", ".jpg", ".jpeg"))):
            if ip.stem not in e1 or ip.stem not in e2 or j >= a.max_images:
                continue
            img0 = load_grey(ip)
            h0, w0 = img0.shape
            f = min(1.0, a.work_px / max(h0, w0))
            img = cv2.resize(img0, (max(1, round(w0 * f)), max(1, round(h0 * f))), interpolation=cv2.INTER_AREA) if f < 1 else img0
            h, w = img.shape
            ref = (e1[ip.stem] + e2[ip.stem]) / 2
            ys, xs = np.mgrid[0:h, 0:w]
            xy = np.column_stack([xs.ravel() + 0.5, ys.ravel() + 0.5])
            ccf = G.qn_to_ccf(G.anchoring_points(ref, w, h, xy)).reshape(h, w, 3)
            labv = G.sample_volume(ann, 25.0, ccf.reshape(-1, 3), order=0).reshape(h, w).astype(np.int64)
            # tissue support: inside the brain by the experts' placement (faint stains defeat an image mask) or the
            # image's own tissue mask
            tis = ndi.binary_dilation(labv > 0, iterations=3) | tissue_mask_bf(img)
            olf = olf_lut[np.clip(labv, 0, len(olf_lut) - 1)] & (labv > 0)
            for t, kind in enumerate(TYPES):
                rng = np.random.default_rng([zlib.crc32(ip.stem.encode()), t])
                dimg, src, pid, mirrors = damage(img, ccf, tis, olf, kind, rng)
                dimg_u8 = np.clip(dimg, 0, 255).astype(np.uint8)
                valid = src[..., 0] >= 0
                valid[valid] = labv[src[valid][:, 1], src[valid][:, 0]] > 0                 # score inside the brain
                vy, vx = np.nonzero(valid)
                sel = (np.arange(len(vy)) % 4) == 0                                     # every 4th pixel
                vy, vx = vy[sel], vx[sel]
                truth = ccf[src[vy, vx, 1], src[vy, vx, 0]]
                mir = np.array(mirrors)[pid[vy, vx]] if len(mirrors) else np.zeros(len(vy), bool)
                if a.dump:
                    from PIL import Image
                    dd = Path(a.dump) / kind
                    dd.mkdir(parents=True, exist_ok=True)
                    nm = f"{series}__{ip.stem}"
                    Image.fromarray(dimg_u8).save(dd / f"{nm}.png")
                    np.savez_compressed(dd / f"{nm}.npz", vy=vy.astype(np.int32), vx=vx.astype(np.int32),
                                        truth=truth.astype(np.float32), mir=mir, wh=np.array(dimg_u8.shape[::-1]))
                if a.qc and len(qc) < 2 * len(TYPES):
                    tl = np.zeros(valid.shape, np.int64)
                    tl[valid] = labv[src[valid][:, 1], src[valid][:, 0]]
                    qc.append((kind, dimg_u8, tl, mirrors))
                for name, m in models.items():
                    pred = place_pieces([m], dimg_u8, dev, vx, vy)
                    pq = G.ccf_to_qn(pred)
                    pq[mir, 0] = 456.0 - pq[mir, 0]                                     # face-up reading of a mirrored piece
                    pred = G.qn_to_ccf(pq)
                    err = np.linalg.norm(pred - truth, axis=1)
                    err = np.where(np.isnan(err), 5000.0, err)                         # unplaced pixels: a large error
                    rows.append({"series": series, "image": ip.stem, "type": kind, "model": name,
                                 "pieces": int(pid.max()) + 1, "mirrored_frac": float(mir.mean()) if len(mir) else 0.0,
                                 "med_um": float(np.median(err)),
                                 "med_um_unmirrored": float(np.median(err[~mir])) if (~mir).any() else np.nan})
            print(series, ip.stem, "done", flush=True)
    if a.qc and qc:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from skimage.segmentation import find_boundaries
        fig, axs = plt.subplots(2, len(TYPES), figsize=(4 * len(TYPES), 8))
        for ax, (kind, im, tl, mirrors) in zip(axs.flat, qc):
            rgb = np.dstack([im / 255.0] * 3)
            rgb[find_boundaries(tl, mode="inner") & (tl > 0)] = [1, 0.2, 0.2]
            ax.imshow(rgb)
            ax.set_title(f"{kind} (mirrored: {sum(mirrors)}/{len(mirrors)})", fontsize=9)
            ax.axis("off")
        fig.tight_layout()
        fig.savefig(a.qc, dpi=60)
    df = pd.DataFrame(rows)
    df.to_csv(a.out, index=False)
    g = df.groupby(["type", "model"], sort=False).med_um
    tab = pd.DataFrame({"median": g.median(), "mean": g.mean(), "p90": g.quantile(0.9)}).round(0)
    pd.set_option("display.width", 200)
    print(tab.unstack("model").reindex(TYPES).to_string())


if __name__ == "__main__":
    main()
