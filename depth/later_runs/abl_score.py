"""item 22: the ablation runs scored next to the released network, all three the same way.

Every model is a weight average of its run's steps 20k-60k (the released rule), placed by the research pipeline at
repo commit 206b628 in torch (tools/eval_deepslice_gt.place: label-free pixel size, upright turn), one image at a time,
no series step:
  --what gt       DeepSlice's ground truth, per section against the experts' mean (the error of eq. (7))
  --what damage   the damage benchmark (tools/eval_damage_gt.damage, the benchmark's seeds): per piece (each pixel
                  through the fit of the piece it lies in) and per image (one fit over all tissue cells)
The single-plane model's map is a plane by construction, so both of its fits return the head's own placement
(after the pipeline's shear-free and face-up conventions).

    python abl_score.py --models released=.../curve_d3t_rim/swa.pt abl_nodamage=.../swa.pt --out .../item22
"""
from __future__ import annotations

import argparse
import sys
import zlib
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
import torch
from scipy import ndimage as ndi

ROOT = Path("<root>")
CODE = ROOT / "work/abl12/code"
sys.path.insert(0, str(CODE))
sys.path.insert(0, str(CODE / "package"))
from secreg import fit as FT  # noqa: E402
from secreg import geometry as G  # noqa: E402
from secreg import quicknii_io as Q  # noqa: E402
from secreg import samples as SM  # noqa: E402
from secreg.model import CoordNet, OnePlaneNet  # noqa: E402
from tools import eval_damage_gt as D  # noqa: E402
from tools import eval_deepslice_gt as E  # noqa: E402
from tools.gt_check import SERIES, load_grey, tissue_points  # noqa: E402


def load_model(path, dev):
    ck = torch.load(path, map_location="cpu", weights_only=False)
    one = any(k.startswith("plane.") for k in ck["model"])
    m = (OnePlaneNet if one else CoordNet)(ck["backbone"], pretrained=False)
    m.load_state_dict(ck["model"])
    return m.to(dev).to(memory_format=torch.channels_last).eval()


def images(gt, max_images):
    ops = gt / "Human_Operator_Alignments" / "Operator_Alignments"
    for series, (op_stem, _) in SERIES.items():
        e1, e2 = Q.read_csv(ops / "Expert_1" / f"{op_stem}.csv"), Q.read_csv(ops / "Expert_2" / f"{op_stem}.csv")
        for j, ip in enumerate(sorted(p for p in (gt / series).rglob("*") if p.suffix.lower() in (".png", ".jpg", ".jpeg"))):
            if ip.stem not in e1 or ip.stem not in e2 or j >= max_images:
                continue
            yield series, ip, (e1[ip.stem] + e2[ip.stem]) / 2


def run_gt(models, dev, out, max_images):
    rows = []
    gt = ROOT / "data/deepslice_gt"
    for series, ip, ref in images(gt, max_images):
        img = load_grey(ip)
        h, w = img.shape
        xy = tissue_points(img)
        row = {"series_id": series, "section_id": ip.stem, "ref_ap_um": G.plane_angles(ref)["ap_um"]}
        for name, m in models.items():
            anch, hist = E.place([m], E.to_fluor(img), dev)
            e = G.point_errors_um(anch, ref, w, h, xy)
            row[f"err_{name}"] = float(np.median(e))
            row[f"px_um_{name}"] = float(hist[-1])
        rows.append(row)
        if len(rows) % 50 == 0:
            print("gt", len(rows), flush=True)
    df = pd.DataFrame(rows)
    df.round(2).to_csv(out / "per_section_errors_ablations.csv", index=False)
    s = []
    for name in models:
        c = df[f"err_{name}"]
        s.append({"run": name, "brain": "all", "median": c.median(), "mean": c.mean(), "p90": c.quantile(0.9), "n": len(c)})
        for b, d in df.groupby("series_id"):
            c = d[f"err_{name}"]
            s.append({"run": name, "brain": b, "median": c.median(), "mean": c.mean(), "p90": c.quantile(0.9), "n": len(c)})
    pd.DataFrame(s).round(1).to_csv(out / "gt_summary_ablations.csv", index=False)
    print(pd.DataFrame(s)[lambda x: x.brain == "all"].round(1).to_string(), flush=True)


def place_both(model, img_u8, dev, qx, qy):
    """Predicted CCF um at image pixels (qx, qy): through the fit of the piece each lies in, and through one fit."""
    E.place([model], E.to_fluor(img_u8), dev)
    p, Minv = E.place.last["pred"], E.place.last["Minv"]
    xy = np.column_stack([qx + 0.5, qy + 0.5])
    cxy = xy @ Minv[:2, :2].T + Minv[:2, 2]
    X = np.column_stack([cxy, np.ones(len(cxy))])
    fits = FT.fit_prediction(p["ccf"], p["log_b"], p["tissue"], pieces=True)
    n = p["ccf"].shape[-1]
    lab = np.zeros((n, n), np.int32)
    for k, (_, cm) in enumerate(fits):
        lab[cm & (lab == 0)] = k + 1
    if (lab > 0).any():
        _, (iy, ix) = ndi.distance_transform_edt(lab == 0, return_indices=True)
        lab = lab[iy, ix]
    ci = np.clip((cxy / SM.STRIDE).astype(int), 0, n - 1)
    piece = lab[ci[:, 1], ci[:, 0]] - 1
    per_piece = np.full((len(xy), 3), np.nan)
    for k, (A, _) in enumerate(fits):
        sel = piece == k
        per_piece[sel] = X[sel] @ A
    A1 = FT.fit_prediction(p["ccf"], p["log_b"], p["tissue"], pieces=False)[0][0]
    return per_piece, X @ A1, len(fits)


def run_damage(models, dev, out, max_images):
    atlas_dir = ROOT / "data/atlas"
    ann = np.load(atlas_dir / "annotation_25.npy")
    from secreg.synth import Atlas
    at = Atlas(atlas_dir, device="cpu")
    olf_ids = set().union(*(at.desc.get(x, set()) for x in ("MOB", "AOB", "onl", "AON", "TT", "DP", "lotg", "aco")))
    olf_lut = np.isin(np.arange(int(ann.max()) + 1), sorted(i for i in olf_ids if i <= ann.max()))
    rows = []
    for series, ip, ref in images(ROOT / "data/deepslice_gt", max_images):
        img0 = load_grey(ip)
        h0, w0 = img0.shape
        f = min(1.0, 1200 / max(h0, w0))
        img = cv2.resize(img0, (max(1, round(w0 * f)), max(1, round(h0 * f))), interpolation=cv2.INTER_AREA) if f < 1 else img0
        h, w = img.shape
        ys, xs = np.mgrid[0:h, 0:w]
        xy = np.column_stack([xs.ravel() + 0.5, ys.ravel() + 0.5])
        ccf = G.qn_to_ccf(G.anchoring_points(ref, w, h, xy)).reshape(h, w, 3)
        labv = G.sample_volume(ann, 25.0, ccf.reshape(-1, 3), order=0).reshape(h, w).astype(np.int64)
        tis = ndi.binary_dilation(labv > 0, iterations=3) | D.tissue_mask_bf(img)
        olf = olf_lut[np.clip(labv, 0, len(olf_lut) - 1)] & (labv > 0)
        for t, kind in enumerate(D.TYPES):
            rng = np.random.default_rng([zlib.crc32(ip.stem.encode()), t])
            dimg, src, pid, mirrors = D.damage(img, ccf, tis, olf, kind, rng)
            dimg_u8 = np.clip(dimg, 0, 255).astype(np.uint8)
            valid = src[..., 0] >= 0
            valid[valid] = labv[src[valid][:, 1], src[valid][:, 0]] > 0
            vy, vx = np.nonzero(valid)
            sel = (np.arange(len(vy)) % 4) == 0
            vy, vx = vy[sel], vx[sel]
            truth = ccf[src[vy, vx, 1], src[vy, vx, 0]]
            mir = np.array(mirrors)[pid[vy, vx]] if len(mirrors) else np.zeros(len(vy), bool)
            row = {"series": series, "image": ip.stem, "type": kind, "pieces_true": int(pid.max()) + 1,
                   "mirrored_frac": float(mir.mean()) if len(mir) else 0.0}
            for name, m in models.items():
                pp, whole, nfit = place_both(m, dimg_u8, dev, vx, vy)
                for tag, pred in (("pieces", pp), ("whole", whole)):
                    pq = G.ccf_to_qn(pred)
                    pq[mir, 0] = 456.0 - pq[mir, 0]                    # the face-up reading of a mirrored piece
                    err = np.linalg.norm(G.qn_to_ccf(pq) - truth, axis=1)
                    err = np.where(np.isnan(err), 5000.0, err)         # unplaced pixels: 5 mm, as the benchmark
                    row[f"err_{name}_{tag}"] = float(np.median(err))
                row[f"pieces_found_{name}"] = nfit
            rows.append(row)
        if len(rows) % 350 == 0:
            print("damage", len(rows) // 7, "images", flush=True)
    df = pd.DataFrame(rows)
    df.round(2).to_csv(out / "damage_per_image_ablations.csv", index=False)
    cols = [c for c in df.columns if c.startswith("err_")]
    s = []
    for kind in D.TYPES:
        d = df[df.type == kind]
        for c in cols:
            s.append({"type": kind, "column": c, "median": d[c].median(), "mean": d[c].mean(), "p90": d[c].quantile(0.9),
                      "n": len(d)})
    sm = pd.DataFrame(s).round(1)
    sm.to_csv(out / "damage_summary_by_type_ablations.csv", index=False)
    print(sm.pivot(index="type", columns="column", values="median").reindex(D.TYPES).to_string(), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", nargs="+", required=True, help="name=checkpoint")
    ap.add_argument("--what", nargs="+", default=["gt", "damage"])
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-images", type=int, default=100000)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    dev = torch.device("cuda")
    E.UPRIGHT = True
    models = {s.split("=", 1)[0]: load_model(s.split("=", 1)[1], dev) for s in a.models}
    if "gt" in a.what:
        run_gt(models, dev, out, a.max_images)
    if "damage" in a.what:
        run_damage(models, dev, out, a.max_images)
    print("done", flush=True)


if __name__ == "__main__":
    main()
