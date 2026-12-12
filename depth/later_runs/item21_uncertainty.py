"""item 21: does the network's predicted error scale b track its actual coordinate error?

Read-only on the released coordinate network (runs/curve_d3t_rim/swa.pt, the weight average that DEPTH ships),
run in torch in the training environment with the research pipeline at repo commit 206b628.

  --what allen    per cell on the Allen test shards (canvas samples, exact labels, no test-time augmentation)
  --what damage   per cell on the damage benchmark (tools/eval_damage_gt.damage, same seeds), truth from the experts' mean
  --what gt       per section on DeepSlice's ground truth: mean / median b over the section's tissue cells

    python item21_uncertainty.py --what allen damage gt --out E:/.../work/abl12/item21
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
from secreg import geometry as G  # noqa: E402
from secreg import quicknii_io as Q  # noqa: E402
from secreg import samples as SM  # noqa: E402
from secreg.model import CoordNet  # noqa: E402

MAX_CELLS = 2_000_000


def load_model(path, dev):
    ck = torch.load(path, map_location="cpu", weights_only=False)
    m = CoordNet(ck["backbone"], pretrained=False).to(dev).to(memory_format=torch.channels_last).eval()
    m.load_state_dict(ck["model"])
    return m


def subsample(d: dict, rng) -> tuple[dict, int]:
    n = len(d["b"])
    if n <= MAX_CELLS:
        return d, n
    k = np.sort(rng.choice(n, MAX_CELLS, replace=False))
    return {key: v[k] for key, v in d.items()}, n


def allen(model, dev, out: Path):
    from secreg.allen_clean import clean
    from secreg.synth import Atlas
    paths = sorted((ROOT / "data/allen_canvas_v1").glob("allen_test_*.npz"))
    d = SM.load_shards(paths)
    co = SM.canonical_face_up(d["coords"])
    ti = d["tissue"]
    # the trainer's label cleaning (--clean-allen 0.25): background cells unlabelled; mis-registered sections flagged
    keep, outside, _ = clean(co, ti, Atlas(ROOT / "data/atlas", device="cuda"), max_outside=0.25)
    bs, es, ids = [], [], []
    rows = []
    with torch.no_grad():
        for i in range(0, len(co), 32):
            img = torch.from_numpy(d["image"][i:i + 32]).to(dev)
            x = (img.float()[:, None] / 255.0 - 0.25) / 0.25
            with torch.autocast("cuda", dtype=torch.bfloat16):
                p = model(x.contiguous(memory_format=torch.channels_last))
            pc = p["ccf"].float().cpu().numpy()
            pb = np.exp(np.clip(p["log_b"].float().cpu().numpy(), 1, 9))
            for j in range(len(pc)):
                k = i + j
                v = co[k, 0] != SM.INVALID
                e = np.linalg.norm(pc[j] - co[k].astype(np.float32), axis=0)[v]
                m = d["meta"][k]
                rows.append({"image_id": k, "section_image_id": m.get("section_image_id"), "product": m.get("product"),
                             "specimen_id": m.get("specimen_id"), "ap_um": m.get("ap_um"), "n_cells": int(v.sum()),
                             "kept_by_label_cleaning": bool(keep[k]), "outside_share": float(outside[k]),
                             "median_b": float(np.median(pb[j][v])) if v.any() else np.nan,
                             "mean_b": float(pb[j][v].mean()) if v.any() else np.nan,
                             "median_err": float(np.median(e)) if v.any() else np.nan})
                if keep[k]:
                    bs.append(pb[j][v])
                    es.append(e)
                    ids.append(np.full(int(v.sum()), k, np.int32))
    pd.DataFrame(rows).to_csv(out / "images_allen_test.csv", index=False)
    cells = {"b": np.concatenate(bs).astype(np.float32), "err": np.concatenate(es).astype(np.float32),
             "image_id": np.concatenate(ids)}
    cells, n_all = subsample(cells, np.random.default_rng(0))
    np.savez_compressed(out / "cells_allen_test.npz", **cells, n_cells_before_subsampling=n_all)
    print("allen", len(rows), "images;", int(keep.sum()), "kept;", n_all, "cells", flush=True)


def damage(model, dev, out: Path, max_images: int):
    from tools import eval_damage_gt as D
    from tools import eval_deepslice_gt as E
    from tools.gt_check import SERIES, load_grey
    from secreg.synth import Atlas
    E.UPRIGHT = True
    atlas_dir = ROOT / "data/atlas"
    ann = np.load(atlas_dir / "annotation_25.npy")
    at = Atlas(atlas_dir, device="cpu")
    olf_ids = set().union(*(at.desc.get(x, set()) for x in ("MOB", "AOB", "onl", "AON", "TT", "DP", "lotg", "aco")))
    olf_lut = np.isin(np.arange(int(ann.max()) + 1), sorted(i for i in olf_ids if i <= ann.max()))
    gt = ROOT / "data/deepslice_gt"
    ops = gt / "Human_Operator_Alignments" / "Operator_Alignments"
    cen = SM.cell_centres()                                   # (n, n, 2) canvas px
    bs, es, ids, tys = [], [], [], []
    rows = []
    for series, (op_stem, _) in SERIES.items():
        e1, e2 = Q.read_csv(ops / "Expert_1" / f"{op_stem}.csv"), Q.read_csv(ops / "Expert_2" / f"{op_stem}.csv")
        for j, ip in enumerate(sorted(p for p in (gt / series).rglob("*") if p.suffix.lower() in (".png", ".jpg", ".jpeg"))):
            if ip.stem not in e1 or ip.stem not in e2 or j >= max_images:
                continue
            img0 = load_grey(ip)
            h0, w0 = img0.shape
            f = min(1.0, 1200 / max(h0, w0))
            img = cv2.resize(img0, (max(1, round(w0 * f)), max(1, round(h0 * f))), interpolation=cv2.INTER_AREA) if f < 1 else img0
            h, w = img.shape
            ref = (e1[ip.stem] + e2[ip.stem]) / 2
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
                valid[valid] = labv[src[valid][:, 1], src[valid][:, 0]] > 0           # inside the brain, as the benchmark
                E.place([model], E.to_fluor(dimg_u8), dev)
                p, Minv = E.place.last["pred"], E.place.last["Minv"]                  # Minv: image px -> canvas px
                M = np.linalg.inv(Minv)
                ip_xy = cen.reshape(-1, 2) @ M[:2, :2].T + M[:2, 2]                   # each cell centre in image px
                ix, iy = np.floor(ip_xy[:, 0]).astype(int), np.floor(ip_xy[:, 1]).astype(int)
                H, W = valid.shape
                ok = (ix >= 0) & (ix < W) & (iy >= 0) & (iy < H)
                ok[ok] = valid[iy[ok], ix[ok]]
                sx, sy = src[iy[ok], ix[ok], 0], src[iy[ok], ix[ok], 1]
                truth = ccf[sy, sx].copy()
                mir = np.array(mirrors)[pid[iy[ok], ix[ok]]] if len(mirrors) else np.zeros(ok.sum(), bool)
                truth[mir, 2] = 2 * SM.ML_MID_UM - truth[mir, 2]                       # the face-up reading of a mirrored piece
                pred = p["ccf"].reshape(3, -1).T[ok]
                b = np.exp(np.clip(p["log_b"].reshape(-1)[ok], 1, 9))
                e = np.linalg.norm(pred - truth, axis=1)
                k = len(rows)
                rows.append({"image_id": k, "series": series, "image": ip.stem, "damage_type": kind, "n_cells": int(ok.sum()),
                             "pieces": int(pid.max()) + 1, "median_b": float(np.median(b)) if len(b) else np.nan,
                             "mean_b": float(b.mean()) if len(b) else np.nan,
                             "median_err": float(np.median(e)) if len(e) else np.nan})
                bs.append(b)
                es.append(e)
                ids.append(np.full(len(b), k, np.int32))
                tys.append(np.full(len(b), t, np.int8))
        print(series, "done", flush=True)
    pd.DataFrame(rows).to_csv(out / "images_damage.csv", index=False)
    cells = {"b": np.concatenate(bs).astype(np.float32), "err": np.concatenate(es).astype(np.float32),
             "image_id": np.concatenate(ids), "damage_type": np.concatenate(tys)}
    cells, n_all = subsample(cells, np.random.default_rng(0))
    np.savez_compressed(out / "cells_damage.npz", **cells, damage_type_names=np.array(D.TYPES),
                        n_cells_before_subsampling=n_all)
    print("damage", len(rows), "images;", n_all, "cells", flush=True)


def gt_sections(model, dev, out: Path):
    from tools import eval_deepslice_gt as E
    from tools.gt_check import SERIES, load_grey, tissue_points
    E.UPRIGHT = True
    gt = ROOT / "data/deepslice_gt"
    ops = gt / "Human_Operator_Alignments" / "Operator_Alignments"
    rows = []
    for series, (op_stem, _) in SERIES.items():
        e1, e2 = Q.read_csv(ops / "Expert_1" / f"{op_stem}.csv"), Q.read_csv(ops / "Expert_2" / f"{op_stem}.csv")
        for ip in sorted(p for p in (gt / series).rglob("*") if p.suffix.lower() in (".png", ".jpg", ".jpeg")):
            if ip.stem not in e1 or ip.stem not in e2:
                continue
            img = load_grey(ip)
            h, w = img.shape
            anch, _ = E.place([model], E.to_fluor(img), dev)
            p = E.place.last["pred"]
            tis = 1 / (1 + np.exp(-p["tissue"])) > 0.5
            b = np.exp(np.clip(p["log_b"], 1, 9))[tis]
            e = G.point_errors_um(anch, (e1[ip.stem] + e2[ip.stem]) / 2, w, h, tissue_points(img))
            rows.append({"series_id": series, "section_id": ip.stem, "n_tissue_cells": int(tis.sum()),
                         "mean_b": float(b.mean()) if len(b) else np.nan,
                         "median_b": float(np.median(b)) if len(b) else np.nan,
                         "err_research_pipeline_single_section": float(np.median(e))})
        print(series, "done", flush=True)
    pd.DataFrame(rows).to_csv(out / "per_section_b_raw.csv", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--what", nargs="+", default=["allen", "damage", "gt"])
    ap.add_argument("--ckpt", default=str(ROOT / "runs/curve_d3t_rim/swa.pt"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-images", type=int, default=100000)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    dev = torch.device("cuda")
    model = load_model(a.ckpt, dev)
    if "allen" in a.what:
        allen(model, dev, out)
    if "gt" in a.what:
        gt_sections(model, dev, out)
    if "damage" in a.what:
        damage(model, dev, out, a.max_images)
    print("done", flush=True)


if __name__ == "__main__":
    main()
