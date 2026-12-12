"""Item 03 (Fig. 5a): one GT section cut by the damage benchmark into each of its seven types, with full labels.

The section: a forebrain section (experts' AP 3.0-6.0 mm) whose four-piece cut really is four pieces (cortical halves +
olfactory halves), its DEPTH intact error closest to the median of those candidates. Each type is regenerated with
tools/eval_damage_gt.damage() and the benchmark's own seed (crc32 of the image name, type index) and work size, and
checked pixel for pixel against the benchmark's dumped image - the same draw. Per type: typeK_image.png, typeK_labels.npz
(ap, dv, ml: CCF um of every pixel's source point, NaN off tissue; piece: int16, -1 off tissue; mirrored: per piece).

    python analysis/damage_examples.py --gt .../deepslice_gt --atlas .../data/atlas --dump .../tmp/damage_dump \
        --bench .../reports/damage_gt_rim.csv --table .../per_section_errors.csv --out .../03_fig5a_damage_examples
"""
from __future__ import annotations

import argparse
import json
import sys
import zlib
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from secreg import geometry as G  # noqa: E402
from tools import eval_damage_gt as EDG  # noqa: E402
from tools.gt_check import SERIES, load_grey  # noqa: E402
from secreg import quicknii_io as Q  # noqa: E402
import common as C  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gt", required=True)
    ap.add_argument("--atlas", required=True)
    ap.add_argument("--dump", required=True)
    ap.add_argument("--bench", required=True, help="the benchmark's own CSV (true piece counts per image and type)")
    ap.add_argument("--table", required=True, help="per_section_errors.csv (experts' AP, DEPTH intact error)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--work-px", type=int, default=1200)
    ap.add_argument("--image", default=None, help="series/image to use instead of the automatic choice")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    tab = pd.read_csv(a.table)
    if a.image:
        series, stem = a.image.split("/", 1)
    else:
        b = pd.read_csv(a.bench)
        four = b[(b.type == "four_piece")].drop_duplicates(["series", "image"])
        four = four[four.pieces == 4][["series", "image"]]
        c = tab.merge(four, left_on=["series_id", "section_id"], right_on=["series", "image"])
        c = c[(c.ref_ap_um > 3000) & (c.ref_ap_um < 6000)]
        c = c.iloc[(c[f"err_depth_{C.DEPTH_TAG}"] - c[f"err_depth_{C.DEPTH_TAG}"].median()).abs().argsort()]
        print(len(c), "candidates;", c[["series_id", "section_id", "ref_ap_um", f"err_depth_{C.DEPTH_TAG}"]].head(5).to_string())
        series, stem = c.iloc[0].series_id, c.iloc[0].section_id
    op_stem = SERIES[series][0]
    gt = Path(a.gt)
    ops = gt / "Human_Operator_Alignments" / "Operator_Alignments"
    e1, e2 = Q.read_csv(ops / "Expert_1" / f"{op_stem}.csv"), Q.read_csv(ops / "Expert_2" / f"{op_stem}.csv")
    ip = next(p for p in (gt / series).rglob("*") if p.stem == stem and p.suffix.lower() in (".png", ".jpg", ".jpeg"))
    ann = np.load(Path(a.atlas) / "annotation_25.npy")
    from secreg.synth import Atlas
    at = Atlas(a.atlas, device="cpu")
    olf_ids = set().union(*(at.desc.get(x, set()) for x in ("MOB", "AOB", "onl", "AON", "TT", "DP", "lotg", "aco")))
    olf_lut = np.isin(np.arange(int(ann.max()) + 1), sorted(i for i in olf_ids if i <= ann.max()))
    img0 = load_grey(ip)
    h0, w0 = img0.shape
    f = min(1.0, a.work_px / max(h0, w0))
    img = cv2.resize(img0, (max(1, round(w0 * f)), max(1, round(h0 * f))), interpolation=cv2.INTER_AREA) if f < 1 else img0
    h, w = img.shape
    ref = (e1[stem] + e2[stem]) / 2
    ys, xs = np.mgrid[0:h, 0:w]
    xy = np.column_stack([xs.ravel() + 0.5, ys.ravel() + 0.5])
    ccf = G.qn_to_ccf(G.anchoring_points(ref, w, h, xy)).reshape(h, w, 3)
    labv = G.sample_volume(ann, 25.0, ccf.reshape(-1, 3), order=0).reshape(h, w).astype(np.int64)
    from scipy import ndimage as ndi
    tis = ndi.binary_dilation(labv > 0, iterations=3) | EDG.tissue_mask_bf(img)
    olf = olf_lut[np.clip(labv, 0, len(olf_lut) - 1)] & (labv > 0)
    meta = {"series": series, "image": stem, "source_file": ip.name, "source_size_px": [w0, h0],
            "work_size_px": [w, h], "scale_from_source": f, "experts_mean_anchoring_source": ref.tolist(), "types": []}
    for t, kind in enumerate(EDG.TYPES):
        rng = np.random.default_rng([zlib.crc32(stem.encode()), t])
        dimg, src, pid, mirrors = EDG.damage(img, ccf, tis, olf, kind, rng)
        u8 = np.clip(dimg, 0, 255).astype(np.uint8)
        dumped = np.asarray(Image.open(Path(a.dump) / kind / f"{series}__{stem}.png"))
        same = dumped.shape == u8.shape and bool((dumped == u8).all())
        valid = src[..., 0] >= 0
        lab = np.full(u8.shape + (3,), np.nan, np.float32)
        lab[valid] = ccf[src[valid][:, 1], src[valid][:, 0]]
        inside = np.zeros(u8.shape, bool)
        inside[valid] = labv[src[valid][:, 1], src[valid][:, 0]] > 0
        k = t + 1
        Image.fromarray(u8).save(out / f"type{k}_image.png")
        np.savez_compressed(out / f"type{k}_labels.npz", ap=lab[..., 0], dv=lab[..., 1], ml=lab[..., 2],
                            piece=pid.astype(np.int16), mirrored=np.array(mirrors, bool), in_brain=inside,
                            src_x=src[..., 0].astype(np.int16), src_y=src[..., 1].astype(np.int16))
        meta["types"].append({"k": k, "type": kind, "pieces": int(pid.max()) + 1, "mirrored": [bool(m) for m in mirrors],
                              "size_px": [int(u8.shape[1]), int(u8.shape[0])], "identical_to_benchmark_image": same})
        print(k, kind, "pieces", int(pid.max()) + 1, "mirrored", mirrors, "same as benchmark:", same, flush=True)
    (out / "example.json").write_text(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
