"""Stage A on DeepSlice's released ground truth (held out), against the mean of the two experts.

The images' pixel size is unknown, so the scale is found without labels: start from a guess (tissue's long side
= 10 mm), predict, read the pixel size the fitted plane implies, rescale, repeat (fixed point, 3 rounds).
Brightfield images (bright background) are inverted so tissue is bright on dark, as in training.

Error per section = median over the image's tissue pixels of the distance between where our plane and the
experts' mean put the pixel (um) - the same metric as tools/gt_check.py, so the numbers compare directly with
the operators and DeepSlice's published runs there.

    python tools/eval_deepslice_gt.py --ckpt F:/.../runs/a0_x/best.pt --gt F:/.../data/deepslice_gt \
        --out F:/.../runs/a0_x/deepslice_gt
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import torch
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "package"))
from secreg import fit as FT  # noqa: E402
from secreg import geometry as G  # noqa: E402
from secreg import quicknii_io as Q  # noqa: E402
from secreg import samples as SM  # noqa: E402
from secreg.model import CoordNet  # noqa: E402
from tools.gt_check import SERIES, load_grey, tissue_points  # noqa: E402
from tools.prep_allen import tissue_mask, to_canvas  # noqa: E402


def to_fluor(img_grey: np.ndarray) -> np.ndarray:
    g = img_grey.astype(np.float32)
    h, w = g.shape
    border = np.concatenate([g[:5].ravel(), g[-5:].ravel(), g[:, :5].ravel(), g[:, -5:].ravel()])
    # bright background = brightfield (compare with the mean: when tissue fills under half the frame, the
    # median is background too - GLT1a)
    if np.median(border) > g.mean() or np.median(border) >= 200:
        g = 255.0 - g
    m = tissue_mask(g)
    bg = np.median(g[~m]) if (~m).any() else 0.0
    return np.clip(g - bg, 0, None)


TTA = 1          # test-time augmentation: 1 (none), 2 (+ mirror), 4 (turns), 8 (turns x mirror)


@torch.no_grad()
def predict_canvas(model, canvas: np.ndarray, mask: np.ndarray, dev, tta: int | None = None):
    """Prediction on one canvas. With TTA the image is also turned / mirrored; each output map is mapped back
    exactly (turned back; for a mirror image also flipped back and ML-reflected - the face-up reading of a mirror
    image is the ML-reflection of the original's) and the maps are averaged with weights 1/b."""
    tta = TTA if tta is None else tta
    hi = np.percentile(canvas[mask], 99.5) if mask.any() else canvas.max()
    x = np.clip(canvas / (hi + 1e-6), 0, 1)
    t = torch.from_numpy(((x - 0.25) / 0.25).astype(np.float32))[None, None].to(dev)
    variants = [(k, f) for f in ((False, True) if tta in (2, 8) else (False,))
                for k in (range(4) if tta in (4, 8) else range(1))]
    xs = []
    for k, f in variants:
        v = torch.rot90(t, k, dims=(-2, -1))
        xs.append(torch.flip(v, dims=(-1,)) if f else v)
    models = model if isinstance(model, (list, tuple)) else [model]
    ps = []
    with torch.autocast("cuda", dtype=torch.bfloat16):
        for m in models:                                  # an ensemble: every model on every variant
            ps.append(m(torch.cat(xs).contiguous(memory_format=torch.channels_last)))
    ccf = torch.cat([q["ccf"] for q in ps])
    lb = torch.cat([q["log_b"] for q in ps])
    ti = torch.cat([q["tissue"] for q in ps])[:, None]
    variants = variants * len(models)
    outs = []
    for i, (k, f) in enumerate(variants):
        c, b, s = ccf[i:i + 1], lb[i:i + 1, None], ti[i:i + 1]
        if f:
            c, b, s = (torch.flip(z, dims=(-1,)) for z in (c, b, s))
            c = torch.cat([c[:, :2], 2 * SM.ML_MID_UM - c[:, 2:]], 1)
        c, b, s = (torch.rot90(z, -k, dims=(-2, -1)) for z in (c, b, s))
        outs.append((c, b, s))
    w = torch.cat([torch.exp(-o[1]) for o in outs])                         # 1/b
    c = (torch.cat([o[0] for o in outs]) * w).sum(0) / w.sum(0)
    b = -torch.log(w.mean(0))[0]
    s = torch.cat([o[2] for o in outs]).mean(0)[0]
    return {"ccf": c.cpu().numpy(), "log_b": b.cpu().numpy(), "tissue": s.cpu().numpy()}


UPRIGHT = True
STAGE_B = None          # (model, atlas, iterations): refine the final pass with Stage B (tools/train_stage_b.refine)


SCALE_TTA = ()                         # e.g. (0.9, 1.1): extra pixel-size factors averaged


def place(model, g: np.ndarray, dev, rounds: int = 3):
    """Anchoring of the whole image (its own pixel frame) and the pixel size used. With UPRIGHT, a round that finds
    the section turned by >= 5 deg turns the image upright for the next round (secreg_infer.place.rotate_image)."""
    from secreg_infer.place import rotate_image, upright_angle
    h, w = g.shape
    m = tissue_mask(g)
    ys, xs = np.nonzero(m)
    long_px = max(np.ptp(xs), np.ptp(ys)) + 1 if len(xs) else max(h, w)
    px_um = 10000.0 / long_px                                   # first guess: tissue's long side = 10 mm
    hist = []
    gi, T, deg, k = g, np.eye(3), 0.0, 0
    passes = []                     # (the model's own median error scale on tissue, anchoring, pred, Minv)
    while True:
        canvas, cmask, to_img, _, _ = to_canvas(gi, px_um, np.zeros(9))
        p = predict_canvas(model, canvas, cmask, dev)
        A = FT.fit_prediction(p["ccf"], p["log_b"], p["tissue"])[0][0]      # canvas px -> CCF um
        # image px -> (turned px) -> canvas px: T then the inverse of to_img (2x3)
        M = np.vstack([to_img, [0, 0, 1]])
        Minv = np.linalg.inv(M) @ T
        A_img = np.vstack([Minv[:2, :2].T @ A[:2], Minv[:2, 2] @ A[:2] + A[2]])   # image px -> CCF um
        # scale and upright angle from the per-piece fits (as secreg_infer.place.piece_scale_turn): one plane over
        # pieces moved, turned or flipped apart comes out shrunk and ran the scale away
        fits = FT.fit_prediction(p["ccf"], p["log_b"], p["tissue"], pieces=True)
        sz = np.array([c.sum() for _, c in fits], float)
        sc = np.array([np.sqrt(np.linalg.norm(B[0]) * np.linalg.norm(B[1])) for B, _ in fits])
        o = np.argsort(sc)
        um_per_canvas_px = sc[o][np.searchsorted(np.cumsum(sz[o]), sz.sum() / 2)]
        A_big = fits[int(sz.argmax())][0]
        tis = 1 / (1 + np.exp(-p["tissue"])) > 0.5
        conf = float(np.median(p["log_b"][tis])) if tis.sum() > 10 else 99.0
        passes.append((conf, FT.anchoring_from_A(A_img, w, h), p, Minv, deg, px_um))
        hist.append(px_um)
        # rescale so the canvas is 25 um/px (a step of at most x/÷ 2, so a poor early fit cannot run away)
        px_um = px_um * float(np.clip(um_per_canvas_px / SM.PX_UM, 0.5, 2.0))
        k += 1
        turn = upright_angle(A_big) if UPRIGHT else 0.0
        if k >= rounds and (abs(turn) < 5.0 or k >= rounds + 1):
            break
        if abs(turn) >= 5.0 and k >= rounds:         # turn only once the scale has settled
            deg += turn
            gi, T = rotate_image(g, deg)
    # keep the more confident of the final pass and the last unturned pass (a wrong first angle must not turn a good
    # upright reading away); without a turn this is the final pass, as before
    final = passes[-1]
    unturned = [q for q in passes if q[4] == 0.0] if final[4] != 0.0 else []
    best = min([final] + unturned[-1:], key=lambda q: q[0])
    anch, p, Minv = best[1], best[2], best[3]
    if STAGE_B is not None:             # refine the chosen pass: its canvas again, Stage A's per-piece fits as start
        from tools.train_stage_b import refine
        mb, atlas, iters = STAGE_B
        gi2 = rotate_image(g, best[4])[0] if best[4] != 0.0 else g
        canvas, cmask, _, _, _ = to_canvas(gi2, best[5], np.zeros(9))
        hi = np.percentile(canvas[cmask], 99.5) if cmask.any() else canvas.max()
        x = torch.from_numpy(((np.clip(canvas / (hi + 1e-6), 0, 1) - 0.25) / 0.25).astype(np.float32))[None, None].to(dev)
        fits = FT.fit_prediction(p["ccf"], p["log_b"], p["tissue"], pieces=True)
        p = refine(mb, atlas, x, fits, iters=iters)[-1]
        A = FT.fit_prediction(p["ccf"], p["log_b"], p["tissue"])[0][0]
        anch = FT.anchoring_from_A(np.vstack([Minv[:2, :2].T @ A[:2], Minv[:2, 2] @ A[:2] + A[2]]), w, h)
    if SCALE_TTA:                       # also read the chosen view at other pixel sizes; average the anchorings
        gi2, T2 = rotate_image(g, best[4]) if best[4] != 0.0 else (g, np.eye(3))
        anchs = [np.asarray(anch, float)]
        for fct in SCALE_TTA:
            canvas, cmask, to_img, _, _ = to_canvas(gi2, best[5] * fct, np.zeros(9))
            p2 = predict_canvas(model, canvas, cmask, dev)
            A2 = FT.fit_prediction(p2["ccf"], p2["log_b"], p2["tissue"])[0][0]
            Mi2 = np.linalg.inv(np.vstack([to_img, [0, 0, 1]])) @ T2
            anchs.append(np.asarray(FT.anchoring_from_A(np.vstack([Mi2[:2, :2].T @ A2[:2], Mi2[:2, 2] @ A2[:2] + A2[2]]),
                                                        w, h), float))
        anch = np.mean(anchs, 0)
    place.last = {"pred": p, "Minv": Minv}             # the chosen pass's dense prediction, for the series step
    return anch, hist


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True, nargs="+", help="one checkpoint, or several for an ensemble")
    ap.add_argument("--gt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tta", type=int, default=1, choices=(1, 2, 4, 8))
    ap.add_argument("--scale-tta", type=float, nargs="*", default=[], help="extra pixel-size factors to average")
    ap.add_argument("--stage-b", default=None, help="Stage B checkpoint: refine every placement with it")
    ap.add_argument("--b-iters", type=int, default=1)
    ap.add_argument("--atlas", default=None, help="atlas folder (needed with --stage-b)")
    a = ap.parse_args()
    global TTA
    TTA = a.tta
    global SCALE_TTA
    SCALE_TTA = tuple(a.scale_tta)
    import pandas as pd
    dev = torch.device("cuda")
    model = []
    for c in a.ckpt:
        ck = torch.load(c, map_location="cpu", weights_only=False)
        m = CoordNet(ck["backbone"], pretrained=False).to(dev).to(memory_format=torch.channels_last).eval()
        m.load_state_dict(ck["model"])
        model.append(m)
    if a.stage_b:
        global STAGE_B
        from secreg.synth import Atlas
        ckb = torch.load(a.stage_b, map_location="cpu", weights_only=False)
        from secreg import stage_b as SB
        SB.MODE = ckb.get("atlas_mode", "nissl")
        mb = CoordNet(ckb["backbone"], pretrained=False, in_chans=ckb.get("in_chans", 5)).to(dev)
        mb.load_state_dict(ckb["model"])
        STAGE_B = (mb.to(memory_format=torch.channels_last).eval(), Atlas(a.atlas, device="cuda"), a.b_iters)
    gt, out = Path(a.gt), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ops = gt / "Human_Operator_Alignments" / "Operator_Alignments"
    rows, preds = [], {}
    for series, (op_stem, _) in SERIES.items():
        e1, e2 = Q.read_csv(ops / "Expert_1" / f"{op_stem}.csv"), Q.read_csv(ops / "Expert_2" / f"{op_stem}.csv")
        for ip in sorted(p for p in (gt / series).rglob("*") if p.suffix.lower() in (".png", ".jpg", ".jpeg")):
            if ip.stem not in e1 or ip.stem not in e2:
                continue
            img = load_grey(ip)
            h, w = img.shape
            anch, hist = place(model, to_fluor(img), dev)
            ref = (e1[ip.stem] + e2[ip.stem]) / 2
            xy = tissue_points(img)
            e = G.point_errors_um(anch, ref, w, h, xy)
            ang_p, ang_r = G.plane_angles(anch), G.plane_angles(ref)
            rows.append({"series": series, "image": ip.stem, "med_um": float(np.median(e)),
                         "p90_um": float(np.percentile(e, 90)), "dAP_um": ang_p["ap_um"] - ang_r["ap_um"],
                         "dML_tilt": ang_p["ml_tilt_deg"] - ang_r["ml_tilt_deg"],
                         "dDV_tilt": ang_p["dv_tilt_deg"] - ang_r["dv_tilt_deg"], "px_um_rounds": hist,
                         "ref_ap_um": ang_r["ap_um"]})
            preds[f"{series}/{ip.stem}"] = {"anchoring": [float(v) for v in anch], "width": w, "height": h}
            (out / "dense").mkdir(exist_ok=True)
            L = place.last
            np.savez_compressed(out / "dense" / f"{series}__{ip.stem}.npz", ccf=L["pred"]["ccf"].astype(np.float32),
                                log_b=L["pred"]["log_b"].astype(np.float32),
                                tissue=L["pred"]["tissue"].astype(np.float32), Minv=L["Minv"], wh=np.array([w, h]))
        print(series, "done", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(out / "per_section.csv", index=False)
    (out / "predictions.json").write_text(json.dumps(preds))
    summ = {"all": {"median_um": df.med_um.median(), "mean_um": df.med_um.mean(),
                    "p90_of_p90s_um": df.p90_um.quantile(0.9), "median_abs_dAP_um": df.dAP_um.abs().median(),
                    "n": len(df)}}
    for s, d in df.groupby("series"):
        summ[s] = {"median_um": d.med_um.median(), "median_abs_dAP_um": d.dAP_um.abs().median(), "n": len(d)}
    (out / "summary.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
