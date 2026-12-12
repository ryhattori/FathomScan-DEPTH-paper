"""Item 06 (ED Fig. 13a): DEPTH 0.3.0's per-piece outputs against the truth on held-out synthetic sections.

--make (secreg env, GPU): synthetic sections, preset v2 (the training generator), seeds 6,000,000 + i (outside the
  training 1,000,000+ and validation 9,000,000+ seeds and the gallery's 5,000,000+), each its own animal; written as
  8-bit PNGs (FathomScan-style names, unnumbered) with their truth: CCF um per pixel (int16, -32768 off tissue) and
  the piece of every pixel.
--score (paper env): DEPTH 0.3.0 places each image on its own at its known 25 um/px (as FathomScan gives the pixel
  size); each DEPTH piece is matched to the true piece most of its pixels belong to. Truth is measured the way DEPTH
  describes a piece (depth_registration.place.describe_piece, the same atlas masks): side = the animal's side of
  its tissue (right / left if over 85 % one side, else both), read face up; part = olfactory if over 80 % of it is
  in the olfactory mask, brain under 20 %, else both; completeness = its tissue area over the brain's cross-section
  on its own plane (areas in atlas um^2, the truth from the true coordinates' local area element).
One row per true piece (a true piece no DEPTH piece matches: predicted columns empty), plus each image's true and
predicted piece counts.

    python analysis/piece_outputs.py --make --atlas .../data/atlas --n 500 --out .../work/pieces
    python analysis/piece_outputs.py --score --out .../work/pieces --csv .../06_edfig13a_piece_outputs/piece_outputs.csv
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SEED0 = 6_000_000
INVALID = -32768
ML_MID_UM = 5700.0


def make(a):
    sys.path.insert(0, str(ROOT))
    from PIL import Image
    from secreg import synth as S
    gen = S.SectionSynth(S.Atlas(a.atlas, device="cuda"), S.config("v2"))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for i in range(a.n):
        s = gen.sample(SEED0 + i, brain_seed=SEED0 + i)
        name = f"synth_{SEED0 + i}"
        Image.fromarray(np.clip(np.round(s["image"] * 255), 0, 255).astype(np.uint8)).save(out / f"{name}.png")
        co = np.where(np.isfinite(s["coords"]), np.round(s["coords"]), INVALID).astype(np.int16)
        np.savez_compressed(out / f"{name}.npz", coords=co, piece=s["piece"].astype(np.int16))
        (out / f"{name}.json").write_text(json.dumps(s["meta"], default=float))
    print("made", a.n, flush=True)


def area_um2(co: np.ndarray, m: np.ndarray) -> float:
    """Atlas area (um^2) of the pixels m from the coordinate maps' local area element |dc/dx x dc/dy|."""
    c = np.where(co == INVALID, np.nan, co.astype(np.float64))
    gx = np.gradient(c, axis=2)
    gy = np.gradient(c, axis=1)
    cr = np.linalg.norm(np.cross(np.moveaxis(gx, 0, -1), np.moveaxis(gy, 0, -1)), axis=-1)
    v = cr[m]
    v = v[np.isfinite(v)]
    return float(np.median(v) * m.sum()) if len(v) else float("nan")


def truth_of(co, sel, P):
    """describe_piece's side / part / completeness from the true coordinates of the pixels `sel`."""
    pts = np.stack([co[k][sel] for k in range(3)], -1).astype(float)
    ok = (pts != INVALID).all(1)
    pts = pts[ok]
    mk = P.masks()
    ml_fu = pts[:, 2]
    right = float((ml_fu < ML_MID_UM).mean())
    side = "right" if right > 0.85 else ("left" if right < 0.15 else "both")
    olf = float(P._lookup(mk["olfactory"], pts).mean())
    part = "olfactory" if olf > 0.8 else ("brain" if olf < 0.2 else "both")
    # the plane through the piece: its own best plane through the true points
    cen = pts.mean(0)
    _, _, vt = np.linalg.svd(pts - cen, full_matrices=False)
    u, v = vt[0], vt[1]
    g = np.arange(-100, 100) * 100.0
    Q = cen + g[:, None, None] * u + g[None, :, None] * v
    area_plane = P._lookup(mk["brain"], Q.reshape(-1, 3)).sum() * 1e4
    return side, right, part, olf, area_plane


def score(a):
    import pandas as pd
    from scipy import ndimage as ndi
    import depth_registration as D
    from depth_registration import place as P
    out = Path(a.out)
    P._MASK_DIR[0] = P._models(None)
    from PIL import Image
    rows, failed = [], {}
    for png in sorted(out.glob("synth_*.png")):
        stem = png.stem
        try:                                      # one image at a time: a DEPTH error on one is recorded, not fatal
            e = D.place_images({1: np.asarray(Image.open(png))}, 25.0, "none", threads=a.threads, debug=True,
                               names={1: png.name})["slices"][0]
        except Exception as exc:                  # noqa: BLE001
            failed[stem] = f"{type(exc).__name__}: {exc}"
            print(stem, "DEPTH failed:", failed[stem], flush=True)
            continue
        z = np.load(out / f"{stem}.npz")
        meta = json.loads((out / f"{stem}.json").read_text())
        co, piece = z["coords"], z["piece"]
        # face-up truth: a mirrored piece's ML reflected (DEPTH reads every piece face up)
        co = co.copy()
        for k, p in enumerate(meta["pieces"]):
            if p["mirrored"]:
                sel = (piece == k) & (co[2] != INVALID)
                co[2][sel] = np.round(2 * ML_MID_UM - co[2][sel]).astype(np.int16)
        # DEPTH's piece of every tissue pixel (its canvas cells through its image -> canvas map)
        d = e["_debug"]
        M = np.array(d["M"])
        lab = np.array(d["piece_cells"])
        ys, xs = np.nonzero(piece >= 0)
        c = np.column_stack([xs + 0.5, ys + 0.5]) @ M[:2, :2].T + M[:2, 2]
        n = lab.shape[0]
        ci = np.clip((c / P.STRIDE).astype(int), 0, n - 1)
        if (lab >= 0).any():
            _, (iy, ix) = ndi.distance_transform_edt(lab < 0, return_indices=True)
            near = lab[iy, ix]
        else:
            near = np.zeros_like(lab)
        dp = np.full(piece.shape, -1, np.int16)
        dp[ys, xs] = near[ci[:, 1], ci[:, 0]]
        true_ids = [k for k in range(len(meta["pieces"])) if (piece == k).sum() >= 50]
        match = {}                                    # DEPTH piece -> the true piece most of its pixels are
        for j in range(len(e["pieces"])):
            sel = dp == j
            if sel.any():
                vals, cnt = np.unique(piece[sel], return_counts=True)
                match[j] = int(vals[np.argmax(cnt)])
        for k in true_ids:
            sel = (piece == k)
            side, right, part, olf, area_plane = truth_of(co, sel, P)
            comp = area_um2(z["coords"], sel) / max(area_plane, 1.0)
            preds = [j for j, t in match.items() if t == k]
            j = max(preds, key=lambda q: e["pieces"][q]["cells"]) if preds else None
            q = e["pieces"][j] if j is not None else {}
            rows.append({"image": stem, "true_piece": k, "true_kind": meta["pieces"][k]["kind"],
                         "true_mirrored": meta["pieces"][k]["mirrored"], "true_pixels": int(sel.sum()),
                         "true_side": side, "true_right_frac": round(right, 3), "true_part": part,
                         "true_olfactory_frac": round(olf, 3), "true_completeness": round(comp, 3),
                         "matched": j is not None, "pred_piece": j, "pred_pieces_merged": len(preds),
                         "pred_side": q.get("side"), "pred_right_frac": q.get("right_frac"),
                         "pred_part": q.get("part"), "pred_olfactory_frac": q.get("olfactory_frac"),
                         "pred_completeness": q.get("completeness"), "pred_side_p": q.get("side_p"),
                         "pred_unsure": q.get("unsure"), "pred_face_down": q.get("face_down"),
                         "image_true_pieces": len(true_ids), "image_pred_pieces": len(e["pieces"]),
                         "plane_ap_um": round(meta["ap_um"], 1)})
    df = pd.DataFrame(rows)
    Path(a.csv).parent.mkdir(parents=True, exist_ok=True)
    Path(a.csv).with_name("depth_failures.json").write_text(json.dumps(failed, indent=1))
    print(len(failed), "images DEPTH failed on", flush=True)
    df.to_csv(a.csv, index=False)
    print(len(df), "true pieces in", df.image.nunique(), "images; matched", df.matched.mean().round(3))
    m = df[df.matched]
    print("side", (m.true_side == m.pred_side).mean().round(3), "part", (m.true_part == m.pred_part).mean().round(3),
          "completeness |err| median", (m.true_completeness - m.pred_completeness).abs().median().round(3))
    im = df.drop_duplicates("image")
    print("piece count agreement", (im.image_true_pieces == im.image_pred_pieces).mean().round(3))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--make", action="store_true")
    ap.add_argument("--score", action="store_true")
    ap.add_argument("--atlas", default=None)
    ap.add_argument("--n", type=int, default=500)
    ap.add_argument("--out", required=True)
    ap.add_argument("--csv", default=None)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    if a.make:
        make(a)
    if a.score:
        score(a)


if __name__ == "__main__":
    main()
