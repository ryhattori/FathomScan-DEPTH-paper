"""Items 01 (Fig. 4b) and 04 (ED Fig. 11): training-data tiles as the network sees them - the 512 x 512 canvas at
25 um/px - with their ground truth.

Synthetic: secreg.synth.SectionSynth, preset v2 (the generator of the training cache data/synth_v2), seeds from
SEED0 on (outside the training seeds 1,000,000+ and the validation seeds 9,000,000+), each its own animal
(brain_seed = seed). A pool of candidates is drawn and tiles are chosen from it by what they show (the sample's own
record: its pieces, mirroring, fragment cut, warp and secreg.synth's damage log), spread over AP. The render-only
version of a tile is the same seed and animal drawn with every kind of damage, mirroring and mounting warp switched
off: the same cutting plane and section frame (turn, scale, place); stain and noise are drawn anew.
Real: Allen canvases (data/allen_canvas_v1, the validation split - specimens the network never trained on), one ISH
and one connectivity section, background removed as in training (tools/prep_allen.py); their targets are stored per
4-px cell (100 um), here upsampled bilinearly to every pixel.

Per tile: tileNN_image.png (8-bit), tileNN_coords.npz - ap, dv, ml (CCF um; NaN off tissue; the true point of the
animal), ml_face_up (ML as the network is trained to read it: mirrored tissue reflected about the midline), mask
(bool), piece (int16, -1 off tissue) - and a row of tiles.csv.

    python analysis/make_tiles.py --atlas .../data/atlas --allen .../data/allen_canvas_v1 --out .../DEPTH-paper-data
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np
import torch
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from secreg import samples as SM  # noqa: E402
from secreg import synth as S  # noqa: E402

SEED0 = 5_000_000
NO_DAMAGE = dict(p_split_lr=0.0, p_bulb_lr=0.0, p_split_bulb=0.0, p_drop_pieces=0.0, p_fragment=0.0,
                 p_ventricles_open=0.0, p_holes=0.0, p_tears=0.0, p_fold=0.0, p_edge_loss=0.0, p_mirror=0.0,
                 warp_um=(0.0, 0.0), fine_warp_um=(0.0, 0.0))


def tags(m: dict) -> set:
    kinds = [p["kind"] for p in m["pieces"]]
    t = set(m.get("damage", []))
    if any(k in ("left", "right", "brain-left", "brain-right") for k in kinds):
        t.add("hemispheres_apart")
    if {"left", "right"} <= set(kinds) or {"brain-left", "brain-right"} <= set(kinds):
        t.add("both_hemispheres_apart")
    if sum(k.startswith("bulb") for k in kinds) >= 2 or any(k in ("bulb-left", "bulb-right") for k in kinds):
        t.add("bulbs_apart")
    if any(k.startswith("bulb") for k in kinds) and any(k.startswith("brain") for k in kinds):
        t.add("bulb_detached")
    if len(kinds) == 1 and kinds[0] != "whole":
        t.add("isolated_piece")
    if len(kinds) > 1:
        t.add("pieces_turned_moved")
    if any(p["mirrored"] for p in m["pieces"]):
        t.add("face_down")
    if m["fragment"]:
        t.add("fragment")
    if m["warp_px"] * m["px_um"] > 100.0:
        t.add("warp")
    return t


def face_up_ml(coords: np.ndarray, piece: np.ndarray, m: dict) -> np.ndarray:
    ml = coords[2].copy()
    for k, p in enumerate(m["pieces"]):
        if p["mirrored"]:
            sel = piece == k
            ml[sel] = 2 * SM.ML_MID_UM - ml[sel]
    return ml


def save_tile(out: Path, n: int, img: np.ndarray, coords: np.ndarray, mask: np.ndarray, piece: np.ndarray,
              ml_face_up: np.ndarray) -> None:
    Image.fromarray(np.clip(np.round(img * 255), 0, 255).astype(np.uint8)).save(out / f"tile{n:02d}_image.png")
    np.savez_compressed(out / f"tile{n:02d}_coords.npz", ap=coords[0].astype(np.float32),
                        dv=coords[1].astype(np.float32), ml=coords[2].astype(np.float32),
                        ml_face_up=ml_face_up.astype(np.float32), mask=mask.astype(bool), piece=piece.astype(np.int16))


def synth_row(n, s, extra=""):
    m = s["meta"]
    return {"tile": f"tile{n:02d}", "source": "synthetic", "id": f"seed {m['seed']} (brain_seed {m['seed']})",
            "plane_ap_um": round(m["ap_um"], 1), "ml_tilt_deg": round(m["ml_tilt_deg"], 2),
            "dv_tilt_deg": round(m["dv_tilt_deg"], 2), "in_plane_rotation_deg": round(m["frame"]["rotation_deg"], 1),
            "pieces": "+".join(p["kind"] + ("(mirrored)" if p["mirrored"] else "") for p in m["pieces"]),
            "damage": ";".join(sorted(tags(m))) + extra, "warp_um": round(m["warp_px"] * m["px_um"], 1)}


def allen_tiles(allen: Path, rng) -> list:
    """(image, coords (3, 512, 512), mask, meta) for one ISH and one connectivity validation canvas at mid AP."""
    d = SM.load_shards(sorted(allen.glob("allen_val_*.npz")))
    co = SM.canonical_face_up(d["coords"].copy())
    out = []
    for prod in ("ish", "conn"):
        good = [i for i, m in enumerate(d["meta"]) if m.get("product") == prod and 5000 < m["ap_um"] < 7000
                and (d["tissue"][i] > 127).mean() > 0.25]
        i = int(rng.choice(good))
        img = d["image"][i].astype(np.float32) / 255.0
        c4 = co[i].astype(np.float32)
        valid = c4[0] != SM.INVALID
        H = img.shape[0]
        t = torch.from_numpy(np.where(valid[None], c4, 0.0))[None]
        w = torch.from_numpy(valid.astype(np.float32))[None, None]
        up = torch.nn.functional.interpolate(t, size=(H, H), mode="bilinear", align_corners=False)[0].numpy()
        wu = torch.nn.functional.interpolate(w, size=(H, H), mode="bilinear", align_corners=False)[0, 0].numpy()
        ti = d["tissue"][i]
        mask = (np.asarray(Image.fromarray(ti).resize((H, H), Image.NEAREST)) > 127) if ti.shape[0] != H else ti > 127
        mask &= wu > 0.5
        coords = np.where(mask[None], up / np.maximum(wu, 1e-6)[None], np.nan)
        out.append((prod, img, coords, mask, d["meta"][i]))
    return out


SLOTS_04 = [  # (tag that must be shown, AP range um) - every kind of damage the generator makes, bulb to cerebellum
    ("bulbs_apart", (0, 1800)), ("bulbs_apart", (1800, 3000)), ("bulb_detached", (1500, 3200)),
    ("bulb_detached", (2500, 4000)), ("hemispheres_apart", (3500, 6000)), ("hemispheres_apart", (6000, 9000)),
    ("hemispheres_apart", (9000, 13000)), ("pieces_turned_moved", (4000, 9000)), ("isolated_piece", (0, 4000)),
    ("isolated_piece", (4000, 13000)), ("face_down", (3000, 7000)), ("face_down", (7000, 13000)),
    ("warp", (4000, 8000)), ("warp", (8000, 13000)), ("tears", (3000, 8000)), ("holes", (6000, 11000)),
    ("fold", (4000, 10000)), ("ventricles_open", (3500, 6500)), ("ventricles_open", (6500, 10000)),
    ("edge_loss", (0, 4000)), ("edge_loss", (9000, 13000)), ("fragment", (2000, 7000)), ("fragment", (7000, 13000)),
    ("tears", (10500, 13000)),
]
SLOTS_01 = [("bulb_detached", (1500, 3500)), ("both_hemispheres_apart", (4000, 8000)), ("face_down", (6000, 10000)),
            ("tears", (10000, 13000))]


def pick(pool, slots, used, clean=False):
    """A sample for each (tag, AP range) slot, none used twice: the first in seed order, or with `clean` the one that
    shows least else besides its tag (a clearer illustration of that one kind of damage)."""
    chosen = []
    for tag, (lo, hi) in slots:
        best = None
        for s in sorted(pool, key=lambda s: len(tags(s["meta"]))) if clean else pool:
            m = s["meta"]
            if m["seed"] in used or tag not in tags(m) or not lo <= m["ap_um"] < hi:
                continue
            if tag == "face_down" and len(m["pieces"]) > 1 and any(not p["mirrored"] for p in m["pieces"]):
                continue                                      # face down as a whole: every piece mirrored
            best = s
            break
        if best is None:
            print("no candidate for", tag, lo, hi, flush=True)
            continue
        used.add(best["meta"]["seed"])
        chosen.append((tag, best))
    return chosen


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--atlas", required=True)
    ap.add_argument("--allen", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pool", type=int, default=1500)
    a = ap.parse_args()
    atlas = S.Atlas(a.atlas, device="cuda")
    gen = S.SectionSynth(atlas, S.config("v2"))
    clean = S.SectionSynth(atlas, S.config("v2", **NO_DAMAGE))
    pool = []
    for k in range(a.pool):
        s = gen.sample(SEED0 + k, brain_seed=SEED0 + k)
        pool.append(s)
    print("pool", len(pool), flush=True)
    used = set()
    root = Path(a.out)
    fields = ["tile", "source", "id", "plane_ap_um", "ml_tilt_deg", "dv_tilt_deg", "in_plane_rotation_deg", "pieces",
              "damage", "warp_um", "shown_for"]

    # item 01: two real (ISH, connectivity) + four synthetic
    o1 = root / "01_fig4b_training_examples"
    o1.mkdir(parents=True, exist_ok=True)
    rows = []
    for n, (prod, img, coords, mask, m) in enumerate(allen_tiles(Path(a.allen), np.random.default_rng(0)), 1):
        save_tile(o1, n, img, coords, mask, np.where(mask, 0, -1), coords[2])
        rows.append({"tile": f"tile{n:02d}", "source": "Allen ISH" if prod == "ish" else "Allen connectivity",
                     "id": f"data set {m.get('data_set_id')}, section image {m.get('section_image_id')}, specimen "
                           f"{m.get('specimen_id')}",
                     "plane_ap_um": round(m["ap_um"], 1), "pieces": "whole",
                     "damage": "none (real section; background removed)", "shown_for": "real training data",
                     "ml_tilt_deg": round(m["ml_tilt_deg"], 2), "dv_tilt_deg": round(m["dv_tilt_deg"], 2)})
    for n, (tag, s) in enumerate(pick(pool, SLOTS_01, used, clean=True), 3):
        save_tile(o1, n, s["image"], s["coords"], s["mask"], s["piece"], face_up_ml(s["coords"], s["piece"], s["meta"]))
        rows.append({**synth_row(n, s), "shown_for": tag})
    _csv(o1 / "tiles.csv", fields, rows)

    # item 04: 24 synthetic + render-only versions of 4
    o4 = root / "04_edfig11_synthetic_gallery"
    o4.mkdir(parents=True, exist_ok=True)
    rows = []
    chosen = pick(pool, SLOTS_04, used)
    for n, (tag, s) in enumerate(chosen, 1):
        save_tile(o4, n, s["image"], s["coords"], s["mask"], s["piece"], face_up_ml(s["coords"], s["piece"], s["meta"]))
        rows.append({**synth_row(n, s), "shown_for": tag})
    _csv(o4 / "tiles.csv", fields, rows)
    ro = o4 / "render_only"
    ro.mkdir(exist_ok=True)
    rows = []
    for n in (2, 5, 13, 18):                                   # a bulb pair, hemispheres, a warp, open ventricles
        if n > len(chosen):
            continue
        m = chosen[n - 1][1]["meta"]
        # the same seed and animal with every damage probability at 0: the plane and the section's frame (turn,
        # scale, place) are drawn identically (a fixed plane would skip the plane's draws and shift the rest)
        s = clean.sample(m["seed"], brain_seed=m["seed"])
        save_tile(ro, n, s["image"], s["coords"], s["mask"], s["piece"], s["coords"][2])
        rows.append({**synth_row(n, s), "shown_for": f"render only of tile{n:02d}"})
    _csv(ro / "tiles.csv", fields, rows)
    (root / "04_edfig11_synthetic_gallery" / "pool_tags.json").write_text(json.dumps(
        {int(s["meta"]["seed"]): sorted(tags(s["meta"])) for s in pool}))
    print("done", flush=True)


def _csv(path, fields, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


if __name__ == "__main__":
    main()
