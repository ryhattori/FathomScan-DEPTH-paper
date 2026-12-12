"""Train Stage B (secreg/stage_b.py): CoordNet with 5 input channels (section, atlas rendered at the current placement,
the placement's coordinates), started from a Stage A checkpoint (image channel copied, new channels zero).

Validation runs the real chain: Stage A on the canvas -> its plane fit -> Stage B (1 and 2 iterations), scored like
Stage A (plane error per section, median), next to Stage A alone.

    python tools/train_stage_b.py --stage-a runs/curve_d3t/swa.pt --synth data/synth_v2 --allen data/allen_canvas_v1 \
        --atlas data/atlas --out runs/b1 --steps 30000
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from secreg import evaluate as EV  # noqa: E402
from secreg import fit as FT  # noqa: E402
from secreg import samples as SM  # noqa: E402
from secreg import stage_b as SB  # noqa: E402
from secreg.model import CoordNet, laplace_loss  # noqa: E402
from secreg.synth import Atlas  # noqa: E402
from tools.train_stage_a import Pool, augment  # noqa: E402


def load(ckpt, in_chans, dev):
    ck = torch.load(ckpt, map_location="cpu", weights_only=False)
    m = CoordNet(ck["backbone"], pretrained=False, in_chans=in_chans)
    m.load_state_dict(ck["model"])
    return m.to(dev).to(memory_format=torch.channels_last).eval(), ck


@torch.no_grad()
def refine(model_b, atlas, x_img, fits, iters=1):
    """Stage B from per-piece placements `fits` ([(A 3x3 canvas -> CCF, cell mask)], e.g. Stage A's
    fit_prediction(pieces=True)) for one canvas x_img (1, 1, H, W) -> the prediction of each iteration."""
    out = []
    for _ in range(iters):
        inp = SB.make_inputs(x_img, SB.coords_from_pieces(fits, x_img.device), atlas)
        with torch.autocast("cuda", dtype=torch.bfloat16):
            p = model_b(inp.contiguous(memory_format=torch.channels_last))
        p = {k: v[0].float().cpu().numpy() for k, v in p.items()}
        out.append(p)
        fits = FT.fit_prediction(p["ccf"], p["log_b"], p["tissue"], pieces=True)
    return out


@torch.no_grad()
def evaluate_chain(model_a, model_b, atlas, pool, dev, max_n=300):
    model_b.eval()
    rows = {"stage_a": [], "b1": [], "b2": []}
    for i in range(min(max_n, pool.n)):
        img, co, ti = pool.batch([i], dev)
        x = (img.float()[:, None] / 255.0 - 0.25) / 0.25
        with torch.autocast("cuda", dtype=torch.bfloat16):
            pa = model_a(x.contiguous(memory_format=torch.channels_last))
        pa = {k: v[0].float().cpu().numpy() for k, v in pa.items()}
        co_np = co[0].cpu().numpy().astype(float)
        v = co_np[0] != SM.INVALID
        if v.sum() < 30:
            continue
        pcs = len(pool.meta[i].get("pieces", [1])) > 1
        rows["stage_a"].append(EV.section_errors(pa, co_np, v, pieces=pcs))
        fits = FT.fit_prediction(pa["ccf"], pa["log_b"], pa["tissue"], pieces=True)
        pb = refine(model_b, atlas, x, fits, iters=2)
        rows["b1"].append(EV.section_errors(pb[0], co_np, v, pieces=pcs))
        rows["b2"].append(EV.section_errors(pb[1], co_np, v, pieces=pcs))
    model_b.train()
    return {k: EV.summarise(r) for k, r in rows.items()}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage-a", required=True)
    ap.add_argument("--synth", required=True, nargs="+")
    ap.add_argument("--allen", required=True)
    ap.add_argument("--atlas", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--steps", type=int, default=30000)
    ap.add_argument("--bs", type=int, default=24)
    ap.add_argument("--lr", type=float, default=2e-4)
    ap.add_argument("--warmup", type=int, default=500)
    ap.add_argument("--p-allen", type=float, default=0.25)
    ap.add_argument("--clean-allen", type=float, default=0.25)
    ap.add_argument("--eval-every", type=int, default=5000)
    ap.add_argument("--max-allen-shards", type=int, default=100000)
    ap.add_argument("--atlas-mode", default="nissl", choices=["nissl", "anatomy"])
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    torch.manual_seed(a.seed)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "args.json").write_text(json.dumps(vars(a), indent=1))
    dev = torch.device("cuda")
    torch.backends.cudnn.benchmark = True
    atlas = Atlas(a.atlas, device="cuda")
    synth = Pool([p for s in a.synth for p in sorted(Path(s).glob("train_*.npz"))])
    synth_val = Pool(sorted(Path(a.synth[-1]).glob("val_*.npz")))
    allen = Pool(sorted(Path(a.allen).glob("allen_train_*.npz"))[:a.max_allen_shards], clean_atlas=atlas,
                 max_outside=a.clean_allen)
    allen_val = Pool(sorted(Path(a.allen).glob("allen_val_*.npz")), clean_atlas=atlas, max_outside=a.clean_allen)
    print(f"synth {synth.n}  synth_val {synth_val.n}  allen {allen.n}  allen_val {allen_val.n}", flush=True)
    SB.MODE = a.atlas_mode
    nin = SB.n_in(a.atlas_mode)
    model_a, ck_a = load(a.stage_a, 1, dev)
    model = CoordNet(ck_a["backbone"], pretrained=False, in_chans=nin)
    model.load_state_dict(SB.stem_from_stage_a(ck_a["model"], model.state_dict(), nin))
    model = model.to(dev).to(memory_format=torch.channels_last)
    opt = torch.optim.AdamW(model.parameters(), lr=a.lr, weight_decay=0.05)
    sched = torch.optim.lr_scheduler.LambdaLR(
        opt, lambda s: min(1.0, (s + 1) / a.warmup) * 0.5 * (1 + math.cos(math.pi * min(1.0, s / a.steps))))
    gen = torch.Generator(device=dev)
    gen.manual_seed(a.seed)
    rng = np.random.default_rng(a.seed)
    log = (out / "log.jsonl").open("a")
    cen = torch.from_numpy(SM.cell_centres().astype(np.float32)).to(dev)            # (h, w, 2)
    t0 = time.time()
    for step in range(a.steps + 1):
        n_allen = int(rng.binomial(a.bs, a.p_allen))
        bi = [synth.batch(rng.integers(0, synth.n, a.bs - n_allen), dev)]
        if n_allen:
            bi.append(allen.batch(rng.integers(0, allen.n, n_allen), dev))
        img, co, ti = (torch.cat([b[i] for b in bi]) for i in range(3))
        x, ccf_t, valid, ti_t = augment(img, co, ti, gen)
        with torch.no_grad():
            # each piece: its true affine, perturbed on its own (pieces lie independently on a slide); every pixel
            # follows its nearest piece
            v_np = valid.cpu().numpy()
            pmask, owner, full = [], [], []
            for b in range(v_np.shape[0]):
                lab, keep = SB.piece_labels(v_np[b])
                keep = keep or [0]
                lab2 = np.zeros_like(lab)
                for j, kk in enumerate(keep):
                    m = (lab == kk) if kk else v_np[b]
                    lab2[m] = len(pmask) + 1
                    pmask.append(m)
                    owner.append(b)
                full.append(SB.fill_nearest(lab2))
            pm = torch.from_numpy(np.stack(pmask)).to(dev)
            ow = torch.tensor(owner, device=dev)
            A = SB.fit_affine_t(ccf_t[ow], pm)
            pf = pm.float()
            centre = (cen[None] * pf[..., None]).sum((1, 2)) / pf.sum((1, 2))[:, None].clamp(min=1)
            Ap, warp = SB.perturb(A, centre, gen)
            Cp = SB.pixel_coords(Ap, warp)                                             # (P, H, W, 3)
            idx = (torch.from_numpy(np.stack(full)).to(dev).clamp(min=1) - 1).long()   # (B, H, W) piece index
            C = Cp[idx, torch.arange(SM.SIZE, device=dev)[None, :, None], torch.arange(SM.SIZE, device=dev)[None, None, :]]
            inp = SB.make_inputs(x, C, atlas)
        with torch.autocast("cuda", dtype=torch.bfloat16):
            pred = model(inp.contiguous(memory_format=torch.channels_last))
        loss, parts = laplace_loss(pred, ccf_t, valid, ti_t)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        opt.step()
        sched.step()
        if step % 100 == 0:
            el = time.time() - t0
            rec = {"step": step, "loss": float(loss.detach()), **{k: float(v) for k, v in parts.items()},
                   "img_per_s": (step + 1) * a.bs / max(el, 1e-6), "elapsed_h": el / 3600}
            print(json.dumps(rec), flush=True)
            log.write(json.dumps(rec) + "\n")
            log.flush()
        if step > 0 and (step % a.eval_every == 0 or step == a.steps):
            ev = {"step": step, "synth_val": evaluate_chain(model_a, model, atlas, synth_val, dev),
                  "allen_val": evaluate_chain(model_a, model, atlas, allen_val, dev)}
            print("EVAL", json.dumps(ev), flush=True)
            log.write(json.dumps(ev) + "\n")
            log.flush()
            ck = {"model": model.state_dict(), "backbone": ck_a["backbone"], "in_chans": nin, "stage": "B",
                  "atlas_mode": a.atlas_mode,
                  "step": step, "eval": ev}
            torch.save(ck, out / "last.pt")
            torch.save(ck, out / f"step_{step}.pt")
    print("done", flush=True)


if __name__ == "__main__":
    main()
