"""DEPTH-paper-data item 11 (the slide model): each evaluation set's slides with their truth and a checkpoint's section
map (fp32, slide_model.instances), for scoring against FathomScan's grouping elsewhere; the model's raw output too
for the real slides (the schematic); and example training slides as the training loop lays them out.

Sets: real (tuning + held-out, 25 um, normalised, unsure truth in `ignore`), allen_test_v3, synth_v8c (the v8
preset's validation brains in the v8 layout, val_slides' fixed seed: the set the choice tables call synth v8c).

    python tools/paper_slide_dump.py ckpt out_dir
"""
import os
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from secreg import slide_model as M  # noqa: E402
from secreg import slides as SL  # noqa: E402
from train_slide_seg import load_real, load_series  # noqa: E402

R = Path(os.environ.get("DEPTH_ROOT", "."))
LAY8 = {"p_touch": 0.25, "p_pack_up": 0.25}


def synth(files, n, seed):
    """val_slides' layout (same seed and sizes), keeping the raw image as well as the normalised one."""
    series = load_series(files)
    rng = np.random.default_rng(seed)
    out = []
    for i in range(n):
        sl = SL.compose(rng, series[i % len(series)], int(rng.integers(700, 1000)), int(rng.integers(1400, 2800)),
                        **LAY8)
        out.append((f"slide_{i:03d}", SL.normalise(sl["image"]), sl["section"], None, sl["image"]))
    return out


def main(ckpt, out):
    out = Path(out)
    dev = torch.device("cuda")
    model = M.SlideNet().to(dev)
    model.load_state_dict(torch.load(ckpt, map_location=dev))
    model.eval()
    v8 = sorted((R / "data" / "slide_series_v8").glob("series_*.pkl"))
    sets = {
        "real": [(n, x, s, ign, None) for n, x, s, ign in load_real(R / "data" / "real_slides", "tuning")
                 + load_real(R / "data" / "real_slides", "held-out")],
        "allen_test_v3": [(f.stem, np.load(f)["image"].astype(np.float32), np.load(f)["section"], None, None)
                          for f in sorted((R / "data" / "allen_slides_test_v3").glob("slide_*.npz"))],
        "synth_v8c": synth([p for p in v8 if int(p.stem.split("_")[1]) >= 900000], 40, 12345),
        "train_examples": synth([p for p in v8 if int(p.stem.split("_")[1]) < 900000][:4], 4, 2026_11_05),
    }
    for name, items in sets.items():
        (out / name).mkdir(parents=True, exist_ok=True)
        for stem, x, sec, ign, raw in items:
            h, w = x.shape
            xt = torch.from_numpy(np.pad(x, ((0, (h + 31) // 32 * 32 - h), (0, (w + 31) // 32 * 32 - w))))
            with torch.no_grad():
                pred = model(xt[None, None].to(dev))[0, :, :h, :w].float().cpu().numpy()
            pm = M.instances(pred)
            keep = {"image": x.astype(np.float32), "section": sec.astype(np.int16), "model": pm,
                    "ignore": np.zeros(sec.shape, bool) if ign is None else ign}
            if raw is not None:
                keep["raw"] = raw.astype(np.float32)
            if name in ("real", "train_examples"):
                keep["output"] = pred.astype(np.float16)            # tissue logit, centre logit, offsets (x100 px)
            np.savez_compressed(out / name / f"{stem}.npz", **keep)
        print(name, len(items), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
