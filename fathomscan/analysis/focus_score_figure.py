"""Data for Extended Data Fig. 5 (the focus score), from the saved stacks and the A/B.

    python focus_score_figure.py

Writes
  figures/assets/focus_examples.npz  three tissue-edge fields, the same crop at
      the height the earlier score peaked at and at the four measures' consensus
  analysis/focus_blocks.json         per block of one such field: brightness and
      the block's own best plane; and over every field where the earlier score
      missed, the same by brightness tercile
  analysis/ab_focus_errors.json      |imaging height - ground truth| (Brenner)
      for every field of the six A/B runs, by arm
"""
import glob
import json
import sys
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
# the release whose score is examined: code/61b3fb2 is `git archive 61b3fb2 fathomscan`
sys.path.insert(0, str(HERE.parent / "code" / "61b3fb2"))
from fathomscan import finefocus as ff  # noqa: E402

ST = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\stacks15")
RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
stack = json.loads((ST / "stack15_385.json").read_text())
ev = {(f["row"], f["col"]): f for f in json.loads((HERE / "focus_score_eval_release.json").read_text())["fields"]}
OFFS = np.arange(-stack["half"], stack["half"] + stack["step"] / 2, stack["step"])


def frame(rc, d):
    return tifffile.imread(str(ST / "stack15_385_run" / "frames" / f"r{rc[0]:02d}c{rc[1]:02d}_z{d:+05.1f}.tif"))


def nearest(z0, z):
    return float(OFFS[int(np.argmin(np.abs(OFFS - (z - z0))))])


# ---- a: crops at the two planes
EXAMPLES = [(4, 3), (3, 4), (8, 1)]
crops, info = {}, []
for rc in EXAMPLES:
    f = next(x for x in stack["fields"] if (x["row"], x["col"]) == rc)
    e = ev[rc]
    d_old, d_cons = nearest(f["z0"], e["stack_best"]["current"]), nearest(f["z0"], e["consensus"])
    a, b = frame(rc, d_old).astype(np.float32), frame(rc, d_cons).astype(np.float32)
    # the most textured 400 x 400 window of the in-focus frame
    from scipy import ndimage as ndi
    hp = b - ndi.gaussian_filter(b, 6)
    tex = ndi.uniform_filter(hp * hp, 200)
    tex[:200, :], tex[-200:, :], tex[:, :200], tex[:, -200:] = 0, 0, 0, 0
    cy, cx = np.unravel_index(int(np.argmax(tex)), tex.shape)
    sl = (slice(cy - 200, cy + 200), slice(cx - 200, cx + 200))
    lo, hi = np.percentile(np.concatenate([a[sl].ravel(), b[sl].ravel()]), [0.5, 99.7])
    for name, img in (("old", a), ("cons", b)):
        crops[f"r{rc[0]:02d}c{rc[1]:02d}_{name}"] = (np.clip((img[sl] - lo) / (hi - lo), 0, 1) * 255).astype(np.uint8)
    info.append({"field": f"r{rc[0]:02d}c{rc[1]:02d}", "old_minus_consensus_um": e["stack_best"]["current"] - e["consensus"],
                 "plane_old_um": d_old, "plane_cons_um": d_cons})
np.savez_compressed(HERE.parent / "figures" / "assets" / "focus_examples.npz", **crops)
(HERE.parent / "figures" / "assets" / "focus_examples.json").write_text(json.dumps(info, indent=1))


# ---- b: the blocks
def blocks(rc):
    f = next(x for x in stack["fields"] if (x["row"], x["col"]) == rc)
    tabs = [ff._score_tables(ff._reduce(frame(rc, d))) for d in OFFS]
    zs = f["z0"] + OFFS
    ones = np.ones((ff.GRID, ff.GRID), bool)
    rough = [ff.sharpness_from_tables(t, ones) for t in tabs]
    k = int(np.argmax(rough))
    mask = ff.specimen_mask(ff._reduce(frame(rc, OFFS[k])))
    eb = np.array([t[0] for t in tabs])
    mb = np.array([t[1] for t in tabs])
    floor = np.maximum(np.array([t[2] for t in tabs]) * 0.5, 1.0)[:, None, None]
    norm = eb / np.maximum(mb, floor) ** 2
    own = zs[np.argmax(norm, axis=0)] - ev[rc]["consensus"]
    rng = eb.max(axis=0) / np.maximum(eb.min(axis=0), 1e-9)
    return mask, mb[k], own, rng


mask, bright, own, rng = blocks((4, 3))
example = {"field": "r04c03", "brightness": bright[mask].tolist(), "own_best_um": own[mask].tolist(),
           "focus_range": rng[mask].tolist()}
missed = [rc for rc, e in ev.items() if abs(e["stack_best"]["current"] - e["consensus"]) > 10]
terciles = {"dim": [], "middle": [], "bright": []}
for rc in missed:
    m, b, o, _ = blocks(rc)
    order = np.argsort(b[m])
    ob = o[m][order]
    n3 = len(ob) // 3
    for name, part in (("dim", ob[:n3]), ("middle", ob[n3:2 * n3]), ("bright", ob[2 * n3:])):
        terciles[name].append(float(np.median(part)))
(HERE / "focus_blocks.json").write_text(json.dumps(
    {"example": example, "missed_fields": len(missed),
     "tercile_own_best_um": {k: v for k, v in terciles.items()}}, indent=1))
print(f"{len(missed)} fields where the earlier score peaked >10 um from the consensus; "
      + ", ".join(f"{k} blocks' own best plane median {np.median(v):+.1f} um" for k, v in terciles.items()))

# ---- d: the A/B errors
truth = {(f["row"], f["col"]): f for f in json.loads(
    (HERE.parent / "benchmark" / "replicate" / "truth_ab_385.json").read_text())["fields"]}
arms = {"release": [], "pooled": []}
for i in (1, 2, 3):
    for tag, arm in ((f"ab_rel{i}", "release"), (f"ab_dev{i}", "pooled")):
        acq = json.loads(Path(glob.glob(str(RUNS / tag / "scans" / "scan_*" / "area1" / "acquisition.json"))[0]).read_text())
        for r in acq["records"]:
            if r["channel"] != "385":
                continue
            t = truth[(r["row"], r["col"])]
            if t["edge"]["brenner"] or t["contrast"]["brenner"] < 1.2:
                continue
            arms[arm].append({"tag": tag, "tier": r["fine_focus_mode"],
                              "err": abs(r["actual_z_um"] - t["best"]["brenner"])})
(HERE / "ab_focus_errors.json").write_text(json.dumps(arms, indent=1))
for arm, v in arms.items():
    e = np.array([x["err"] for x in v])
    print(f"{arm}: n {len(e)}, median {np.median(e):.1f} um, within 10 um {100 * np.mean(e <= 10):.0f}%")
