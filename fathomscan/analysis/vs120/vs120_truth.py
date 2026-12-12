"""VS120 focus error, like-for-like with FathomScan's (tenx_vs120_stacks.py), for an Extended Data Fig. 10d-style panel.

Each VS120 z-stack's planes are offsets (-12..+12 um, 1 um) about the height the VS120 itself chose for that field, so
the error of the VS120's focus is 0 - truth (FathomScan: scanned height - truth). Truth as tenx_vs120_stacks.py and the
paper: the median of the Brenner, normalized-variance, Tenengrad and Laplacian peaks (parabolic, a measure at a stack
end left out), confident when at least three agree within 6 um, and a block counts when its Brenner contrast is >= 1.5.
Blocks: the 0.49-mm tissue blocks of vs120_sharp.json (tissue >= 0.5, registration NCC >= 0.3, S4_a left out), 385 nm,
half resolution (1.29 um/px). A block whose Brenner peak lies at a stack end has its truth beyond +-12 um: counted as
'beyond', with the sign of that end.
    python vs120_truth.py   -> WORK/vs120_truth.json"""
import json
import sys

import numpy as np

sys.path.insert(0, r"C:\Users\gpurunner")
from vs120_common import WORK, load, metrics, peak  # noqa: E402

B = 384
sh = json.loads((WORK / "vs120_sharp.json").read_text())
use = [r for r in sh["rows"] if r["tissue"] >= 0.5 and r["ncc_reg"] >= 0.3 and r["stack"] != "stack_S4_a"]
rows, cache = [], {}
for r in use:
    tag = r["stack"]
    if tag not in cache:
        cache = {tag: load(tag)}
    ti, st = cache[tag]
    zs = np.asarray(ti["z_um"], float)
    planes = np.asarray(st[0, :, r["y"]:r["y"] + B, r["x"]:r["x"] + B], np.float32)
    ref = {k: [] for k in ("brenner", "normvar", "tenengrad", "laplacian")}
    for p in planes:
        for k, v in metrics(p).items():
            ref[k].append(v)
    best = {k: peak(zs, v) for k, v in ref.items()}
    ok = [b for b, edge in best.values() if not edge]
    med = float(np.median(ok)) if ok else None
    agree = sum(abs(b - med) <= 6.0 for b in ok) if ok else 0
    br = np.asarray(ref["brenner"])
    ib = int(np.argmax(br))
    rows.append({"stack": tag, "slide": r["slide"], "y": r["y"], "x": r["x"],
                 "contrast_brenner": float(br.max() / max(br.min(), 1e-18)), "truth_um": med,
                 "err_um": (0.0 - med) if med is not None else None, "confident": bool(med is not None and agree >= 3),
                 "brenner_end": int(np.sign(zs[ib])) if ib in (0, len(zs) - 1) else 0,
                 "peaks": {k: v[0] for k, v in best.items()}, "edge": {k: v[1] for k, v in best.items()}})
ok = [q for q in rows if q["contrast_brenner"] >= 1.5]
conf = [q for q in ok if q["confident"] and q["brenner_end"] == 0]
beyond = [q for q in ok if q["brenner_end"] != 0]
e = np.array([q["err_um"] for q in conf])
out = {"blocks": len(rows), "contrast_ok": len(ok), "confident": len(conf), "beyond": len(beyond),
       "beyond_sign_err": [-q["brenner_end"] for q in beyond], "rows": rows}
(WORK / "vs120_truth.json").write_text(json.dumps(out))
print(f"{len(rows)} blocks, {len(ok)} with contrast >= 1.5: {len(conf)} confident inside, {len(beyond)} beyond +-12 um, "
      f"{len(ok) - len(conf) - len(beyond)} unresolved")
if e.size:
    print(f"inside: median |err| {np.median(np.abs(e)):.2f} um, signed median {np.median(e):+.2f}, "
          f"in +-2.24 {np.mean(np.abs(e) <= 2.24) * 100:.0f}%")
