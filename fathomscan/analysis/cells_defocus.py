"""What a focus error costs downstream: nuclei detected against defocus (4 October 2026).

    <cp3-venv>/python cells_defocus.py [n_fields=24] [detector=cellpose|spots] [diam=15 flow=0.4 cellprob=0]
                                       [k=4] [out=cells_defocus.json]

The saved 15-ms z-stacks of the example region (stacks15: 108 fields, 385 nm, +/-51 um in 3 um, 2 x 2
binned, 1.69 um per pixel) hold every field at known distances from its in-focus plane (the four-measure
consensus of focus_score_eval_dev.json). In each of the n fields with the most tissue (confident consensus,
inside the stack), the most textured 256 x 256-pixel window of tissue at the in-focus plane is taken, and
at every plane the window is upsampled 3x (bilinear) and segmented with Cellpose's nuclei model (Cellpose
3.x, CPU, diameter 15 upsampled pixels, other parameters default; Stringer et al., Nat. Methods 2021).

Reference: the nuclei found at the plane nearest the consensus. At each offset, recall = the fraction of
reference nuclei matched by a nucleus found there (centroids within 2 native pixels, 3.4 um, one-to-one,
nearest first), and precision = the fraction of nuclei found there that match a reference nucleus. Dense
detections match by chance too, so each plane's chance level is measured by matching the reference to the
same detections shifted by 20-40 px (wrapping inside the window; four shifts), and recall is reported
above chance: (recall - chance) / (1 - chance). The curve and the per-tool expectations use it.
Then each tool's focus errors on the whole slide (headtohead_summary.json: every tissue field of every run,
signed) are turned into the recall to expect, by interpolating the median recall-against-|offset| curve
(beyond the stack's 51 um, the value at 51 um). Writes analysis/cells_defocus.json.
"""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ST = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\stacks15")
H2H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
OPTS = dict(a.split("=", 1) for a in sys.argv[1:])
NF = int(OPTS.get("n_fields", 24))
DET = OPTS.get("detector", "cellpose")
UP, WIN, MATCH_PX = 3, 256, 2.0
DIAM = float(OPTS.get("diam", 15))
FLOW = float(OPTS.get("flow", 0.4))
CELLPROB = float(OPTS.get("cellprob", 0.0))
K = float(OPTS.get("k", 4.0))
OUTNAME = OPTS.get("out", "cells_defocus.json")
stack = json.loads((ST / "stack15_385.json").read_text())
OFFS = np.arange(-stack["half"], stack["half"] + stack["step"] / 2, stack["step"])
z0 = {(f["row"], f["col"]): f["z0"] for f in stack["fields"]}
ev = {(f["row"], f["col"]): f for f in json.loads((HERE / "focus_score_eval_dev.json").read_text())["fields"]}


def frame(rc, d):
    return tifffile.imread(str(ST / "stack15_385_run" / "frames" / f"r{rc[0]:02d}c{rc[1]:02d}_z{d:+05.1f}.tif")).astype(np.float32)


# fields: confident consensus well inside the stack, ranked by tissue at the in-focus plane
cands = []
for rc, e in ev.items():
    if rc not in z0 or not e.get("confident", True):
        continue
    rel = e["consensus"] - z0[rc]
    if abs(rel) > stack["half"] - 12:
        continue
    d0 = float(OFFS[np.argmin(np.abs(OFFS - rel))])
    img = frame(rc, d0)
    tissue = float(np.mean(ndimage.uniform_filter(img, 31) > 2.5 * np.percentile(img, 5)))
    cands.append((tissue, rc, rel, d0))
cands.sort(reverse=True)
chosen = cands[:NF]
if DET == "cellpose":
    from cellpose import models
    model = models.CellposeModel(gpu=False, model_type="nuclei")


def detect(win):
    if DET == "spots":
        # local maxima (3 x 3) of the lightly smoothed window standing above their surroundings (white
        # top-hat, 9 x 9) by K times the pixel noise (MAD of the finest-scale residual)
        sm = ndimage.gaussian_filter(win, 0.8)
        noise = 1.4826 * np.median(np.abs(win - ndimage.gaussian_filter(win, 0.7)))
        top = sm - ndimage.grey_opening(sm, size=(9, 9))
        return np.argwhere((sm == ndimage.maximum_filter(sm, size=3)) & (top > K * noise)).astype(float)
    up = ndimage.zoom(win, UP, order=1)
    m = model.eval(up, diameter=DIAM, channels=[0, 0], flow_threshold=FLOW, cellprob_threshold=CELLPROB)[0]
    n = int(m.max())
    if n == 0:
        return np.zeros((0, 2))
    c = np.array(ndimage.center_of_mass(m > 0, m, range(1, n + 1))) / UP
    return c


def match(ref, det):
    if len(ref) == 0 or len(det) == 0:
        return 0
    tree = cKDTree(det)
    d, j = tree.query(ref, k=1)
    used, n = set(), 0
    for i in np.argsort(d):
        if d[i] <= MATCH_PX and j[i] not in used:
            used.add(j[i])
            n += 1
    return n


fields_out = []
for tissue, rc, rel, d0 in chosen:
    img0 = frame(rc, d0)
    hp = img0 - ndimage.gaussian_filter(img0, 3)
    tex = ndimage.uniform_filter(hp * hp, WIN)
    bright = ndimage.uniform_filter(img0, WIN) >= np.percentile(img0, 60)
    tex[~bright] = -1
    h, w = img0.shape
    tex[:WIN // 2 + 1], tex[-WIN // 2 - 1:], tex[:, :WIN // 2 + 1], tex[:, -WIN // 2 - 1:] = -1, -1, -1, -1
    cy, cx = np.unravel_index(int(np.argmax(tex)), tex.shape)
    sl = (slice(cy - WIN // 2, cy + WIN // 2), slice(cx - WIN // 2, cx + WIN // 2))
    ref = detect(img0[sl])
    rows = []
    for d in OFFS:
        det = ref if d == d0 else detect(frame(rc, d)[sl])
        m = match(ref, det)
        # chance: the same detections shifted by 20-40 px (wrapping inside the window), matched again
        ch = np.mean([match(ref, np.mod(det + np.array(sh), WIN)) for sh in ((23, 0), (0, 29), (31, 37), (-27, 19))])
        rc_ = m / max(len(ref), 1)
        chance = ch / max(len(ref), 1)
        rows.append({"offset_um": float(d - rel), "n": int(len(det)), "recall": rc_,
                     "recall_chance": chance, "recall_corr": (rc_ - chance) / max(1 - chance, 1e-6),
                     "precision": m / max(len(det), 1)})
    fields_out.append({"field": list(rc), "tissue": tissue, "n_ref": int(len(ref)), "window": [int(cy), int(cx)],
                       "planes": rows})
    near = [r for r in rows if abs(r["offset_um"]) <= 10]
    print(f"r{rc[0]:02d}c{rc[1]:02d}: {len(ref)} nuclei in focus; recall within 10 um "
          f"{np.mean([r['recall'] for r in near]):.2f}, at 20-30 um "
          f"{np.mean([r['recall'] for r in rows if 20 <= abs(r['offset_um']) <= 30]):.2f}", flush=True)

# the curve: median over fields of recall in 3-um bins of |offset|
bins = np.arange(0, 54, 3.0)
curve = []
for lo in bins:
    v = [r["recall_corr"] for f in fields_out for r in f["planes"] if lo <= abs(r["offset_um"]) < lo + 3]
    v_raw = [r["recall"] for f in fields_out for r in f["planes"] if lo <= abs(r["offset_um"]) < lo + 3]
    v_ch = [r["recall_chance"] for f in fields_out for r in f["planes"] if lo <= abs(r["offset_um"]) < lo + 3]
    p = [r["precision"] for f in fields_out for r in f["planes"] if lo <= abs(r["offset_um"]) < lo + 3]
    if v:
        curve.append({"abs_offset_um": float(lo + 1.5), "recall_median": float(np.median(v)),
                      "recall_raw_median": float(np.median(v_raw)), "chance_median": float(np.median(v_ch)),
                      "recall_q": [float(np.percentile(v, 25)), float(np.percentile(v, 75))],
                      "precision_median": float(np.median(p)), "n": len(v)})
cx_ = np.array([c["abs_offset_um"] for c in curve])
cy_ = np.array([c["recall_median"] for c in curve])


def expected_recall(err):
    """The curve read at each |error|, anchored at (0, 1): a field focused exactly yields every nucleus found in focus
    (the first bin, 0-3 um, centred at 1.5 um, mixes the reference plane with planes up to 3 um off). Until 2 Dec 2026
    the curve was held flat below 1.5 um, so even a perfectly focused field counted 0.97."""
    a = np.clip(np.abs(err), 0, cx_.max())
    return float(np.mean(np.interp(a, np.r_[0.0, cx_], np.r_[1.0, cy_])))


h2h = json.loads((HERE / "headtohead_summary.json").read_text())
tissue_f = {tuple(int(q) for q in k.split(",")): v
            for k, v in json.loads((H2H / "field_tissue_fraction.json").read_text()).items()}
GROUPS = {"FathomScan": ["fs_1", "fs_2", "fs_3", "fs_4", "fs_5", "md_T1", "md_T2"],
          "verify every field": ["md_N1", "md_N2"], "full sweep every field": ["md_F1", "md_F2"],
          "Launcher, one height": ["launcher_noaf"], "Launcher + AF": ["launcher_af"],
          "Micro-Manager + AF": ["micromanager", "micromanager_all_lamps"]}
runs = {r["tag"]: r for r in h2h["runs"]}
tools = {}
for tool, tags in GROUPS.items():
    errs = [e for t in tags for k, e in runs[t]["errors"].items()
            if tissue_f.get(tuple(int(q) for q in k.split(",")), 0) >= 0.05]
    tools[tool] = {"expected_recall": expected_recall(np.array(errs)), "n_fields": len(errs)}
    print(f"{tool:24s} expected fraction of in-focus nuclei found {100 * tools[tool]['expected_recall']:5.1f}% "
          f"({len(errs)} field-runs)")
out = {"n_fields": len(fields_out), "fields": fields_out, "curve": curve, "tools": tools,
       "params": {"detector": DET, "upsample": UP, "window_px": WIN, "diameter_up_px": DIAM, "flow": FLOW,
                  "cellprob": CELLPROB, "k_noise": K, "match_px": MATCH_PX}}
(HERE / OUTNAME).write_text(json.dumps(out, indent=1))
print("wrote cells_defocus.json")
