"""Which focus score should FathomScan's sweeps use? An offline test on saved stacks.

    python focus_score_eval.py <stack json> <fathomscan code root> [out json]

With the release as the code root, "current" is the release's score; with a
development tree, it is that tree's score and mask exactly as they ship.

The stacks (experiments/zstack_truth.py save=1, 15 ms like the scan's focus
sweeps, bin 2) hold every plane of every field, so FathomScan's REAL sweep
functions can be run against them: a fake stage records the height asked for
and a fake camera returns the saved frame nearest to it. Each candidate score
is swapped into finefocus for the run, so it takes exactly the decisions it
would take in a scan - its mask, its contrast gates, its parabola - and the
height it settles on is compared with a reference plane.

The reference is not any one of the candidates: per field, the median of four
standard focus measures computed on the full frames (Brenner, normalised
variance, Tenengrad, Laplacian energy), kept only where at least three of
them agree to within 6 um ("confident"). A candidate that simply IS one of
the four does not get to define the answer alone.

Sweeps are started at the reference plane offset by -30..+30 um (the verify
sweep at 0 and +/-15, the full sweep at 0 and +/-30), and at the height the
release actually imaged each field in tonight's runs (rep1-3), which is where
the old score settled - the case that matters most.

Writes analysis/focus_score_eval.json, or [out json].
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage as ndi

STACK = Path(sys.argv[1])
sys.path.insert(0, sys.argv[2])
from fathomscan import finefocus as ff                   # noqa: E402

HERE = Path(__file__).resolve().parent
RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
DOF = 10.0
st = json.loads(STACK.read_text())
FR = STACK.parent / (STACK.stem + "_run") / "frames"
STEP, HALF = st["step"], st["half"]


def block2(a):
    h, w = (a.shape[0] // 2) * 2, (a.shape[1] // 2) * 2
    a = a[:h, :w].astype(np.float32)
    return 0.25 * (a[0::2, 0::2] + a[1::2, 0::2] + a[0::2, 1::2] + a[1::2, 1::2])


def reference_metrics(frame):
    b = block2(frame)
    m = float(b.mean()) or 1.0
    gx, gy = ndi.sobel(b, 1), ndi.sobel(b, 0)
    return {"brenner": float(np.mean((b[:, 2:] - b[:, :-2]) ** 2)) / (m * m),
            "normvar": float(b.var()) / m,
            "tenengrad": float(np.mean(gx * gx + gy * gy)) / (m * m),
            "laplacian": float(np.mean(ndi.laplace(b) ** 2)) / (m * m)}


def peak(zs, vals):
    v = np.asarray(vals, float)
    i = int(np.argmax(v))
    if i == 0 or i == len(v) - 1:
        return float(zs[i]), True
    lo, mid, hi = (np.log(x) if x > 0 else x for x in v[i - 1:i + 2])
    d = 2 * mid - lo - hi
    off = 0.5 * (hi - lo) / d if abs(d) > 1e-12 else 0.0
    return float(zs[i] + off * (zs[1] - zs[0])), False


# ---- the candidates, as (score_tables, from_tables) pairs finefocus can use.
# The release's own pair is held here: run_sweep swaps the module's names out.
ORIG_TABLES, ORIG_FROM = ff._score_tables, ff.sharpness_from_tables


def tables_current(r):
    return ORIG_TABLES(r)


def from_current(t, mask):
    return ORIG_FROM(t, mask)


def from_global(t, mask):
    """Same gradient as today, pooled over the tissue blocks and normalised
    once by their mean brightness, not block by block."""
    eb, mb, _mean = t
    sel = mask & (mb > 0)
    if not sel.any():
        return 0.0
    m = float(mb[sel].mean())
    return float(eb[sel].mean()) / (m * m) if m > 0 else 0.0


def tables_brenner(r):
    a = np.asarray(r, np.float32)
    d = np.zeros_like(a)
    d[:, 1:-1] = (a[:, 2:] - a[:, :-2]) ** 2
    eb = ff._blocks(d, ff.GRID).mean(axis=(2, 3))
    mb = ff._blocks(a, ff.GRID).mean(axis=(2, 3))
    return eb, mb, float(a.mean())


CANDIDATES = {"current": (tables_current, from_current),
              "global-gradient": (tables_current, from_global),
              "brenner-masked": (tables_brenner, from_global)}


class FakeScope:
    """Serves the saved plane nearest to the height last asked for."""

    def __init__(self, planes):
        self.planes = planes                  # [(z, frame)] sorted by z
        self.z = planes[len(planes) // 2][0]

    def move(self, z):
        self.z = float(z)

    def grab(self):
        zs = [p[0] for p in self.planes]
        return self.planes[int(np.argmin([abs(q - self.z) for q in zs]))][1]


def run_sweep(kind, planes, centre, cand):
    tabf, fromf = CANDIDATES[cand]
    saved = ff._score_tables, ff.sharpness_from_tables
    ff._score_tables, ff.sharpness_from_tables = tabf, fromf
    try:
        fake = FakeScope(planes)
        limits = (planes[0][0], planes[-1][0])
        if kind == "verify":
            res = ff.sweep_lazy(fake.move, fake.grab, centre, step_um=15.0, max_extensions=2,
                                settle_s=0.0, lead_s=0.0, limits=limits)
        else:
            res = ff.sweep(fake.move, fake.grab, centre, span_um=120.0, steps=5,
                           settle_s=0.0, lead_s=0.0, limits=limits)
    finally:
        ff._score_tables, ff.sharpness_from_tables = saved
    return res


# where the release imaged each field tonight
imaged = {}
for tag in ("rep1", "rep2", "rep3"):
    acq = json.loads(next((RUNS / tag / "scans").glob("scan_*/area1/acquisition.json")).read_text())
    for r in acq["records"]:
        if r["channel"] == "385":
            imaged.setdefault((r["row"], r["col"]), []).append(r["actual_z_um"])

t0 = time.perf_counter()
fields = []
for n, f in enumerate(st["fields"]):
    z0 = f["z0"]
    offs = np.arange(-HALF, HALF + STEP / 2, STEP)
    planes, ref = [], {k: [] for k in ("brenner", "normvar", "tenengrad", "laplacian")}
    stack_scores = {c: [] for c in CANDIDATES}
    for d in offs:
        p = FR / f"r{f['row']:02d}c{f['col']:02d}_z{d:+05.1f}.tif"
        if not p.exists():
            continue
        fr = tifffile.imread(str(p))
        z = z0 + float(d)
        planes.append((z, fr))
        for k, v in reference_metrics(fr).items():
            ref[k].append(v)
    zs = [p[0] for p in planes]
    best = {k: peak(zs, v) for k, v in ref.items()}
    ok = [b for b, edge in best.values() if not edge]
    med = float(np.median(ok)) if ok else None
    agree = sum(abs(b - med) <= 6.0 for b in ok) if ok else 0
    entry = {"row": f["row"], "col": f["col"], "z0": z0, "reference": {k: v[0] for k, v in best.items()},
             "reference_edge": {k: v[1] for k, v in best.items()},
             "consensus": med, "confident": bool(med is not None and agree >= 3),
             "contrast_brenner": float(max(ref["brenner"]) / max(min(ref["brenner"]), 1e-18)),
             "sweeps": {}}
    # each candidate's whole-stack curve, with one mask for the stack (as a sweep would)
    for c, (tabf, fromf) in CANDIDATES.items():
        reduced = [ff._reduce(fr) for _, fr in planes]
        tabs = [tabf(r) for r in reduced]
        ones = np.ones((ff.GRID, ff.GRID), bool)
        rough = [fromf(t, ones) for t in tabs]
        mask = ff.specimen_mask(reduced[int(np.argmax(rough))])
        stack_scores[c] = [fromf(t, mask) for t in tabs]
        entry.setdefault("stack_best", {})[c] = peak(zs, stack_scores[c])[0]
    if med is not None:
        starts = [("verify", med + o) for o in (-15.0, 0.0, 15.0)] + \
                 [("full", med + o) for o in (-30.0, 0.0, 30.0)] + \
                 [("verify_at_imaged", float(np.median(imaged[(f["row"], f["col"])])))]
        for kind, centre in starts:
            centre = min(max(centre, zs[0]), zs[-1])
            for c in CANDIDATES:
                res = run_sweep("verify" if kind.startswith("verify") else "full", planes, centre, c)
                entry["sweeps"].setdefault(c, []).append(
                    {"kind": kind, "centre": centre, "z": res.best_z, "moved": res.moved,
                     "contrast": res.contrast, "err": res.best_z - med})
    fields.append(entry)
    if (n + 1) % 12 == 0:
        print(f"[{n + 1}/{len(st['fields'])}] {time.perf_counter() - t0:.0f} s", flush=True)

conf = [e for e in fields if e["confident"]]
print(f"\n{len(conf)} of {len(fields)} fields have a confident reference "
      f"(>=3 of 4 standard measures within 6 um)")
print("reference measures vs consensus, |dz| median / within DOF:")
for k in ("brenner", "normvar", "tenengrad", "laplacian"):
    e = [abs(x["reference"][k] - x["consensus"]) for x in conf]
    print(f"  {k:10s} {np.median(e):5.1f} um  {100 * np.mean([v <= DOF for v in e]):3.0f}%")
print("whole-stack peak of each candidate vs consensus:")
summary = {}
for c in CANDIDATES:
    e = [abs(x["stack_best"][c] - x["consensus"]) for x in conf]
    print(f"  {c:16s} {np.median(e):5.1f} um  {100 * np.mean([v <= DOF for v in e]):3.0f}% within DOF")
    summary[c] = {"stack_median_um": float(np.median(e)), "stack_within_dof": float(np.mean([v <= DOF for v in e]))}
print("simulated sweeps (FathomScan's own sweep code) vs consensus, within DOF / median |dz|:")
for kind in ("verify", "full", "verify_at_imaged"):
    line = f"  {kind:16s}"
    for c in CANDIDATES:
        e = [abs(s["err"]) for x in conf for s in x["sweeps"][c] if s["kind"] == kind]
        mv = [s["moved"] for x in conf for s in x["sweeps"][c] if s["kind"] == kind]
        line += f" | {c}: {100 * np.mean([v <= DOF for v in e]):3.0f}% {np.median(e):4.1f} um (moved {100 * np.mean(mv):3.0f}%)"
        summary[c][kind] = {"within_dof": float(np.mean([v <= DOF for v in e])), "median_um": float(np.median(e)),
                            "moved": float(np.mean(mv))}
    print(line)
OUT = Path(sys.argv[3]) if len(sys.argv) > 3 else HERE / "focus_score_eval.json"
OUT.write_text(json.dumps({"stack": str(STACK), "code": sys.argv[2], "summary": summary,
                                                          "fields": fields}, indent=1))
