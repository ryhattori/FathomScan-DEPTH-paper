"""The 10x digital twin (7 Oct 2026): FathomScan's own focus code replayed on saved 10x z-stacks.

    python tenx_replay.py <truth json with saved frames> <records.jsonl of the scan> <code root> [out json]

The z-stack (truth10x.py save=..., 1 um planes, 15 ms, bin 2 - the focus frames' own exposure and binning) was
taken right after the scan at every field. A stage that records the height asked for and a camera that returns
the saved plane nearest to it stand in for the hardware; AdaptiveFocus and finefocus.sweep / sweep_lazy are
imported from the code root and driven with the settings ScanConfig.focus_profile() gives a 10x objective, in
the scan's own field order, as acquisition._adaptive_fine_focus does: learn -> full sweep; verify -> lazy
sweep at the prediction, escalating to a full sweep when it sees no interior peak; empty -> the prediction.

1. Validation: the twin's per-field heights and in-focus fraction against the hardware scan's.
2. Strategies on the same frames: the default (verify every field), trust allowed (tolerance 2 um), the 4x
   settings, a full sweep at every field, focus maps of k x k fields (heights from the truth) interpolated.
Accuracy: within +/-1.9 um of the truth (mean of Brenner and FathomScan-score peaks); frames per field.
"""
import glob
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy.interpolate import griddata

TRUTH = Path(sys.argv[1])
REC = Path(sys.argv[2])
sys.path.insert(0, sys.argv[3])
from fathomscan import finefocus as ff                       # noqa: E402
from fathomscan.acquisition import STRONG_PEAK, ScanConfig, smooth_focus  # noqa: E402
from fathomscan.adaptivefocus import AdaptiveFocus           # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[4]) if len(sys.argv) > 4 else HERE / "tenx_replay.json"
DOF = 1.9
rng = np.random.default_rng(20261007)
T = json.loads(TRUTH.read_text())
FR = Path(T.get("save_dir") or (TRUTH.parent.parent / "stacks10x" / TRUTH.stem.replace("truth_", "").replace("_385", "")))
OFFS = np.arange(-T["half"], T["half"] + T["step"] / 2, T["step"])
fields = {(f["row"], f["col"]): f for f in T["fields"]}
truth = {k: 0.5 * (f["best"]["brenner"] + f["best"]["fathomscan"]) for k, f in fields.items()
         if not f["edge"]["brenner"] and f["contrast"]["brenner"] >= 1.5}
recs = [json.loads(l) for l in open(REC)]
recs = [r for r in recs if r["channel"] == "385"]
order = [(r["row"], r["col"]) for r in recs]
hw = {(r["row"], r["col"]): r["actual_z_um"] for r in recs}


def cfg_for(mag):
    return ScanConfig(corner_a=(0, 0), corner_b=(1, 1), fov_um=(1, 1), channels=[], output_dir=Path("."),
                      fine_focus_span_um=120.0, fine_focus_steps=5, adaptive_tol_um=4.0, objective_mag=mag)


class Planes:
    cache: dict = {}

    @classmethod
    def of(cls, rc):
        if rc not in cls.cache:
            f = fields[rc]
            cls.cache[rc] = [(f["z0"] + float(d), tifffile.imread(str(FR / f"r{rc[0]:02d}c{rc[1]:02d}_z{d:+05.1f}.tif")))
                             for d in OFFS]
        return cls.cache[rc]


class Stage:
    def __init__(self, rc):
        self.planes = Planes.of(rc)
        self.zs = np.array([p[0] for p in self.planes])
        self.z = float(np.median(self.zs))
        self.frames = 0

    def move(self, z):
        self.z = float(z)

    def grab(self):
        self.frames += 1
        return self.planes[int(np.argmin(np.abs(self.zs - self.z)))][1]

    @property
    def limits(self):
        return (float(self.zs[0]), float(self.zs[-1]))


def full(rc, centre, prof):
    s = Stage(rc)
    centre = min(max(centre, s.limits[0]), s.limits[1])
    r = ff.sweep(s.move, s.grab, centre, span_um=120.0, steps=prof["steps"], settle_s=0.0, lead_s=0.0,
                 limits=s.limits, specimen_bin=prof["specimen_bin"])
    return r, s.frames


def lazy(rc, centre, prof):
    s = Stage(rc)
    centre = min(max(centre, s.limits[0]), s.limits[1])
    r = ff.sweep_lazy(s.move, s.grab, centre, step_um=prof["verify_step_um"],
                      max_extensions=prof["verify_extensions"], min_contrast=prof["verify_min_contrast"],
                      settle_s=0.0, lead_s=0.0, limits=s.limits, early_empty=True,
                      specimen_bin=prof["specimen_bin"])
    return r, s.frames


def adaptive(prof, trust):
    af = AdaptiveFocus(120.0, prof["steps"], tol_um=prof["tol_um"], verify_every=1)
    if not trust:
        af.trust_after = 10 ** 9
    z_prev = fields[order[0]]["z0"]
    out = {}
    for rc in order:
        f = fields[rc]
        plan = af.plan(f["x"], f["y"])
        if plan.mode == "trust":
            out[rc] = (plan.target_um, 0, "trust")
            z_prev = plan.target_um
            continue
        centre = plan.target_um if plan.known else z_prev
        if plan.mode == "verify":
            r, n = lazy(rc, centre, prof)
            mode = "verify"
            if r.empty:
                af.observe(f["x"], f["y"], None)
                out[rc] = (centre, n, "empty")
                z_prev = centre
                continue
            if not r.moved:
                r2, n2 = full(rc, r.best_z if r.at_edge else centre, prof)
                r, n, mode = r2, n + n2, "escalated"
        else:
            r, n = full(rc, centre, prof)
            mode = "learn"
        measured = r.best_z if r.moved else None
        af.observe(f["x"], f["y"], measured, predicted_um=plan.target_um if plan.known else None,
                   at_edge=r.at_edge, weak=r.contrast < STRONG_PEAK)
        z = r.best_z if r.moved else centre
        if plan.mode == "verify" and r.moved and mode == "verify":
            z = smooth_focus(r.best_z, plan.target_um, r.contrast, 6.0)
        out[rc] = (z, n, mode)
        z_prev = z
    return out


def score(res):
    e = np.array([res[k][0] - truth[k] for k in truth if k in res])
    a = np.abs(e) <= DOF
    b = [np.mean(rng.choice(a, a.size)) for _ in range(2000)]
    return {"in_dof": float(a.mean()), "ci95": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))],
            "median_abs_um": float(np.median(np.abs(e))), "within5": float(np.mean(np.abs(e) <= 5)),
            "signed_median_um": float(np.median(e)),
            "frames_per_field": float(np.mean([res[k][1] for k in res])), "n": int(e.size)}


out = {"truth": str(TRUTH), "records": str(REC), "dof_um": DOF}
p10 = cfg_for(10.0).focus_profile()
p4 = cfg_for(4.0).focus_profile()
out["profile_10x"] = p10
res = {"default (verify every field)": adaptive(p10, trust=False),
       "trust allowed (tol 2 um)": adaptive(p10, trust=True),
       "4x settings": adaptive(p4, trust=True)}
sweep_all = {}
for rc in order:
    r, n = full(rc, fields[rc]["z0"], p10)
    sweep_all[rc] = (r.best_z if r.moved else fields[rc]["z0"], n, "full")
res["full sweep every field"] = sweep_all
# validation against the hardware scan
tw = res["default (verify every field)"]
d = np.array([tw[k][0] - hw[k] for k in truth])
out["validation"] = {"twin_minus_hardware_median_abs_um": float(np.median(np.abs(d))),
                     "within_1um": float(np.mean(np.abs(d) <= 1.0)),
                     "hardware": score({k: (hw[k], 0, "") for k in hw}), "twin": score(tw)}
print("validation:", json.dumps(out["validation"], indent=None))
# focus maps from the truth, k x k evenly spaced fields
keys = sorted(truth)
rows, cols = sorted({k[0] for k in keys}), sorted({k[1] for k in keys})
for k in (2, 3, 4):
    pts = []
    for r in np.linspace(min(rows), max(rows), k):
        for c in np.linspace(min(cols), max(cols), k):
            q = min(keys, key=lambda q: (q[0] - r) ** 2 + (q[1] - c) ** 2)
            if q not in pts:
                pts.append(q)
    P = np.array([[fields[q]["x"], fields[q]["y"]] for q in pts]); V = np.array([truth[q] for q in pts])
    Q = np.array([[fields[q]["x"], fields[q]["y"]] for q in keys])
    lin = griddata(P, V, Q, method="linear"); near = griddata(P, V, Q, method="nearest")
    pred = np.where(np.isnan(lin), near, lin)
    res[f"map {k}x{k} (perfect heights)"] = {q: (float(z), len(pts) * p10["steps"] / len(keys), "map")
                                             for q, z in zip(keys, pred)}
out["strategies"] = {}
for name, r in res.items():
    s = score(r)
    out["strategies"][name] = s
    print(f"{name:32s} in DOF {100 * s['in_dof']:5.1f}% [{100 * s['ci95'][0]:.0f}-{100 * s['ci95'][1]:.0f}]  "
          f"median {s['median_abs_um']:4.1f} um  <=5 {100 * s['within5']:4.0f}%  frames/field {s['frames_per_field']:4.1f}  "
          f"bias {s['signed_median_um']:+.1f}")
OUT.write_text(json.dumps(out, indent=1))
