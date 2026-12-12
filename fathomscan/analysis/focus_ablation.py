"""Ablation of the focus controller on the saved stacks (4 October 2026).

    python focus_ablation.py [fathomscan code root]

The replay of focus_strategies.py (FathomScan's own AdaptiveFocus state machine and sweep functions run
against the saved 15-ms z-stacks of all 108 fields of the example region, in the scan's order, with a stage
that records the requested height and a camera that returns the saved frame nearest to it), with the
current code and default (trust tolerance 4 um, an audit after every trusted field), and with one part of
the controller taken away at a time:

  no trust           every field verified (the trust tier never engages)
  no audits          once trusted, fields stay trusted until a verify happens to fail (no audit sweeps)
  no prediction      every sweep centred on the previous field's height instead of the spatial prediction
                     (trust then means imaging at the previous field's height)
  no plane           the prediction an inverse-distance mean of the nearest measured fields, never a plane
  no escalation      a verify sweep whose peak lies at its edge, or that does not move, is accepted as is
                     instead of escalating to a full sweep
  no weak-peak clamp a weak verify peak (contrast < 1.5) is applied in full instead of clamped to 6 um

Accuracy against the four-measure consensus plane (focus_score_eval_dev.json): fraction within +/-10 um
(95% bootstrap CI over fields) and median |error|; focus time per field modelled as in focus_strategies.py
(73 ms per frame, 30 ms per sweep). Paired comparison with the full controller over fields: exact McNemar
test on in/out verdicts. Writes analysis/focus_ablation.json.
"""
import json
import os
import sys
from collections import OrderedDict
from pathlib import Path

import numpy as np
import tifffile
from scipy.stats import binomtest, wilcoxon

ROOT = sys.argv[1] if len(sys.argv) > 1 else r"C:\Users\USER\FathomScan"
sys.path.insert(0, ROOT)
from fathomscan import finefocus as ff                      # noqa: E402
from fathomscan.acquisition import STRONG_PEAK, smooth_focus  # noqa: E402
from fathomscan.adaptivefocus import AdaptiveFocus          # noqa: E402

HERE = Path(__file__).resolve().parent
STACK = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\stacks15\stack15_385.json")
RUN = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs\ab_dev1")
DOF, FRAME_S, SWEEP_S = 10.0, 0.073, 0.030
SPAN, STEPS, TOL, AUDIT, SMOOTH = 120.0, 5, 4.0, 1, 6.0
rng = np.random.default_rng(20261004)

st = json.loads(STACK.read_text())
FR = STACK.parent / (STACK.stem + "_run") / "frames"
cons = {(f["row"], f["col"]): f["consensus"]
        for f in json.loads((HERE / "focus_score_eval_dev.json").read_text())["fields"]}
OFFS = np.arange(-st["half"], st["half"] + st["step"] / 2, st["step"])
fields = {(f["row"], f["col"]): f for f in st["fields"]}
acq = json.loads(next((RUN / "scans").glob("scan_*/area1/acquisition.json")).read_text())
order = [(r["row"], r["col"]) for r in acq["records"] if r["channel"] == "385"]

_cache: "OrderedDict" = OrderedDict()


def frame(rc, i):
    """One saved frame, from a capped cache (the whole stack is 22 GB)."""
    key = (rc, i)
    if key in _cache:
        _cache.move_to_end(key)
        return _cache[key]
    img = tifffile.imread(str(FR / f"r{rc[0]:02d}c{rc[1]:02d}_z{OFFS[i]:+05.1f}.tif"))
    _cache[key] = img
    if len(_cache) > 500:
        _cache.popitem(last=False)
    return img


class Stage:
    def __init__(self, rc):
        self.rc = rc
        self.zs = fields[rc]["z0"] + OFFS
        self.z = float(np.median(self.zs))
        self.frames = 0

    def move(self, z):
        self.z = float(z)

    def grab(self):
        self.frames += 1
        return frame(self.rc, int(np.argmin(np.abs(self.zs - self.z))))

    @property
    def limits(self):
        return (float(self.zs[0]), float(self.zs[-1]))


def full(rc, centre):
    s = Stage(rc)
    centre = min(max(centre, s.limits[0]), s.limits[1])
    r = ff.sweep(s.move, s.grab, centre, span_um=SPAN, steps=STEPS, settle_s=0.0, lead_s=0.0, limits=s.limits)
    return r, s.frames


def lazy(rc, centre):
    s = Stage(rc)
    centre = min(max(centre, s.limits[0]), s.limits[1])
    r = ff.sweep_lazy(s.move, s.grab, centre, step_um=15.0, settle_s=0.0, lead_s=0.0, limits=s.limits,
                      early_empty=True)
    return r, s.frames


def run(trust=True, audits=True, prediction=True, plane=True, escalate=True, clamp=True):
    af = AdaptiveFocus(SPAN, STEPS, tol_um=TOL, verify_every=AUDIT if audits else 10 ** 9)
    if not trust:
        af.trust_after = 10 ** 9
    if not plane:
        af._plane = lambda: None
    last = {"z": None}
    if not prediction:
        orig_predict = af.predict

        def predict_prev(x, y):
            if orig_predict(x, y) is None:            # nothing measured nearby yet: learn, as the controller does
                return None
            return last["z"]
        af.predict = predict_prev
    z_prev = fields[order[0]]["z0"]
    out = {}
    for rc in order:
        x, y = fields[rc]["x"], fields[rc]["y"]
        plan = af.plan(x, y)
        if plan.mode == "trust":
            out[rc] = (plan.target_um, 0, "trust")
            z_prev = last["z"] = plan.target_um
            continue
        centre = plan.target_um if plan.known else z_prev
        escalated = False
        if plan.mode == "verify":
            r, frames = lazy(rc, centre)
            if r.empty:
                out[rc] = (centre, frames, "empty")
                z_prev = centre
                continue
            if escalate and (r.at_edge or not r.moved):
                r2, f2 = full(rc, r.best_z if r.at_edge else plan.target_um)
                frames += f2
                r = r2
                escalated = True
        else:
            r, frames = full(rc, centre)
        af.observe(x, y, r.best_z if r.moved else None, predicted_um=plan.target_um if plan.known else None,
                   at_edge=r.at_edge, weak=r.contrast < STRONG_PEAK)
        z = r.best_z
        if plan.mode == "verify" and r.moved and not escalated and clamp:
            z = smooth_focus(r.best_z, plan.target_um, r.contrast, SMOOTH)
        out[rc] = (z, frames, f"{plan.mode}+escalated" if escalated else plan.mode)
        z_prev = last["z"] = z
    return out


def summarise(name, res, ref=None):
    a = np.abs(np.array([res[rc][0] - cons[rc] for rc in order]))
    inside = a <= DOF
    boot = rng.integers(0, len(a), (4000, len(a)))
    frac = inside[boot].mean(axis=1)
    frames = np.array([res[rc][1] for rc in order])
    sweeps = frames > 0
    t_field = frames * FRAME_S + sweeps * SWEEP_S
    per_field_s = float(t_field.mean())
    modes = {}
    for rc in order:
        modes[res[rc][2]] = modes.get(res[rc][2], 0) + 1
    row = {"ablation": name, "focus_s_per_field": per_field_s, "frames_per_field": float(frames.mean()),
           "within_dof": float(inside.mean()), "within_dof_ci": [float(np.percentile(frac, 2.5)),
                                                                   float(np.percentile(frac, 97.5))],
           "median_um": float(np.median(a)), "p90_um": float(np.percentile(a, 90)), "modes": modes,
           "inside": inside.tolist(),
           # 5 Dec 2026: per-field focus time, its 95% CI from the same bootstrap resamples (no new draws)
           "t_field_s": t_field.tolist(),
           "focus_s_ci": [float(np.percentile(t_field[boot].mean(axis=1), 2.5)),
                          float(np.percentile(t_field[boot].mean(axis=1), 97.5))]}
    if ref is not None:
        b = np.array(ref["inside"])
        n01, n10 = int(np.sum(b & ~inside)), int(np.sum(~b & inside))       # lost / gained vs full
        row["vs_full"] = {"lost": n01, "gained": n10,
                          "mcnemar_p": float(binomtest(min(n01, n10), n01 + n10, 0.5).pvalue) if n01 + n10 else 1.0}
        d = t_field - np.array(ref["t_field_s"])                           # paired time, Wilcoxon signed-rank
        row["vs_full"]["time_wilcoxon_p"] = float(wilcoxon(d).pvalue) if np.any(d != 0) else 1.0
    print(f"{name:20s} {per_field_s:5.3f} s/field {row['frames_per_field']:4.2f} frames  in DOF "
          f"{100 * row['within_dof']:5.1f}% [{100 * row['within_dof_ci'][0]:.1f}-{100 * row['within_dof_ci'][1]:.1f}]  "
          f"median {row['median_um']:4.1f} um  p90 {row['p90_um']:4.1f}  {modes}"
          + (f"  lost {row['vs_full']['lost']} gained {row['vs_full']['gained']} P {row['vs_full']['mcnemar_p']:.2g}"
             if ref else ""), flush=True)
    return row


rows = [summarise("full controller", run())]
ref = rows[0]
for name, kw in (("no trust", dict(trust=False)), ("no audits", dict(audits=False)),
                 ("no prediction", dict(prediction=False)), ("no plane", dict(plane=False)),
                 ("no escalation", dict(escalate=False)), ("no weak-peak clamp", dict(clamp=False))):
    rows.append(summarise(name, run(**kw), ref))
(HERE / os.environ.get("ABL_OUT", "focus_ablation.json")).write_text(json.dumps({"code": ROOT, "stack": str(STACK), "rows": rows}, indent=1))
print("wrote focus_ablation.json")
