"""Focus strategies compared on the saved stacks: accuracy against focus time.

    python focus_strategies.py <stack json> <fathomscan code root> [out json]

A digital twin of a scan: FathomScan's own AdaptiveFocus state machine and
sweep functions (imported from the code root) are run against the saved
z-stacks of all 108 fields, visiting them in the order the scan visits them,
with a stage that records the height asked for and a camera that returns the
saved frame nearest to it. The acquisition's per-field logic is reproduced:
trust -> the prediction, no frames; verify -> a lazy sweep at the prediction
(15 um steps, up to two extensions); learn -> a full sweep (120 um, 5 steps);
a verify that sees no interior peak escalates to a full sweep; a weak verify
peak (contrast < 1.5) is clamped to within 6 um of the prediction.

The twin is checked against the hardware first (the same strategy measured
on the microscope: 89 % within the depth of field, 60 trusted fields), then
the alternatives a reader would consider are run through the same frames:
verify every field, sweep every field, focus maps of k x k points with
interpolation, a plane through three points, one height for all.

Accuracy: the fraction of fields whose imaged height lies within +/-10 um of
the four-measure consensus plane (focus_score_eval.py); 95 % CI by bootstrap
over fields (2,000 resamples). Focus time per field: frames x 73 ms (a
5-frame full sweep measured 365 ms, 29 Sep) plus 30 ms per sweep; a focus-map
point costs a full sweep and a 0.13-s move, spread over the 108 fields.
"""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile

STACK = Path(sys.argv[1])
sys.path.insert(0, sys.argv[2])
from fathomscan import finefocus as ff                      # noqa: E402
from fathomscan.acquisition import STRONG_PEAK, smooth_focus  # noqa: E402
from fathomscan.adaptivefocus import AdaptiveFocus          # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[3]) if len(sys.argv) > 3 else HERE / "focus_strategies.json"
RUN = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs\ab_dev1")
DOF, FRAME_S, SWEEP_S, MAP_MOVE_S = 10.0, 0.073, 0.030, 0.13
SPAN, STEPS, TOL, AUDIT, SMOOTH = 120.0, 5, 4.0, 4, 6.0     # the user's saved settings
rng = np.random.default_rng(20261001)

st = json.loads(STACK.read_text())
FR = STACK.parent / (STACK.stem + "_run") / "frames"
cons = {(f["row"], f["col"]): f["consensus"]
        for f in json.loads((HERE / "focus_score_eval_dev.json").read_text())["fields"]}
OFFS = np.arange(-st["half"], st["half"] + st["step"] / 2, st["step"])
fields = {(f["row"], f["col"]): f for f in st["fields"]}
acq = json.loads(next((RUN / "scans").glob("scan_*/area1/acquisition.json")).read_text())
order = [(r["row"], r["col"]) for r in acq["records"] if r["channel"] == "385"]


class Planes:
    """Saved frames of one field, loaded on first use."""
    cache: dict = {}

    @classmethod
    def of(cls, rc):
        if rc not in cls.cache:
            f = fields[rc]
            cls.cache[rc] = [(f["z0"] + float(d), tifffile.imread(str(
                FR / f"r{rc[0]:02d}c{rc[1]:02d}_z{d:+05.1f}.tif"))) for d in OFFS]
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


def full(rc, centre):
    s = Stage(rc)
    centre = min(max(centre, s.limits[0]), s.limits[1])
    r = ff.sweep(s.move, s.grab, centre, span_um=SPAN, steps=STEPS, settle_s=0.0, lead_s=0.0,
                 limits=s.limits)
    return r, s.frames


def lazy(rc, centre):
    s = Stage(rc)
    centre = min(max(centre, s.limits[0]), s.limits[1])
    r = ff.sweep_lazy(s.move, s.grab, centre, step_um=15.0, settle_s=0.0, lead_s=0.0,
                      limits=s.limits, early_empty=True)
    return r, s.frames


def adaptive(trust=True):
    """The scan's own logic, field by field, in the scan's order."""
    af = AdaptiveFocus(SPAN, STEPS, tol_um=TOL, verify_every=AUDIT)
    if not trust:
        af.trust_after = 10 ** 9
    z_prev = fields[order[0]]["z0"]
    out = {}
    for rc in order:
        x, y = fields[rc]["x"], fields[rc]["y"]
        plan = af.plan(x, y)
        frames = 0
        if plan.mode == "trust":
            out[rc] = (plan.target_um, 0, "trust")
            z_prev = plan.target_um
            continue
        centre = plan.target_um if plan.known else z_prev
        if plan.mode == "verify":
            r, frames = lazy(rc, centre)
            if r.empty:
                out[rc] = (centre, frames, "empty")
                z_prev = centre
                continue
            escalated = r.at_edge or not r.moved
            if escalated:
                r2, f2 = full(rc, r.best_z if r.at_edge else plan.target_um)
                frames += f2
                r = r2
        else:
            r, frames = full(rc, centre)
            escalated = False
        measured = r.best_z if r.moved else None
        af.observe(x, y, measured, predicted_um=plan.target_um if plan.known else None,
                   at_edge=r.at_edge, weak=r.contrast < STRONG_PEAK)
        z = r.best_z
        if plan.mode == "verify" and r.moved and not escalated:
            z = smooth_focus(r.best_z, plan.target_um, r.contrast, SMOOTH)
        mode = f"{plan.mode}+escalated" if escalated else plan.mode
        out[rc] = (z, frames, mode)
        z_prev = z
    return out


def every_field():
    out, z_prev = {}, fields[order[0]]["z0"]
    for rc in order:
        r, frames = full(rc, z_prev)
        out[rc] = (r.best_z, frames, "full")
        z_prev = r.best_z
    return out


def focus_map(k):
    """k x k evenly spread points swept first, then interpolated (linear,
    nearest outside the hull) - as a focus map is used."""
    from scipy.interpolate import griddata
    rows = sorted({rc[0] for rc in order})
    cols = sorted({rc[1] for rc in order})
    pick = {(rows[round(i * (len(rows) - 1) / max(k - 1, 1))], cols[round(j * (len(cols) - 1) / max(k - 1, 1))])
            for i in range(k) for j in range(k)} if k > 1 else {(rows[len(rows) // 2], cols[len(cols) // 2])}
    pts, vals = [], []
    for rc in pick:
        r, _ = full(rc, fields[rc]["z0"])
        pts.append((fields[rc]["x"], fields[rc]["y"]))
        vals.append(r.best_z)
    pts, vals = np.array(pts), np.array(vals)
    xy = np.array([(fields[rc]["x"], fields[rc]["y"]) for rc in order])
    if len(pick) >= 3:
        z = griddata(pts, vals, xy, method="linear")
        zn = griddata(pts, vals, xy, method="nearest")
        z = np.where(np.isnan(z), zn, z)
    else:
        z = np.full(len(order), vals.mean())
    per_field = len(pick) * (STEPS * FRAME_S + SWEEP_S + MAP_MOVE_S) / len(order)
    return {rc: (float(zz), None, f"map{k}") for rc, zz in zip(order, z)}, per_field


def summarise(name, res, per_field_s=None):
    err = np.array([res[rc][0] - cons[rc] for rc in order])
    a = np.abs(err)
    inside = a <= DOF
    boot = rng.integers(0, len(a), (2000, len(a)))
    frac = inside[boot].mean(axis=1)
    med = np.median(a[boot], axis=1)
    if per_field_s is None:
        frames = np.array([res[rc][1] for rc in order])
        sweeps = np.array([res[rc][1] > 0 for rc in order])
        per_field_s = float((frames * FRAME_S + sweeps * SWEEP_S).mean())
    modes = {}
    for rc in order:
        modes[res[rc][2]] = modes.get(res[rc][2], 0) + 1
    row = {"strategy": name, "focus_s_per_field": per_field_s,
           "within_dof": float(inside.mean()), "within_dof_ci": [float(np.percentile(frac, 2.5)),
                                                                   float(np.percentile(frac, 97.5))],
           "median_um": float(np.median(a)), "median_ci": [float(np.percentile(med, 2.5)),
                                                           float(np.percentile(med, 97.5))],
           "p90_um": float(np.percentile(a, 90)), "modes": modes}
    print(f"{name:28s} {per_field_s:5.3f} s/field  in DOF {100 * row['within_dof']:5.1f}% "
          f"[{100 * row['within_dof_ci'][0]:.1f}, {100 * row['within_dof_ci'][1]:.1f}]  "
          f"median {row['median_um']:4.1f} um [{row['median_ci'][0]:.1f}, {row['median_ci'][1]:.1f}]  {modes}",
          flush=True)
    return row


rows = []
rows.append(summarise("FathomScan (twin, default)", adaptive(True)))
rows.append(summarise("verify every field (twin)", adaptive(False)))
rows.append(summarise("full sweep every field", every_field()))
for k in (1, 2, 3, 4, 5, 6):
    res, t = focus_map(k)
    rows.append(summarise(f"focus map {k}x{k}" if k > 1 else "one height (central field)", res, t))
OUT.write_text(json.dumps({"stack": str(STACK), "order": "ab_dev1", "rows": rows}, indent=1))

# ---- the trade-off the trust tier makes: tolerance and audit cadence
frontier = []
for tol in (1.0, 2.0, 3.0, 4.0, 6.0):
    for every in (1, 2, 4):
        TOL, AUDIT = tol, every
        frontier.append(dict(tol_um=tol, verify_every=every,
                             **summarise(f"trust, tol {tol:g} um, audit every {every}", adaptive(True))))
TOL, AUDIT = 4.0, 4
d = json.loads(OUT.read_text())
d["frontier"] = frontier
OUT.write_text(json.dumps(d, indent=1))
