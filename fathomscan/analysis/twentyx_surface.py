"""The in-focus surface at 20x/0.75, measured (7 Oct 2026) - tenx_surface.py for the 20x campaign.

    python twentyx_surface.py  -> twentyx_surface.json

Truths: 0.5-um stacks on a checkerboard of fields of sections 11 (one truth after three scans), 9 and 5; the
nugget is the scatter of two truths of the same 42 fields of section 9 (s9_hold, s9_stack, 45 min apart).
Neighbour prediction uses the already-scanned 8-neighbours that have a truth (diagonals, on a checkerboard).

Original (10x) description:
The in-focus surface at 10x, measured (6 Oct 2026): tests focus_surface.py's extrapolation.

Truths: 1-um z-stacks at every field of sections 8 (three, from s8_rep1-3, averaged after removing each one's
common offset), 5 and 9 (one each); a field's height = mean of its Brenner and FathomScan-score peaks (the
truth used for scoring the 10x runs); fields with the peak on the stack's edge or Brenner contrast < 1.5 left
out. Per section and pooled:
  noise       s.d. of the section-8 truths against each other (the nugget)
  variogram   semivariance against lag for field pairs (0.9-10 mm)
  neighbours  held-out prediction from the mean of the already-scanned 8-neighbours (serpentine order),
              the 4x analysis's strategy: s.d., median |error|, fraction within +/-1.9 um
  frames      focus frames per field the scans actually took (records: learn = full sweep, verify = its own
              frame count, escalation = verify + full sweep, empty = 2)
"""
import glob
import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
import os
ROOTS = [Path(os.environ.get("CAMPAIGN20X", r"E:\Ryoma\FathomScan-data\obj20x_campaign2")),
         Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\obj20x_2026-10-07")]
DOF = 0.66
FULL_STEPS = 25
rng = np.random.default_rng(1)


def find(rel):
    for r in ROOTS:
        hits = glob.glob(str(r / rel))
        if hits:
            return hits[0]
    raise FileNotFoundError(rel)


def truth(tag):
    d = json.loads(Path(find(f"truth/truth_{tag}_385.json")).read_text())
    z, pos = {}, {}
    for f in d["fields"]:
        k = (f["row"], f["col"])
        pos[k] = (f["x"] / 1000.0, f["y"] / 1000.0)
        if not f["edge"]["brenner"] and f["contrast"]["brenner"] >= 1.5:
            z[k] = 0.5 * (f["best"]["brenner"] + f["best"]["fathomscan"])
    return z, pos


def frames(tag):
    rec = find(f"fathomscan_runs/{tag}/scans/scan_*/area1/records.jsonl")
    n = []
    for r in map(json.loads, open(rec)):
        if r["channel"] != "385":
            continue
        mode, det = r.get("fine_focus_mode") or "", r.get("fine_focus_detail") or ""
        m = re.search(r"(\d+) frame\(s\)", det)
        if mode == "learn":
            n.append(FULL_STEPS)
        elif mode == "empty":
            n.append(2)
        elif "escalated" in mode:
            n.append(5 + FULL_STEPS)            # the verify's frames are not in the escalated detail: ~5
        elif m:
            n.append(int(m.group(1)))
        else:
            n.append(3)
    return np.array(n)


def neighbour_errors(z, pos):
    keys = sorted(z)
    rows = sorted({k[0] for k in pos})
    cols = sorted({k[1] for k in pos})
    order = [(r, c) for r in rows for c in (cols if r % 2 == 0 else cols[::-1])]
    visit = {k: i for i, k in enumerate(order)}
    e = []
    for k in keys:
        nb = [q for q in keys if q != k and visit[q] < visit[k] and max(abs(q[0] - k[0]), abs(q[1] - k[1])) <= 1]
        if nb:
            e.append(z[k] - np.mean([z[q] for q in nb]))
    return np.array(e)


def variogram(z, pos, edges=(0.3, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0, 2.6, 3.4, 4.5, 6, 8, 10.5)):
    keys = sorted(z)
    xy = np.array([pos[k] for k in keys])
    v = np.array([z[k] for k in keys])
    d = np.hypot(*(xy[:, None, :] - xy[None, :, :]).transpose(2, 0, 1))
    iu = np.triu_indices(len(keys), 1)
    lag, g = d[iu], (0.5 * (v[:, None] - v[None, :]) ** 2)[iu]
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (lag >= lo) & (lag < hi)
        if m.sum() >= 10:
            out.append({"lag_mm": float(lag[m].mean()), "gamma_um2": float(g[m].mean()), "pairs": int(m.sum())})
    return out


res = {"dof_um": DOF, "sections": {}}
# the nugget: two truths of the same 42 fields of section 9, 45 min apart, after removing their offset
ta, tb = truth("s9_hold")[0], truth("s9_stack")[0]
common = sorted(set(ta) & set(tb))
dd = np.array([tb[k] - ta[k] for k in common])
dd = dd - np.median(dd)
nug = float(np.median(np.abs(dd)) * 1.4826 / np.sqrt(2))       # robust s.d. of one truth
sections = {"11": (*truth("s11_rep"), ["s11_rep1", "s11_rep2", "s11_rep3"]),
            "9": (*truth("s9_rep"), ["s9_rep1"]), "5": (*truth("s5_rep"), ["s5_rep1"]),
            # every field of a 42-field block of section 9 (truth right after the scan): true one-step neighbours
            "9 block": (*truth("s9_hold"), ["s9_hold"])}
allv, alle, allf = [], [], []
for name, (z, pos, tags) in sections.items():
    vals = np.array(list(z.values()))
    e = neighbour_errors(z, pos)
    f = np.concatenate([frames(t) for t in tags])
    keys = sorted(z)
    steps = [np.hypot(pos[a][0] - pos[b][0], pos[a][1] - pos[b][1]) for a in keys for b in keys
             if abs(a[0] - b[0]) + abs(a[1] - b[1]) == 1]
    s = {"fields": len(z), "range_um": float(np.ptp(vals)), "field_step_mm": float(np.median(steps)),
         "variogram": variogram(z, pos),
         "neighbours": {"n": int(e.size), "sd_um": float(e.std(ddof=1)), "median_abs_um": float(np.median(np.abs(e))),
                        "in_dof": float(np.mean(np.abs(e) <= DOF))},
         "frames_per_field": {"mean": float(f.mean()), "median": float(np.median(f)), "n": int(f.size)}}
    res["sections"][name] = s
    allv += s["variogram"]
    alle.append(e)
    allf.append(f)
    print(f"section {name}: {s['fields']} fields, range {s['range_um']:.0f} um, step {s['field_step_mm']:.2f} mm; "
          f"neighbour prediction s.d. {s['neighbours']['sd_um']:.2f} um, median |e| {s['neighbours']['median_abs_um']:.2f}, "
          f"{100 * s['neighbours']['in_dof']:.0f}% within +/-{DOF}; frames/field {s['frames_per_field']['mean']:.1f}")
e = np.concatenate(alle)
b = [np.mean(np.abs(rng.choice(e, e.size)) <= DOF) for _ in range(4000)]
f = np.concatenate(allf)
res["pooled"] = {"nugget_sd_um": nug, "neighbours": {"n": int(e.size), "sd_um": float(e.std(ddof=1)),
                 "median_abs_um": float(np.median(np.abs(e))), "in_dof": float(np.mean(np.abs(e) <= DOF)),
                 "in_dof_ci95": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]},
                 "frames_per_field_mean": float(f.mean())}
# short-lag semivariance pooled over sections, for the figure's 10x points
lags = np.array([r["lag_mm"] for r in allv]); gam = np.array([r["gamma_um2"] for r in allv])
w = np.array([r["pairs"] for r in allv])
bins = [(0.3, 0.7), (0.7, 1.2), (1.2, 1.8), (1.8, 2.8), (2.8, 4.5), (4.5, 7), (7, 10.5)]
res["pooled"]["variogram"] = [{"lag_mm": float(np.average(lags[(lags >= lo) & (lags < hi)], weights=w[(lags >= lo) & (lags < hi)])),
                               "gamma_um2": float(np.average(gam[(lags >= lo) & (lags < hi)], weights=w[(lags >= lo) & (lags < hi)]))}
                              for lo, hi in bins if ((lags >= lo) & (lags < hi)).any()]
print("pooled:", json.dumps(res["pooled"], indent=None)[:600])
pred = json.loads((HERE / "focus_surface.json").read_text())["scaling"]["20x/0.75"]
res["predicted_from_4x"] = pred
print(f"predicted from the 4x surface: neighbour s.d. {pred['pred_sd_um']:.2f} um (lower bound), "
      f"{100 * pred['frac_in_dof_gauss']:.0f}% within the depth of field")
(HERE / "twentyx_surface.json").write_text(json.dumps(res, indent=1))
