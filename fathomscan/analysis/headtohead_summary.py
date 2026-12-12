"""The three tools on one whole slide, 3 October 2026: time and focus per run.

    python headtohead_summary.py

Same slide, same 168 stage positions (8 x 21, the FathomScan grid of the whole
slide), same channels and exposures (385/473/568 nm at 4/10/20 ms, 2 x 2 binning):

  FathomScan            fs_1..fs_3 (11:07-11:14) and fs_4, fs_5 (after the others)
  Zaber Launcher, no AF one Multi-D Acquisition at a fixed height (the central field's tissue plane)
  Zaber Launcher + AF   Multi-D Acquisition with the HL04 at every field (reflection reference
                        + offset), one row segment per run, a faulting field skipped
                        (experiments/zl_wholeslide.py)
  Micro-Manager + AF    the same autofocus through Micro-Manager (experiments/mm_scan_offset.py)

Focus: each field's imaged height against a z-stack ground truth (Brenner best plane; fields
flat or at the stack's edge are not scored). Two truths were taken, before (truth_h2h_385,
11:15-11:34) and after the other tools (truth_h2h_385_b); each run is scored against the two
interpolated linearly in time to its middle, field by field, so drift between them does not
favour the runs nearer either truth. Writes analysis/headtohead_summary.json.
"""
import glob
import json
import re
from datetime import datetime
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
LOGS = HERE.parent / "experiments" / "logs"
DOF = 10.0
MIN_CONTRAST = 1.2


def load_truth(name):
    p = H / name
    if not p.exists():
        return None
    d = json.loads(p.read_text())
    good = {(f["row"], f["col"]): f["best"]["brenner"] for f in d["fields"]
            if not f["edge"]["brenner"] and f["contrast"]["brenner"] >= MIN_CONTRAST}
    # its start and end, kept beside it (<name>.times.json) since the stack file has no clock
    tp = H / name.replace(".json", ".times.json")
    tt = json.loads(tp.read_text()) if tp.exists() else {}
    t = [datetime.fromisoformat(tt[k]).timestamp() for k in ("start", "end") if k in tt]
    return {"z": good, "t": float(np.mean(t)) if t else None, "file": name}


TA, TB = load_truth("truth_h2h_385.json"), load_truth("truth_h2h_385_b.json")
TC = load_truth("truth_h2h_385_c.json")            # after the focus-mode runs (h2h_modes.sh)
TRUTHS = sorted([t for t in (TA, TB, TC) if t and t["t"] is not None], key=lambda t: t["t"])


def truth_at(rc, t):
    """The truth for field rc at time t: the two truths around t interpolated linearly
    (before the first or after the last: that one), using only truths that score the field."""
    have = [T for T in TRUTHS if rc in T["z"]]
    if not have:
        return None
    if t is None or t <= have[0]["t"]:
        return have[0]["z"][rc]
    if t >= have[-1]["t"]:
        return have[-1]["z"][rc]
    for a, b in zip(have, have[1:]):
        if a["t"] <= t <= b["t"]:
            w = (t - a["t"]) / (b["t"] - a["t"])
            return (1 - w) * a["z"][rc] + w * b["z"][rc]
    return have[-1]["z"][rc]


MODES = {"md_N": "FathomScan, verify every field", "md_F": "FathomScan, full sweep every field",
         "md_T": "FathomScan, trust (default)"}


def fathomscan(tag):
    hits = glob.glob(str(H / "fathomscan_runs" / tag / "scans" / "scan_*" / "area1" / "acquisition.json"))
    if not hits:
        return None
    acq = json.loads(Path(hits[0]).read_text())
    recs = [r for r in acq["records"] if r["channel"] == "385"]
    ts = [datetime.fromisoformat(r["timestamp"]).timestamp() for r in acq["records"]]
    out = (LOGS / f"h2h_{tag}.out").read_text(encoding="utf-8", errors="replace")
    m = re.search(r"total (?:(\d+) min )?(\d+) s from Start: scanning (?:(\d+) min )?(\d+) s", out)
    total = int(m.group(1) or 0) * 60 + int(m.group(2))
    scan = int(m.group(3) or 0) * 60 + int(m.group(4))
    tool = next((v for k, v in MODES.items() if tag.startswith(k)), "FathomScan")
    return {"tool": tool, "tag": tag, "t_mid": float(np.mean([min(ts), max(ts)])),
            "fields": {(r["row"], r["col"]): r["actual_z_um"] for r in recs},
            "time": {"acquisition_s": scan, "to_files_s": total, "stitch_s": total - scan,
                     "fiji_s": None, "wall_s": total},
            "imaged": len(recs), "skipped": 0}


def fiji_seconds(folder):
    f = folder / "fiji_timing.json"
    return json.loads(f.read_text())["total_inside_s"] if f.exists() else None


def tiles_run(tool, folder, fiji_dir):
    rec_p = folder / "tiles" / "records.json"
    if not rec_p.exists():
        return None
    d = json.loads(rec_p.read_text())
    recs = [r for r in d["records"] if r["channel"] == "385"]
    ts = [r["t_trigger"] for r in recs if r.get("t_trigger")]
    fields = {(r["row"], r["col"]): r["z"] for r in recs}
    acq = d.get("seconds")
    wall = d.get("wall_s_this_call") or acq
    if tool.startswith("Zaber Launcher + AF"):
        # one Launcher run per row segment; the wall clock includes every restart
        wall = sum(run.get("wall_s") or 0.0 for run in d.get("run_list", [])) or wall
    return {"tool": tool, "tag": folder.name, "t_mid": float(np.mean([min(ts), max(ts)])) if ts else None,
            "fields": fields, "time": {"acquisition_s": acq, "fiji_s": fiji_seconds(fiji_dir),
                                       "wall_s": wall},
            "imaged": len(fields), "skipped": len(d.get("skipped", []))}


def micromanager(folder):
    rec_p = folder / "tiles" / "records.json"
    tim_p = folder / "mm_timing.json"
    if not rec_p.exists() or not tim_p.exists():
        return None
    d = json.loads(rec_p.read_text())
    tim = json.loads(tim_p.read_text())
    recs = [r for r in d["records"] if r["channel"] == "385"]
    fails = sum(1 for a in tim["autofocus"] if not a["ok"])
    return {"tool": "Micro-Manager + AF", "tag": folder.name, "t_mid": 0.5 * (tim["start"] + tim["end"]),
            "fields": {(r["row"], r["col"]): r["z"] for r in recs},
            "time": {"acquisition_s": tim["seconds"], "fiji_s": fiji_seconds(folder / "fiji"),
                     "wall_s": tim["seconds"],
                     "af_median_s": float(np.median([a["seconds"] for a in tim["autofocus"]]))},
            "imaged": len(recs), "skipped": 0, "af_faults": fails}


runs = [r for r in (fathomscan(f"fs_{k}") for k in range(1, 6)) if r]
runs += [r for r in (fathomscan(f"md_{m}{k}") for k in (1, 2) for m in "NFT") if r]
for tool, sub, fiji in (("Zaber Launcher, no AF", "launcher_noaf", "launcher_noaf/fiji"),
                        ("Zaber Launcher + AF", "launcher_af", "launcher_af/fiji_stage")):
    r = tiles_run(tool, H / sub, H / fiji)
    if r:
        runs.append(r)
for sub in ("micromanager_all_lamps", "micromanager"):   # the first run lit every LED (images invalid;
    mm = micromanager(H / sub)                           # focus and time are not affected), then fixed
    if mm:
        runs.append(mm)

# Fields with tissue: a field whose footprint in fs_1's stitched 473 and 568 images is at least
# TISSUE_MIN bright in both (field_tissue_fraction.json). On the rest - slide edges, gaps between
# sections - a z-stack's sharpest plane is dust or debris, not tissue (3 Oct: 32 of FathomScan's 54
# misses over five runs were fields with 0-4% tissue). The same rule for every tool.
TISSUE_MIN = 0.05
_tf = H / "field_tissue_fraction.json"
TISSUE = {tuple(int(v) for v in k.split(",")): f for k, f in json.loads(_tf.read_text()).items()} if _tf.exists() else {}

out = []
for r in runs:
    errs = {}
    for rc, z in r["fields"].items():
        t = truth_at(rc, r["t_mid"]) if r["t_mid"] else None
        if t is not None:
            errs[f"{rc[0]},{rc[1]}"] = z - t
    a = np.abs(np.array(list(errs.values())))
    res = {k: v for k, v in r.items() if k != "fields"}
    at = np.abs(np.array([v for k, v in errs.items()
                          if TISSUE.get(tuple(int(q) for q in k.split(",")), 0.0) >= TISSUE_MIN]))
    res.update({"scored_tissue": int(at.size), "in_dof_tissue": float(np.mean(at <= DOF)) if at.size else None,
                "median_abs_um_tissue": float(np.median(at)) if at.size else None,
                "tissue_fields": [k for k in errs if TISSUE.get(tuple(int(q) for q in k.split(",")), 0.0) >= TISSUE_MIN]})
    res.update({"scored": int(a.size), "in_dof": float(np.mean(a <= DOF)) if a.size else None,
                "in_dof_of_all": float(np.sum(a <= DOF) / 168.0),
                "median_abs_um": float(np.median(a)) if a.size else None, "errors": errs})
    out.append(res)
    t = res["time"]
    print(f"{res['tool']:24s} {res['tag']:14s} imaged {res['imaged']:3d}, scored {res['scored']:3d}: "
          f"{100 * (res['in_dof'] or 0):5.1f}% within {DOF:.0f} um; tissue fields {100 * (res['in_dof_tissue'] or 0):5.1f}% "
          f"(n {res['scored_tissue']}), "
          f"median {res['median_abs_um'] or 0:5.1f} um | acquisition {t['acquisition_s'] or 0:6.1f} s, "
          f"Fiji {t.get('fiji_s') or 0:5.1f} s, wall {t.get('wall_s') or 0:6.1f} s")
# Per tool, all its runs pooled, fields with tissue only: the error distribution in um. The median
# |error| is the headline (a percentage within +/-10 um counts an 11-um field like an 80-um one);
# bootstrap 95% CIs over fields.
rng = np.random.default_rng(1)
tools = {}
for res in out:
    keep = set(res["tissue_fields"])
    tools.setdefault(res["tool"], []).extend(v for k, v in res["errors"].items() if k in keep)
tool_stats = {}
for tool, v in tools.items():
    v = np.array(v, float)
    a = np.abs(v)
    bm = [np.median(rng.choice(a, a.size)) for _ in range(4000)]
    bmean = [np.mean(rng.choice(a, a.size)) for _ in range(4000)]
    tool_stats[tool] = {"n": int(a.size), "runs": sum(1 for r in out if r["tool"] == tool),
                        "median_abs_um": float(np.median(a)),
                        "median_abs_ci": [float(np.percentile(bm, 2.5)), float(np.percentile(bm, 97.5))],
                        "mean_abs_um": float(a.mean()),
                        "mean_abs_ci": [float(np.percentile(bmean, 2.5)), float(np.percentile(bmean, 97.5))],
                        "iqr_abs_um": [float(np.percentile(a, 25)), float(np.percentile(a, 75))],
                        "p90_abs_um": float(np.percentile(a, 90)), "max_abs_um": float(a.max()),
                        "median_signed_um": float(np.median(v)), "frac_below": float(np.mean(v < 0)),
                        "in_dof": float(np.mean(a <= DOF)), "signed_um": v.round(2).tolist()}
    print(f"{tool:24s} n {a.size:4d}: median |e| {np.median(a):5.1f} um [{np.percentile(bm, 2.5):.1f}-{np.percentile(bm, 97.5):.1f}], "
          f"mean {a.mean():5.1f} [{np.percentile(bmean, 2.5):.1f}-{np.percentile(bmean, 97.5):.1f}], signed median {np.median(v):+.1f}")
truths = {k: {"file": v["file"], "t": v["t"], "scored": len(v["z"])} for k, v in (("A", TA), ("B", TB), ("C", TC)) if v}
if TA and TB:
    common = sorted(set(TA["z"]) & set(TB["z"]))
    d = np.array([TB["z"][rc] - TA["z"][rc] for rc in common])
    truths["drift_B_minus_A"] = {"median_um": float(np.median(d)), "p10": float(np.percentile(d, 10)),
                                 "p90": float(np.percentile(d, 90)), "n": int(d.size)}
    print(f"truth drift B - A: median {np.median(d):+.1f} um (10-90%: {np.percentile(d, 10):+.1f}..{np.percentile(d, 90):+.1f})")
(HERE / "headtohead_summary.json").write_text(json.dumps({"truths": truths, "tools": tool_stats, "runs": out}, indent=1))
