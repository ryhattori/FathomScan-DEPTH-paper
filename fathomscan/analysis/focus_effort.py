"""Focus effort against accuracy on the whole slide (4 Oct 2026): frames spent focusing per field.

    python focus_effort.py

FathomScan's runs of 3 October on the whole slide (headtohead_2026-10-03: fs_1..5 and md_T1/T2 the
default, trust; md_N1/N2 verify every field; md_F1/F2 a full sweep at every field). Per run, from its
records: the fraction of fields that were swept, and the focus frames per field (parsed from each
field's fine-focus detail, "N frame(s)"; a full sweep, whose detail does not say, is the configured 5
frames over 120 um; an escalation adds one; a trusted field takes none). Accuracy: in_dof_tissue from
headtohead_summary.json (fields with tissue, against the interpolated z-stack truths).

Focus maps for comparison, from focus_surface.json: an n x n map costs n^2 full sweeps for the whole
slide (the measured frames of a full sweep, md_F), its accuracy the held-out error of linear
interpolation between PERFECT map heights (the truth itself) - an upper bound for any real map.
Writes analysis/focus_effort.json.
"""
import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
summ = {r["tag"]: r for r in json.loads((HERE / "headtohead_summary.json").read_text())["runs"]}
FULL_STEPS = 5                      # fine_focus_steps in the runs' settings.ini (code default 9): the 120-um full sweep
MODES = {"trust (default)": ["fs_1", "fs_2", "fs_3", "fs_4", "fs_5", "md_T1", "md_T2"],
         "verify every field": ["md_N1", "md_N2"], "full sweep every field": ["md_F1", "md_F2"]}

runs = []
for mode, tags in MODES.items():
    for tag in tags:
        acq = next((H / "fathomscan_runs" / tag / "scans").glob("scan_*/area1/acquisition.json"))
        recs = [r for r in json.loads(acq.read_text())["records"] if r["channel"] == "385"]
        frames = []
        for r in recs:
            m = re.search(r"(\d+) frame", r.get("fine_focus_detail") or "")
            mode_ = r.get("fine_focus_mode") or ""
            n = int(m.group(1)) if m else 0
            if mode_.startswith(("learn", "full")) and not m:
                n = FULL_STEPS                     # a full sweep: fine_focus_steps (5) over 120 um
            if "escalated" in mode_:
                n += FULL_STEPS
            frames.append(n)
        swept = [((r.get("fine_focus_mode") or "") not in ("trust", "empty", "no-lock")) for r in recs]
        s = summ.get(tag, {})
        runs.append({"tag": tag, "mode": mode, "fields": len(recs), "frac_swept": float(np.mean(swept)),
                     "frames_per_field": float(np.mean(frames)),
                     "frames_per_swept_field": float(np.sum(frames) / max(1, sum(swept))),
                     "in_dof_tissue": s.get("in_dof_tissue"), "median_abs_um_tissue": s.get("median_abs_um_tissue")})
        print(f"{tag:6s} {mode:22s} swept {100 * runs[-1]['frac_swept']:5.1f}%  "
              f"{runs[-1]['frames_per_field']:5.2f} frames/field  in DOF {s.get('in_dof_tissue')}")

full_frames = float(FULL_STEPS)
fsurf = json.loads((HERE / "focus_surface.json").read_text())
n_fields = 168
maps = []
for n, npts in fsurf["map_points"].items():
    st = fsurf["strategies"][f"map {n}x{n}"]
    maps.append({"n": int(n), "points": npts, "frames_per_field": npts * full_frames / n_fields,
                 "in_dof": st["in_dof"]["4x/0.20"][0], "ci": st["in_dof"]["4x/0.20"][1:]})
one = fsurf["strategies"]["one height"]
maps.insert(0, {"n": 1, "points": 1, "frames_per_field": full_frames / n_fields,
                "in_dof": one["in_dof"]["4x/0.20"][0], "ci": one["in_dof"]["4x/0.20"][1:]})
modes = {}
for mode in MODES:
    rr = [r for r in runs if r["mode"] == mode]
    modes[mode] = {k: float(np.mean([r[k] for r in rr])) for k in
                   ("frac_swept", "frames_per_field", "in_dof_tissue", "median_abs_um_tissue")}
    modes[mode].update({"runs": len(rr), "in_dof_range": [min(r["in_dof_tissue"] for r in rr),
                                                          max(r["in_dof_tissue"] for r in rr)]})
out = {"full_sweep_frames": full_frames, "runs": runs, "modes": modes, "maps": maps}
(HERE / "focus_effort.json").write_text(json.dumps(out, indent=1))
print(f"full sweep: {full_frames:.0f} frames; maps:",
      ", ".join(f"{m['n']}x{m['n']} {m['frames_per_field']:.1f} f/field {100 * m['in_dof']:.0f}%" for m in maps))
