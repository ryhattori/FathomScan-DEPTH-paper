"""The whole-slide results section by section: twelve brain sections as within-slide replicates (4 Oct 2026).

    python per_section.py

Fields are assigned to sections by sections.py. For each of the 12 sections:
  surface     in-focus height of its tissue fields (focus_surface.json, mean of three truths): range, r.m.s.
              departure from the section's own best plane, and the held-out error of predicting each field
              from its already-scanned neighbours (as focus_surface.py, the neighbours from any section)
  focus       every run of 3 October (headtohead_summary.json, signed error against the interpolated
              truths; tissue fields): fraction within +/-10 um and median |error| for FathomScan's default
              (7 scans), verify every field (2), full sweep every field (2), Micro-Manager (2), Launcher
              with autofocus (1) and at one height (1)
  seams       every seam whose two fields belong to the section (seam_methods_same_scan.json): median
              placement error of each method
Section-level statistics: mean over sections with a 95% bootstrap CI over sections (10,000 resamples), and
paired comparisons over sections (Wilcoxon signed-rank). Writes analysis/per_section.json.
"""
import json
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon

HERE = Path(__file__).resolve().parent
H2H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
sec = {tuple(int(q) for q in k.split(",")): v for k, v in json.loads((HERE / "sections.json").read_text())["fields"].items()}
fs = json.loads((HERE / "focus_surface.json").read_text())
h2h = json.loads((HERE / "headtohead_summary.json").read_text())
tissue = {tuple(int(q) for q in k.split(",")): v
          for k, v in json.loads((H2H / "field_tissue_fraction.json").read_text()).items()}
rng = np.random.default_rng(0)
SECS = range(1, 13)


def boot_mean(v, n=10000):
    v = np.asarray(v, float)
    b = rng.choice(v, (n, v.size)).mean(axis=1)
    return {"mean": float(v.mean()), "ci": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))],
            "min": float(v.min()), "max": float(v.max()), "n": int(v.size)}


# ---- surface
fields = {(f["row"], f["col"]): f for f in fs["fields"]}
xy = {k: (f["x_mm"], f["y_mm"]) for k, f in fields.items()}
order = []
for r in range(max(k[0] for k in tissue) + 1):
    cs = sorted({k[1] for k in tissue})
    order += [(r, c) for c in (cs if r % 2 == 0 else cs[::-1])]
visit = {k: i for i, k in enumerate(order)}
nb_err = {}
for k in fields:
    nb = [q for q in fields if q != k and visit[q] < visit[k] and np.hypot(q[0] - k[0], q[1] - k[1]) <= 1.5]
    if nb:
        nb_err[k] = fields[k]["z_um"] - np.mean([fields[q]["z_um"] for q in nb])
surface = {}
for s in SECS:
    ks = [k for k in fields if sec.get(k) == s]
    if len(ks) < 4:
        continue
    z = np.array([fields[k]["z_um"] for k in ks])
    P = np.array([xy[k] for k in ks])
    D = np.c_[np.ones(len(ks)), P]
    c, *_ = np.linalg.lstsq(D, z, rcond=None)
    res = z - D @ c
    ne = [abs(nb_err[k]) for k in ks if k in nb_err]
    surface[s] = {"n_fields": len(ks), "range_um": float(np.ptp(z)), "plane_rms_um": float(np.sqrt(np.mean(res ** 2))),
                  "neighbour_median_abs_um": float(np.median(ne)) if ne else None,
                  "neighbour_in_dof": float(np.mean(np.array(ne) <= 10)) if ne else None}

# ---- focus, per run then per tool
GROUPS = {"FathomScan": ["fs_1", "fs_2", "fs_3", "fs_4", "fs_5", "md_T1", "md_T2"],
          "verify every field": ["md_N1", "md_N2"], "full sweep every field": ["md_F1", "md_F2"],
          "Micro-Manager + AF": ["micromanager", "micromanager_all_lamps"], "Launcher + AF": ["launcher_af"],
          "Launcher, one height": ["launcher_noaf"]}
runs = {r["tag"]: r for r in h2h["runs"]}
focus = {}
for tool, tags in GROUPS.items():
    focus[tool] = {}
    for s in SECS:
        errs = []
        for t in tags:
            for k, e in runs[t]["errors"].items():
                kk = tuple(int(q) for q in k.split(","))
                if sec.get(kk) == s and tissue.get(kk, 0) >= 0.05:
                    errs.append(abs(e))
        if errs:
            errs = np.array(errs)
            focus[tool][s] = {"in_dof": float(np.mean(errs <= 10)), "median_abs_um": float(np.median(errs)),
                              "n": int(errs.size)}

# ---- seams
T = json.loads((H2H / "seam_ref_reg_1" / "seam_truth.json").read_text())
seams = [s_ for s_ in T["seams"] if "truth_px" in s_]
sm = json.loads((HERE / "seam_methods_same_scan.json").read_text())["methods"]
METH = {"recalibrated lattice": "lattice", "Fiji": "fiji", "BigStitcher": "bigstitcher", "ASHLAR": "ashlar",
        "MIST": "mist", "FathomScan, online": "seams"}
seam_sec = [sec.get(tuple(s_["a"])) if sec.get(tuple(s_["a"])) == sec.get(tuple(s_["b"])) else None for s_ in seams]
seam_res = {m: {} for m in METH}
for m, key in METH.items():
    e = np.array(sm[key]["errors_um"])
    assert len(e) == len(seams)
    for s in SECS:
        v = e[[i for i, q in enumerate(seam_sec) if q == s]]
        if v.size >= 3:
            seam_res[m][s] = {"median_um": float(np.median(v)), "n": int(v.size)}

# ---- section-level summaries and paired tests
summary = {"surface": {k: boot_mean([surface[s][k] for s in surface]) for k in
                       ("range_um", "plane_rms_um", "neighbour_median_abs_um", "neighbour_in_dof")},
           "focus": {t: {k: boot_mean([focus[t][s][k] for s in focus[t]]) for k in ("in_dof", "median_abs_um")}
                     for t in focus},
           "seams": {m: boot_mean([seam_res[m][s]["median_um"] for s in seam_res[m]]) for m in seam_res}}
tests = {}
common = [s for s in SECS if all(s in focus[t] for t in GROUPS)]
for t in GROUPS:
    if t == "FathomScan":
        continue
    a = [focus["FathomScan"][s]["median_abs_um"] for s in common]
    b = [focus[t][s]["median_abs_um"] for s in common]
    tests[f"focus |error|: FathomScan vs {t}"] = {"n_sections": len(common), "p": float(wilcoxon(a, b).pvalue),
                                                  "fathomscan_better_in": int(sum(x < y for x, y in zip(a, b)))}
cs = [s for s in SECS if all(s in seam_res[m] for m in METH)]
for m in METH:
    if m == "FathomScan, online":
        continue
    a = [seam_res["FathomScan, online"][s]["median_um"] for s in cs]
    b = [seam_res[m][s]["median_um"] for s in cs]
    tests[f"seam error: FathomScan vs {m}"] = {"n_sections": len(cs), "p": float(wilcoxon(a, b).pvalue),
                                               "fathomscan_better_in": int(sum(x < y for x, y in zip(a, b)))}
out = {"surface": surface, "focus": focus, "seams": seam_res, "summary": summary, "tests": tests}
(HERE / "per_section.json").write_text(json.dumps(out, indent=1))
for k, v in summary["surface"].items():
    print(f"surface {k}: mean {v['mean']:.2f} [{v['ci'][0]:.2f}-{v['ci'][1]:.2f}] range {v['min']:.2f}-{v['max']:.2f} (n {v['n']})")
for t, v in summary["focus"].items():
    print(f"focus {t:24s} in DOF {100 * v['in_dof']['mean']:5.1f}% [{100 * v['in_dof']['ci'][0]:.1f}-{100 * v['in_dof']['ci'][1]:.1f}] "
          f"(sections {100 * v['in_dof']['min']:.0f}-{100 * v['in_dof']['max']:.0f}%), median |e| {v['median_abs_um']['mean']:.1f} um")
for m, v in summary["seams"].items():
    print(f"seams {m:22s} median {v['mean']:.2f} um [{v['ci'][0]:.2f}-{v['ci'][1]:.2f}] (sections {v['min']:.2f}-{v['max']:.2f}, n {v['n']})")
for k, v in tests.items():
    print(f"{k}: better in {v['fathomscan_better_in']}/{v['n_sections']} sections, P = {v['p']:.2g}")
