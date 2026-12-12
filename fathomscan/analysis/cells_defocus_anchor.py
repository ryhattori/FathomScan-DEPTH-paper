"""Recompute each route's expected yield in the saved detector results with the curve anchored at (0, 1)
(cells_defocus.py's expected_recall since 2 Dec 2026) - the stored curves and the head-to-head focus errors; no
nuclei detected again. Keeps the earlier values as tools_unanchored.
    python cells_defocus_anchor.py cells_defocus_spots.json cells_defocus_cp_tuned.json ..."""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
H2H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
h2h = json.loads((HERE / "headtohead_summary.json").read_text())
tissue_f = {tuple(int(q) for q in k.split(",")): v
            for k, v in json.loads((H2H / "field_tissue_fraction.json").read_text()).items()}
GROUPS = {"FathomScan": ["fs_1", "fs_2", "fs_3", "fs_4", "fs_5", "md_T1", "md_T2"],
          "verify every field": ["md_N1", "md_N2"], "full sweep every field": ["md_F1", "md_F2"],
          "Launcher, one height": ["launcher_noaf"], "Launcher + AF": ["launcher_af"],
          "Micro-Manager + AF": ["micromanager", "micromanager_all_lamps"]}
runs = {r["tag"]: r for r in h2h["runs"]}
for name in sys.argv[1:]:
    f = HERE / name
    d = json.loads(f.read_text())
    cx = np.array([c["abs_offset_um"] for c in d["curve"]]); cy = np.array([c["recall_median"] for c in d["curve"]])
    old = d.get("tools_unanchored", d["tools"])
    tools = {}
    for tool, tags in GROUPS.items():
        errs = np.array([e for t in tags for k, e in runs[t]["errors"].items()
                         if tissue_f.get(tuple(int(q) for q in k.split(",")), 0) >= 0.05])
        flat = float(np.mean(np.interp(np.clip(np.abs(errs), 0, cx.max()), cx, cy)))
        if abs(flat - old[tool]["expected_recall"]) > 1e-9:
            raise SystemExit(f"{name} {tool}: the stored value is not reproduced ({flat} vs {old[tool]['expected_recall']})")
        a = np.clip(np.abs(errs), 0, cx.max())
        tools[tool] = {"expected_recall": float(np.mean(np.interp(a, np.r_[0.0, cx], np.r_[1.0, cy]))), "n_fields": len(errs)}
    d["tools_unanchored"] = old
    d["tools"] = tools
    d["params"]["curve_anchor"] = "(0 um, 1.0) since 2 Dec 2026"
    f.write_text(json.dumps(d, indent=1))
    print(name, {k: f"{100 * old[k]['expected_recall']:.1f} -> {100 * v['expected_recall']:.1f}" for k, v in tools.items()})
