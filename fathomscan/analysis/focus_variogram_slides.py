"""Height difference between two fields against their distance, on five slides (5 Dec 2026, for v12 Fig. 5a, b).

  B1-B4   the four VS120 comparison slides scanned whole at 10x on 1 Dec 2026 (runs b1_full, b2_full2, b3_full3,
          b4_full5 in E:/Ryoma/FathomScan-data/obj10x_dec_runs): each tissue field's height as FathomScan measured it
          (records.jsonl, 385 nm, actual_z_um; every field with a sweep - learn or verify - is kept, 'empty' fields
          are not), and only fields holding tissue: >= 5 % of the field's footprint brighter than 60/255 in the
          slide composite (make_figures.slide_assets, cached as <b>_slide10x.npz; grid row -> image x, col -> image
          y, as the composite's orientation; the margin fields on bare glass focus on something ~40 um up and are
          dropped). Against the z-stacks of tenx_vs120_stacks.json these heights are within a median 0.9 um.
  4x      the slide of draft 11's Fig. 2a (focus_surface.json fields: the consensus of three z-stack truths).
Per distance bin (>= 10 pairs): median, 10th and 90th percentile of |z_i - z_j|.
    python focus_variogram_slides.py  -> focus_variogram_slides.json"""
import glob
import json
from pathlib import Path

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import make_figures as mf

HERE = Path(__file__).resolve().parent
RUNS = Path("E:/Ryoma/FathomScan-data/obj10x_dec_runs")
SLIDES = {"B1": "b1_full", "B2": "b2_full2", "B3": "b3_full3", "B4": "b4_full5"}
EDGES = np.array([0.6, 1.1, 1.6, 2.2, 3.0, 4.2, 6, 8.5, 12, 17, 24, 34, 48])


def binned(xy, z):
    xy, z = np.asarray(xy, float), np.asarray(z, float)
    d = np.hypot(*(xy[:, None, :] - xy[None, :, :]).transpose(2, 0, 1))
    iu = np.triu_indices(len(z), 1)
    lag, dz = d[iu], np.abs(z[:, None] - z[None, :])[iu]
    out = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        m = (lag >= lo) & (lag < hi)
        if m.sum() >= 10:
            p10, med, p90 = np.percentile(dz[m], [10, 50, 90])
            out.append({"lag_mm": float(lag[m].mean()), "median_um": float(med), "p10_um": float(p10),
                        "p90_um": float(p90), "pairs": int(m.sum())})
    return out


out = {"note": __doc__.split("\n    python")[0], "slides": {}}
for name, run in SLIDES.items():
    f = sorted(glob.glob(str(RUNS / run / "scans" / "*" / "area1" / "records.jsonl")))[-1]
    recs = [json.loads(l) for l in open(f) if '"channel": "385"' in l]
    fields = [{"row": r["row"], "col": r["col"], "x_mm": r["actual_x_um"] / 1000, "y_mm": r["actual_y_um"] / 1000,
               "z_um": r["actual_z_um"], "measured": r["fine_focus_mode"] != "empty"
               and not (r["fine_focus_detail"] or "").startswith("sharpness varies only")} for r in recs]
    lum = np.load(mf.ASSETS / f"{name.lower()}_slide10x.npz")["slide"].max(2)
    nr, nc = max(q["row"] for q in fields) + 1, max(q["col"] for q in fields) + 1
    H, W = lum.shape
    for q in fields:
        cell = lum[int(q["col"] * H / nc):int((q["col"] + 1) * H / nc), int(q["row"] * W / nr):int((q["row"] + 1) * W / nr)]
        q["tissue"] = float((cell > 60).mean())
        q["measured"] = q["measured"] and q["tissue"] >= 0.05
    ms = [q for q in fields if q["measured"]]
    out["slides"][name] = {"objective": "10x", "run": run, "fields": len(fields), "measured": len(ms),
                           "bins": binned([(q["x_mm"], q["y_mm"]) for q in ms], [q["z_um"] for q in ms]),
                           "map": fields}
fs = json.loads((HERE / "focus_surface.json").read_text())["fields"]
out["slides"]["old_4x"] = {"objective": "4x", "fields": len(fs), "measured": len(fs),
                           "bins": binned([(q["x_mm"], q["y_mm"]) for q in fs], [q["z_um"] for q in fs])}
(HERE / "focus_variogram_slides.json").write_text(json.dumps(out, indent=1))
for k, v in out["slides"].items():
    print(k, v["measured"], [(round(b["lag_mm"], 1), round(b["median_um"], 1), round(b["p90_um"], 1)) for b in v["bins"]])
