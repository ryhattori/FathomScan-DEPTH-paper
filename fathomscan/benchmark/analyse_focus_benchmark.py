"""Every benchmark run, scored against the reference z-stacks.

Per field: z error = the height a run imaged the field at minus the reference
best plane (per metric), and a quality index Q = the metric on the run's own
385-nm field divided by the best the reference stack found there (same
exposure, binning and lamp) - insensitive to slow z drift between runs.
"""
import glob
import json
import statistics as st
import sys
from pathlib import Path

import numpy as np
import tifffile

sys.path.insert(0, r"C:\Users\USER\FathomScan")
from fathomscan.finefocus import sharpness  # noqa: E402

HERE = Path(__file__).resolve().parent
GUI_RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30\fathomscan_runs")
BENCH = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30")
# name -> ("fathomscan", gui_runs tag) or ("records", folder with records.json + tiles)
RUNS = {
    "FathomScan": ("fathomscan", "bench_default"),
    # the laser referenced on reflection A, lock approached from below, +377.3 um to the tissue
    "FathomScan, laser only": ("fathomscan", "bench_laser_ref"),
    "Micro-Manager (laser AF)": ("records", BENCH / "micromanager_offset" / "tiles"),
    "Zaber Launcher MDA (laser AF)": ("records", BENCH / "zaberlauncher_surface" / "tiles"),
    "Zaber Launcher MDA (no autofocus)": ("records", BENCH / "zaberlauncher_noaf" / "tiles"),
    # earlier runs, the laser referenced on the tissue itself (as the Zaber documentation describes)
    "FathomScan, laser only (tissue reference, stale)": ("fathomscan", "bench_laser"),
    "FathomScan, laser only (tissue reference)": ("fathomscan", "bench_laser2"),
    "Micro-Manager (laser AF, tissue reference)": ("records", BENCH / "micromanager" / "tiles"),
    "Zaber Launcher MDA (tissue reference, from previous focus)": ("records", BENCH / "zaberlauncher" / "tiles"),
    "Zaber Launcher MDA (tissue reference, from reference)": ("records", BENCH / "zaberlauncher_refmode" / "tiles"),
}
N_GRID = 114
MIN_CONTRAST = {"fathomscan": 1.15, "brenner": 1.2, "normvar": 1.03}
truth = {(f["row"], f["col"]): f for f in json.loads((HERE / "truth_385.json").read_text())["fields"]}


def block2(a):
    h, w = (a.shape[0] // 2) * 2, (a.shape[1] // 2) * 2
    a = a[:h, :w].astype(np.float32)
    return 0.25 * (a[0::2, 0::2] + a[1::2, 0::2] + a[0::2, 1::2] + a[1::2, 1::2])


def scores(frame):
    b = block2(frame)
    m = float(b.mean()) or 1.0
    return {"fathomscan": float(sharpness(frame)),
            "brenner": float(np.mean((b[:, 2:] - b[:, :-2]) ** 2)) / (m * m),
            "normvar": float(b.var()) / m}


def load_run(kind, where):
    """(385-nm records with row, col, z, file; folder; seconds; n_fields) or None."""
    if kind == "records":
        f = Path(where) / "records.json"
        if not f.exists():
            return None
        d = json.loads(f.read_text())
        # Zaber Launcher records carry the height the image was actually taken
        # at ("z", the move after autofocus); Micro-Manager's carry the height
        # read back right after its autofocus call ("z_af").
        zaber = "launcher_estimate" in d
        recs = [dict(row=r["row"], col=r["col"],
                     z=(r["z_af"] if (not zaber and r.get("z_af") is not None) else r["z"]),
                     file=r["file"])
                for r in d["records"] if r["channel"] == "385"]
        return recs, Path(where), d["seconds"], len(recs)
    hits = glob.glob(str(GUI_RUNS / where / "scans" / "scan_*" / "area1" / "acquisition.json"))
    if not hits:
        return None
    acq = json.loads(Path(hits[0]).read_text())
    recs = [dict(row=r["row"], col=r["col"], z=r["actual_z_um"], file=r["file"])
            for r in acq["records"] if r["channel"] == "385"]
    return recs, Path(hits[0]).parent, acq["summary"]["elapsed_s"], acq["summary"]["n_tiles"]


out = {}
for name, (kind, where) in RUNS.items():
    got = load_run(kind, where)
    if got is None:
        continue
    recs, folder, seconds, n_fields = got
    res = {m: {"err": [], "q": []} for m in MIN_CONTRAST}
    for r in recs:
        t = truth.get((r["row"], r["col"]))
        if t is None:
            continue
        tile = folder / r["file"]
        sc = scores(tifffile.imread(str(tile))) if tile.exists() else None
        for m in MIN_CONTRAST:
            if t["edge"][m] or t["contrast"][m] < MIN_CONTRAST[m]:
                continue
            res[m]["err"].append(r["z"] - t["best"][m])
            if sc is not None:
                res[m]["q"].append(sc[m] / max(x[m] for x in t["scores"]))
    res["seconds"], res["fields"] = seconds, n_fields
    res["completed"] = n_fields >= N_GRID
    out[name] = res
    print(f"== {name}: {n_fields}/{N_GRID} fields in {seconds:.0f} s"
          + ("" if res["completed"] else "  (STOPPED before the end)"))
    for m in MIN_CONTRAST:
        e = sorted(abs(x) for x in res[m]["err"])
        q = res[m]["q"]
        if not e:
            continue
        qs = (f"Q median {st.median(q):.3f}  Q<0.8 {100 * sum(x < 0.8 for x in q) / len(q):3.0f}%"
              if q else "Q n/a")
        print(f"   truth={m:10s} n {len(e):3d}  |z err| median {st.median(e):6.1f}  "
              f"p90 {e[int(.9 * (len(e) - 1))]:6.1f}  within 10 um "
              f"{100 * sum(x <= 10 for x in e) / len(e):3.0f}%   {qs}")
(HERE / "focus_benchmark.json").write_text(json.dumps(out, indent=1))
