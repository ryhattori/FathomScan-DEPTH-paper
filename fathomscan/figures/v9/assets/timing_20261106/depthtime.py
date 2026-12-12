"""Per-section DEPTH-section and per-slide DEPTH-slide times on this PC, one at a time, full speed (all threads).
    python depthtime.py <out.json> <replay folder>..."""
import sys, json, time, os
from pathlib import Path
sys.path.insert(0, "C:/Users/USER/FathomScan")
from PySide6.QtGui import QGuiApplication
app = QGuiApplication([])
from fathomscan import atlas as A
import depth_registration as D
from depth_registration import slides as DS
steps = A._depth_steps(D)
threads = os.cpu_count()
out = {"cpu": os.cpu_count(), "sections": [], "slides": []}
warm = True
for R in map(Path, sys.argv[2:]):
    entries = []
    for s in sorted(p.name for p in R.iterdir() if (p / "atlas_registration.json").exists()):
        sl, ss, name, doc = A.load_registration(R / s / "atlas_registration.json"); entries.append(A.SlideEntry(R / s, sl, ss))
    items = A.series_items(entries)
    ch = items[0].slide.channels[0] if "385" not in items[0].slide.channels else "385"
    slides = [e.slide for e in entries]
    for sl in slides:
        f = max(1, int(round(A.MODEL_OVERVIEW_UM / sl.um_per_px)))
        vh, vw = sl.shape
        ov = sl.crop_mean(ch, 0, vh, 0, vw, 1, f)
        if warm:
            DS.section_map(ov, sl.um_per_px * f)
        t0, c0 = time.perf_counter(), time.process_time()
        DS.section_map(ov, sl.um_per_px * f)
        out["slides"].append({"brain": R.name, "wall": time.perf_counter() - t0, "cpu": time.process_time() - c0,
                              "px": list(ov.shape)})
    for it in items:
        img, upx = A.section_cutout(it.slide, it.section, ch, A.DEPTH_UM)
        if warm:
            steps["read"](img, upx, True, threads); warm = False
        t0, c0 = time.perf_counter(), time.process_time()
        steps["read"](img, upx, True, threads)
        out["sections"].append({"brain": R.name, "n": it.number, "wall": time.perf_counter() - t0,
                                "cpu": time.process_time() - c0, "px": list(img.shape)})
    print(R.name, len(slides), "slides", len(items), "sections", flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=1)
import numpy as np
for k in ("slides", "sections"):
    w = np.array([r["wall"] for r in out[k]]); print(k, len(w), "median %.3f mean %.3f sd %.3f" % (np.median(w), w.mean(), w.std()))
