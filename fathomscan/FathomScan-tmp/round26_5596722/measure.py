"""Fig. 6e: the 29 Oct brain (replay_nov12, registered by a8e3cfa) measured as the app's defaults: nuclei in 385 (DAPI),
each scored positive in 568 (Ai236 ChroME2s-oScarlet) and 473 (jGCaMP8s); per region and hemisphere + per cell."""
import sys, time, pickle
from pathlib import Path
sys.path.insert(0, "C:/Users/USER/FathomScan")
from PySide6.QtGui import QGuiApplication
app = QGuiApplication([])
from fathomscan import atlas as A
R = Path("C:/FathomScan-tmp/replay_nov12_5596722")
OUT = Path("C:/FathomScan-tmp/round26_5596722/measure")
OUT.mkdir(exist_ok=True)
entries = []
for s in sorted(p.name for p in R.iterdir() if (p / "atlas_registration.json").exists()):
    sl, ss, name, doc = A.load_registration(R / s / "atlas_registration.json"); entries.append(A.SlideEntry(R / s, sl, ss))
items = A.series_items(entries); atlas = A.Atlas.load(name)
print("atlas", name, "items", len(items), flush=True)
opts = A.MeasureOptions(area=True, intensity=("mean",), channels=("385", "568"), cells=False, cell_channel="385",
                        cell_threshold=4.0, cell_method="nuclei", nucleus_um=8.0, hemispheres=True,
                        positive_channels=(), positive_threshold=3.0, positive_auto=True,
                        positive_measure="body", positive_local=None, level="leaf", tissue_only=True,
                        tissue_channel="385")
cells = []
t0 = time.monotonic()
rows = A.measure_items(items, atlas, opts, progress=lambda d, n: print(f"  {d}/{n} {time.monotonic()-t0:.0f} s", flush=True),
                       )
A.write_csv(rows, OUT / "regions.csv")

pickle.dump({"atlas": name}, open(OUT / "meta.pkl", "wb"))
print("done", len(rows), "rows", f"{time.monotonic()-t0:.0f} s")
