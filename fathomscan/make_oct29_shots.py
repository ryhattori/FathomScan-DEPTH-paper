"""Fig. 6b,c from the 29 Oct 2026 whole-brain scan as FathomScan registered it (the round14 replay folder after a
replay with d0ba4c8): b, the atlas window on the series, a face-down section shown (the one nearest the middle of
the series, by rule; since 6 Nov the best-fitted face-down one); c, the 3D explorer on the rebuilt brain. As FathomScan's tools/make_docs_atlas.py, for the whole
series. Writes figures/v9/assets/oct29/f6b_window.png, f6c_explorer.png, shots.json.

    python make_oct29_shots.py <replay folder> <capture.pkl>"""
import json
import os
import pickle
import sys
import time
from pathlib import Path

FS = Path("C:/Users/USER/FathomScan")
sys.path.insert(0, str(FS))
sys.path.insert(0, str(FS / "tests"))
os.environ["QT_QPA_PLATFORM"] = "windows"
import _isolate  # noqa: E402,F401  - scratch settings, never the user's

from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

for _n in ("warning", "information", "question", "critical"):
    setattr(QMessageBox, _n, staticmethod(lambda *a, **k: QMessageBox.Yes))
from fathomscan import atlas as A  # noqa: E402
from fathomscan.atlas3d import BrainExplorer  # noqa: E402
from fathomscan.atlaswindow import AtlasWindow  # noqa: E402
from fathomscan.widgets import build_stylesheet  # noqa: E402

R, CAP = Path(sys.argv[1]), Path(sys.argv[2])
OUT = Path(__file__).resolve().parent / "figures" / "v9" / "assets" / "oct29"
SIZE = (1680, 1000)


def spin(app, seconds=0.0, n=20):
    t = time.time()
    while True:
        for _ in range(n):
            app.processEvents()
        if time.time() - t >= seconds:
            return
        time.sleep(0.05)


cap = pickle.load(open(CAP, "rb"))
down = sorted(f["n"] for f in cap["faces"] if f["flip"])
n_all = len(cap["faces"])
snapd = {s["n"]: s.get("dice_after", 0.0) for s in cap["snaps"] if s.get("snapped")}
pick = max(down, key=lambda n: (snapd.get(n, 0.0), -n))       # the best-fitted face-down section (user, 6 Nov)

app = QApplication.instance() or QApplication([])
app.setStyleSheet(build_stylesheet())
w = AtlasWindow(R / "slot1")
w.setAttribute(Qt.WA_DontShowOnScreen, True)
w.resize(*SIZE)
w.show()
spin(app, 1.0)
it = next(i for i in A.series_items(w.entries) if i.number == pick)
e = w.entries[it.slide_index - 1]
sec = A.real_section(it.section)
w._select_entry(e, next(s for s in e.sections if A.real_section(s) is sec))      # noqa: SLF001
spin(app, 1.0)
w.overview.fit()
w.view.fit()
spin(app, 1.0)
pix = w.grab()
pix.save(str(OUT / "f6b_window.png"))
pl = sec.placement
info = {"dice_after": snapd.get(pick), "section_in_series": pick, "slide": it.slide_index, "section": sec.number, "ap_mm": pl.ap_um / 1000.0,
        "face_down": down, "sections": n_all, "slides": len(w.entries), "window_px": [pix.width(), pix.height()]}

ex = BrainExplorer(w.items(placed_only=True), w.atlas, w.entries[0].slide.channels, w.colours(),
                   spacing_um=w.sp_spacing.value(), voxel_um=20.0, fill="nearest",
                   tissue_channel=w.cmb_auto_channel.currentText(), name=w._series_name(),   # noqa: SLF001
                   auto_build=False)
ex.setAttribute(Qt.WA_DontShowOnScreen, True)
ex.resize(*SIZE)
ex.show()
ex.rebuild(wait=True)
spin(app, 2.0)
for p in ex.panels.values():
    p.view.fit()
ex.render_all()
spin(app, 2.0)
pix = ex.grab()
pix.save(str(OUT / "f6c_explorer.png"))
info["explorer_px"] = [pix.width(), pix.height()]
info["3d_drawn"] = bool(getattr(ex.view3d, "available", False))
json.dump(info, open(OUT / "shots.json", "w"), indent=1)
print(json.dumps(info))
ex.close()
w.close()
spin(app)
os._exit(0)
