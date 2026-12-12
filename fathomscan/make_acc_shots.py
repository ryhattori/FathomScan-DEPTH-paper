"""Fig. 6b,c from the 12 Nov 2026 brain (AAV-tdTomato aimed at Cg1/Cg2) as FathomScan registered it (replay folder
C:/FathomScan-tmp/replay_nov12, current code): b, the atlas window on the section nearest the injection's centre (AP
4.9 mm), DAPI and tdTomato shown; c, the 3D explorer with the target areas picked out together (Cg1: A24b, A24b2;
Cg2: A24a2) and the crosshair at the injection. Writes figures/v9/assets/acc_20261112/f6b_window.png,
f6c_explorer.png, shots.json.

    python make_acc_shots.py [replay folder]"""
import json
import os
import sys
import time
from pathlib import Path

FS = Path("C:/Users/USER/FathomScan")
sys.path.insert(0, str(FS))
sys.path.insert(0, str(FS / "tests"))
os.environ["QT_QPA_PLATFORM"] = "windows"
import _isolate  # noqa: E402,F401  - scratch settings, never the user's

import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

for _n in ("warning", "information", "question", "critical"):
    setattr(QMessageBox, _n, staticmethod(lambda *a, **k: QMessageBox.Yes))
from fathomscan import atlas as A  # noqa: E402
from fathomscan.atlas3d import BrainExplorer  # noqa: E402
from fathomscan.atlaswindow import AtlasWindow  # noqa: E402
import atexit  # noqa: E402
from fathomscan import atlaswindow as AW  # noqa: E402
from fathomscan.widgets import build_stylesheet  # noqa: E402

R = Path(sys.argv[1] if len(sys.argv) > 1 else "C:/FathomScan-tmp/replay_nov12")
OUT = Path(__file__).resolve().parent / "figures" / "v9" / "assets" / "acc_20261112"
SIZE = (1680, 1000)
AP_PICK = 4.88
TARGET = ["A24b (Cg1)", "A24b2 (Cg1)", "A24a2 (Cg2)"]
COLOURS = {"385": (90, 130, 255), "473": (0, 255, 0), "568": (255, 40, 40)}


def spin(app, seconds=0.0, n=20):
    t = time.time()
    while True:
        for _ in range(n):
            app.processEvents()
        if time.time() - t >= seconds:
            return
        time.sleep(0.05)


app = QApplication.instance() or QApplication([])
app.setStyleSheet(build_stylesheet())
w = AtlasWindow(R / "slot1")
w.setAttribute(Qt.WA_DontShowOnScreen, True)
w.resize(*SIZE)
w.show()
spin(app, 1.0)
items = [i for i in A.series_items(w.entries) if i.section.placement is not None]
it = min(items, key=lambda i: abs(i.section.placement.ap_um / 1000 - AP_PICK))
e = w.entries[it.slide_index - 1]
sec = A.real_section(it.section)
w._select_entry(e, next(s for s in e.sections if A.real_section(s) is sec))      # noqa: SLF001
spin(app, 0.5)
# colour rule 4 Dec 2026: atlas outlines white over the red tdTomato; the user's own outline colour is put back on exit
_st = AW._settings()                                               # noqa: SLF001
_old_line = _st.value("atlas/line_colour")                          # None if the user never chose one


def _restore_line():
    AW.set_line_style(colour=_old_line or "#ffd700")
    if _old_line is None:
        s = AW._settings()                                          # noqa: SLF001
        s.remove("atlas/line_colour")
        s.sync()


atexit.register(_restore_line)
w._set_line_colour("#ffffff")             # noqa: SLF001
for ch, c in w.chk_disp.items():                                  # DAPI and tdTomato over each other
    c.setChecked(ch in ("385", "568"))
spin(app, 1.0)
w.overview.fit()
w.view.fit()
spin(app, 1.0)
pix = w.grab()
pix.save(str(OUT / "f6b_window.png"))
info = {"section_in_series": it.number, "slide": it.slide_index, "ap_mm": round(sec.placement.ap_um / 1000.0, 2),
        "sections": len(items), "slides": len(w.entries),
        "face_down": sorted(i.number for i in items if i.section.placement.mirrored),
        "window_px": [pix.width(), pix.height()]}

ex = BrainExplorer(items, w.atlas, ["385", "568"], {k: COLOURS[k] for k in ("385", "568")},
                   spacing_um=w.sp_spacing.value(), voxel_um=20.0, fill="nearest", tissue_channel="385",
                   name=w._series_name(), auto_build=False)                                     # noqa: SLF001
ex.setAttribute(Qt.WA_DontShowOnScreen, True)
ex.resize(*SIZE)
ex.show()
ex.rebuild(wait=True)
spin(app, 2.0)
ex.auto_brightness()
by = {s["acronym"]: sid for sid, s in w.atlas.structures.items()}
for a in TARGET:
    ex._select(by[a], add=True)                                   # noqa: SLF001
# the crosshair at the injection core's centre (round25/extent3d.py: AP 5.06, DV 1.73 mm, ML +0.03 from the midline)
core = json.load(open(OUT / "extent3d.json"))["levels"]["5.0"]["centre_mm"]
ex.cursor = np.array([core["AP"] * 1000, core["DV"] * 1000, w.atlas.midline_ml_um + core["ML_from_midline"] * 1000])
ex._native_k = ex._nearest_k(ex.cursor)                           # noqa: SLF001
spin(app, 1.0)
for p in ex.panels.values():
    p.view.fit()
ex.render_all()
ex._update_3d()                                                   # noqa: SLF001
spin(app, 3.0)
pix = ex.grab()
pix.save(str(OUT / "f6c_explorer.png"))
info["explorer_px"] = [pix.width(), pix.height()]
info["3d_drawn"] = bool(getattr(ex.view3d, "available", False))
info["picked"] = TARGET
json.dump(info, open(OUT / "shots.json", "w"), indent=1)
print(json.dumps(info))
ex.close()
w.close()
spin(app)
os._exit(0)
