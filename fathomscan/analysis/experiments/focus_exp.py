"""Does a shorter fine-focus exposure focus as well, and how much faster is it?

usage: focus_exp.py <tag> <exposures_us comma list> [reps]

Connects through the real window (isolated settings/data, as run_gui_scan.py),
then at each field of focus_fields.json runs the PRODUCTION verify sweep
(Acquisition._fine_focus, lazy) from deliberately offset starting heights,
interleaving the exposures so drift and bleaching hit every arm alike. Also
one full (escalation) sweep per exposure per field as a wide-window referee.
Writes focus_exp_<tag>.json with every sweep.
"""
import json
import os
import shutil
import sys
import time
from pathlib import Path

TAG = sys.argv[1]
ARMS_ARG = sys.argv[2]
LAMP_ARMS = ARMS_ARG in ("held,pulsed", "pulsed,held")
CAM_ARMS = set(ARMS_ARG.split(",")) <= {"gamma", "linear", "linpow"}
EXPOSURES = ([15000.0] if (LAMP_ARMS or CAM_ARMS) else [float(x) for x in ARMS_ARG.split(",")])
ARMS = (ARMS_ARG.split(",") if (LAMP_ARMS or CAM_ARMS) else EXPOSURES)
LABELLED = LAMP_ARMS or CAM_ARMS
REPS = int(sys.argv[3]) if len(sys.argv) > 3 else 3
S = Path(__file__).resolve().parent
CODE = Path(r"C:\Users\USER\FathomScan")
RUN = S / "gui_runs" / f"focus_{TAG}"
if RUN.exists():
    shutil.rmtree(RUN)
DATA, INI = RUN / "data", RUN / "settings.ini"
DATA.mkdir(parents=True)
REAL = Path.home() / "Documents" / "FathomScan"
for f in REAL.iterdir():
    if f.is_file() and f.name != "fathomscan.log":
        shutil.copy2(f, DATA / f.name)
from PySide6.QtCore import QSettings                             # noqa: E402

src = QSettings("FathomScan", "FathomScan")
dst = QSettings(str(INI), QSettings.IniFormat)
for k in src.allKeys():
    dst.setValue(k, src.value(k))
cfg = json.loads(src.value("config/last"))
cfg["output_dir"] = str(RUN / "scans")
cfg["auto_home"] = False
cfg["laser_af_mode"] = "seed"
dst.setValue("config/last", json.dumps(cfg))
dst.sync()
os.environ["FATHOMSCAN_SETTINGS_FILE"] = str(INI)
os.environ["FATHOMSCAN_DATA_DIR"] = str(DATA)
sys.path.insert(0, str(CODE))

from PySide6.QtWidgets import QApplication, QMessageBox          # noqa: E402
for _n in ("question", "information", "warning", "critical"):
    setattr(QMessageBox, _n, staticmethod(lambda *a, **k: QMessageBox.Yes))
app = QApplication([])
import numpy as np                                                 # noqa: E402
from fathomscan.acquisition import Acquisition, ScanConfig         # noqa: E402
from fathomscan.camera import SOFTWARE                             # noqa: E402
from fathomscan.gui import MainWindow                              # noqa: E402


def pump(seconds):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        app.processEvents()
        time.sleep(0.02)


w = MainWindow()
w.show()
t0 = time.monotonic()
while not (w.scope is not None and w.camera is not None
           and w.btn_start.isEnabled()) and time.monotonic() - t0 < 120:
    pump(0.2)
assert w.btn_start.isEnabled(), "hardware did not connect"
pump(2.0)
w._stop_live()
w._all_leds_off()
area = w.regions[0]
config = ScanConfig(
    corner_a=(area.x0_um, area.y0_um), corner_b=(area.x1_um, area.y1_um),
    fov_um=(w.fov_x.value(), w.fov_y.value()), channels=w._read_channels(),
    output_dir=RUN / "scans", fine_focus=True,
    fine_focus_span_um=w.fine_span.value(), fine_focus_steps=w.fine_steps.value(),
    fine_focus_exposure_us=EXPOSURES[0],
    fine_focus_channel=w.fine_channel.currentText() or None,
    image_binning=w.image_binning(), settle_ms=float(w.settle_spin.value()),
    pixel_format=w.fmt_combo.currentText(), gain_db=w.gain_spin.value())
acq = Acquisition(w.scope, w.camera, config)
spec = config.fine_focus_spec()
print(f"focus channel {spec.name}, span {config.fine_focus_span_um}, steps "
      f"{config.fine_focus_steps}, binning {config.image_binning}", flush=True)
w.camera.configure(exposure_us=spec.exposure_us, gain_db=config.gain_db,
                   pixel_format=config.pixel_format, trigger=SOFTWARE)
w.camera.set_binning(config.image_binning)
acq._camera_binned = config.image_binning > 1
w.camera.start()

import PySpin                                                       # noqa: E402


def cam_mode(arm):
    """gamma: the factory 0.8 gamma over 10 bits, scored as is; linear: off,
    12 bits, scored as is; linpow: linear, scored on a 0.8-power copy."""
    import fathomscan.finefocus as _ffm
    _ffm.SCORE_GAMMA = 0.8 if arm == "linpow" else 1.0
    raw = w.camera._require()
    w.camera.stop()
    raw.GammaEnable.SetValue(arm == "gamma")
    node = PySpin.CEnumerationPtr(raw.GetNodeMap().GetNode("AdcBitDepth"))
    node.SetIntValue(node.GetEntryByName("Bit10" if arm == "gamma" else "Bit12").GetValue())
    w.camera.start()


def use_arm(exp):
    if LAMP_ARMS:
        config.focus_lamp_held = (exp == "held")
    elif CAM_ARMS:
        cam_mode(exp)
    else:
        config.fine_focus_exposure_us = exp


fields = json.load(open(S / "focus_fields.json"))
rng = np.random.default_rng(3)
out = []
try:
    for f in fields:
        w.scope.move_xy(f["x"], f["y"])
        for rep in range(REPS):
            offset = float(rng.uniform(-10.0, 10.0))
            order = ARMS if rep % 2 == 0 else ARMS[::-1]
            for exp in order:
                use_arm(exp)
                w.scope.move_focus(f["z"] + offset)
                t = time.perf_counter()
                res = acq._fine_focus(lazy=True)
                dt = time.perf_counter() - t
                out.append({"field": [f["row"], f["col"]], "exp_us": exp, "kind": "lazy",
                            "start": f["z"] + offset, "best": res.best_z,
                            "moved": res.moved, "edge": res.at_edge,
                            "contrast": res.contrast, "frames": len(res.zs),
                            "seconds": dt, "detail": res.detail})
                print(f"r{f['row']:02d}c{f['col']} {exp if LABELLED else exp / 1000:>6} lazy: start "
                      f"{offset:+5.1f} -> best {res.best_z - f['z']:+6.1f} um "
                      f"({'moved' if res.moved else 'NOT moved'}, x{res.contrast:.2f}, "
                      f"{len(res.zs)} fr, {dt:.2f} s)", flush=True)
        for exp in ARMS:
            use_arm(exp)
            w.scope.move_focus(f["z"])
            t = time.perf_counter()
            res = acq._fine_focus(lazy=False)
            dt = time.perf_counter() - t
            out.append({"field": [f["row"], f["col"]], "exp_us": exp, "kind": "full",
                        "start": f["z"], "best": res.best_z, "moved": res.moved,
                        "edge": res.at_edge, "contrast": res.contrast,
                        "frames": len(res.zs), "seconds": dt, "detail": res.detail})
            print(f"r{f['row']:02d}c{f['col']} {exp if LABELLED else exp / 1000:>6} FULL: best "
                  f"{res.best_z - f['z']:+6.1f} um (x{res.contrast:.2f}, "
                  f"{len(res.zs)} fr, {dt:.2f} s)", flush=True)
finally:
    if CAM_ARMS:
        try:
            cam_mode("linear")
        except Exception as exc:                                 # noqa: BLE001
            print("camera mode restore:", exc)
    try:
        w.camera.stop()
        w.camera.set_binning(1)
    except Exception as exc:                                     # noqa: BLE001
        print("camera restore:", exc)
    w._all_leds_off()
    json.dump(out, open(S / f"focus_exp_{TAG}.json", "w"), indent=1)
    w.close()
    pump(1.0)
print("done", flush=True)
