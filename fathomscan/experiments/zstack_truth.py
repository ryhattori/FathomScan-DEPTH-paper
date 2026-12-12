"""Ground-truth focus: a z-stack at every field of a scan's grid.

    python zstack_truth.py <out.json> <positions.json> [half=30] [step=2] [channel=385] [exp_us=5000] [save=1]

positions.json is a list of {"row", "col", "x", "y", "z0"} - typically the
fields of a finished FathomScan scan, centred on the height that scan used.
At each field the focus axis steps through z0 +/- half, and one frame of the
channel is taken per plane at the SCAN's own exposure, binning and intensity,
the lamp pulsed around each exposure exactly as in a scan. Every plane is
scored three ways, so the reference does not favour any one method:

  fathomscan  FathomScan's own score (brightness-normalised gradient energy)
  brenner     Brenner gradient (squared 2-pixel difference), / mean^2
  normvar     normalised variance, var / mean

on a 2x2 block-averaged copy (to keep shot noise from dominating a 5-ms
frame). Each metric's best plane is the peak of a Gaussian (log-parabola)
through the best sample and its neighbours. Fields whose curve is flat
(max/min < 1.15) have no reliable truth and are marked so.

Runs through the real FathomScan window with isolated settings and data, as
the other harnesses here do; it moves the stage, focus and lamps.
"""
import json
import math
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

OUT = Path(sys.argv[1]).resolve()
POS = json.loads(Path(sys.argv[2]).read_text())
OPTS = dict(a.split("=", 1) for a in sys.argv[3:])
HALF = float(OPTS.get("half", 30))
STEP = float(OPTS.get("step", 2))
CHANNEL = OPTS.get("channel", "385")
EXPOSURE = float(OPTS.get("exp_us", 5000))
SAVE = OPTS.get("save", "0") == "1"             # keep every plane's frame (for inspection)
# FATHOMSCAN_CODE runs a given checkout (e.g. a release export) instead of the working copy
CODE = Path(os.environ.get("FATHOMSCAN_CODE") or r"C:\Users\USER\FathomScan")

RUN = OUT.parent / (OUT.stem + "_run")
if RUN.exists():
    shutil.rmtree(RUN)
DATA, INI = RUN / "data", RUN / "settings.ini"
DATA.mkdir(parents=True)
REAL = Path.home() / "Documents" / "FathomScan"
for f in REAL.iterdir():
    if f.is_file() and f.name != "fathomscan.log":
        shutil.copy2(f, DATA / f.name)
from PySide6.QtCore import QSettings                              # noqa: E402

src = QSettings("FathomScan", "FathomScan")
dst = QSettings(str(INI), QSettings.IniFormat)
for k in src.allKeys():
    dst.setValue(k, src.value(k))
cfg = json.loads(src.value("config/last"))
cfg["output_dir"] = str(RUN / "scans")
cfg["auto_home"] = False
dst.setValue("config/last", json.dumps(cfg))
dst.sync()
os.environ["FATHOMSCAN_SETTINGS_FILE"] = str(INI)
os.environ["FATHOMSCAN_DATA_DIR"] = str(DATA)
sys.path.insert(0, str(CODE))

from PySide6.QtWidgets import QApplication, QMessageBox           # noqa: E402
for _n in ("question", "information", "warning", "critical"):
    setattr(QMessageBox, _n, staticmethod(lambda *a, **k: QMessageBox.Yes))
app = QApplication([])
from fathomscan.camera import SOFTWARE                               # noqa: E402
from fathomscan.finefocus import sharpness                           # noqa: E402
from fathomscan.gui import MainWindow                                # noqa: E402


def pump(seconds):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        app.processEvents()
        time.sleep(0.02)


def block2(a):
    h, w = (a.shape[0] // 2) * 2, (a.shape[1] // 2) * 2
    a = a[:h, :w].astype(np.float32)
    return 0.25 * (a[0::2, 0::2] + a[1::2, 0::2] + a[0::2, 1::2] + a[1::2, 1::2])


def scores(frame):
    b = block2(frame)
    m = float(b.mean()) or 1.0
    br = float(np.mean((b[:, 2:] - b[:, :-2]) ** 2)) / (m * m)
    nv = float(b.var()) / m
    return {"fathomscan": float(sharpness(frame)), "brenner": br, "normvar": nv}


def gaussian_peak(zs, vals):
    v = np.asarray(vals, float)
    i = int(np.argmax(v))
    if i == 0 or i == len(v) - 1:
        return float(zs[i]), True
    lo, mid, hi = v[i - 1], v[i], v[i + 1]
    if min(lo, mid, hi) > 0:
        lo, mid, hi = math.log(lo), math.log(mid), math.log(hi)
    d = 2 * mid - lo - hi
    off = 0.5 * (hi - lo) / d if abs(d) > 1e-12 else 0.0
    return float(zs[i] + off * (zs[1] - zs[0])), False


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
spec = next(c for c in w._read_channels() if c.name == CHANNEL)
binning = w.image_binning()
print(f"channel {spec.name} (LED {spec.led_channel}, intensity {spec.intensity}), exposure "
      f"{EXPOSURE / 1000:g} ms, gain {spec.gain_db} dB, binning {binning}; "
      f"+/-{HALF:g} um in {STEP:g} um steps at {len(POS)} fields", flush=True)
w.camera.configure(exposure_us=EXPOSURE, gain_db=spec.gain_db,
                   pixel_format=w.fmt_combo.currentText(), trigger=SOFTWARE)
w.camera.set_binning(binning)
w.camera.start()
offsets = np.arange(-HALF, HALF + STEP / 2, STEP)
results = []
started = time.monotonic()
try:
    for k, p in enumerate(POS):
        w.scope.move_xy(p["x"], p["y"])
        zs, rows = [], []
        for d in offsets:
            z = w.scope.move_focus(p["z0"] + float(d))
            w.scope.select_channel(spec, settle=True)
            frame = w.camera.grab()
            w.scope.channel_off(spec, wait=True)
            zs.append(float(z))
            rows.append(scores(frame))
            if SAVE:
                import tifffile
                (RUN / "frames").mkdir(exist_ok=True)
                tifffile.imwrite(str(RUN / "frames" / f"r{p['row']:02d}c{p['col']:02d}_z{d:+05.1f}.tif"),
                                 frame)
        entry = {"row": p["row"], "col": p["col"], "x": p["x"], "y": p["y"], "z0": p["z0"],
                 "zs": zs, "scores": rows, "best": {}, "edge": {}, "contrast": {}}
        for metric in ("fathomscan", "brenner", "normvar"):
            vals = [r[metric] for r in rows]
            bz, edge = gaussian_peak(zs, vals)
            entry["best"][metric] = bz
            entry["edge"][metric] = edge
            entry["contrast"][metric] = float(max(vals) / max(min(vals), 1e-12))
        results.append(entry)
        el = time.monotonic() - started
        print(f"[{k + 1}/{len(POS)}] r{p['row']:02d}c{p['col']:02d} best "
              f"fs {entry['best']['fathomscan'] - p['z0']:+6.1f}  br {entry['best']['brenner'] - p['z0']:+6.1f}"
              f"  nv {entry['best']['normvar'] - p['z0']:+6.1f} um  (contrast "
              f"{entry['contrast']['fathomscan']:.2f}; {el:.0f} s)", flush=True)
finally:
    try:
        w.camera.stop()
        w.camera.set_binning(1)
    except Exception as exc:                                      # noqa: BLE001
        print("camera restore:", exc)
    w._all_leds_off()
    OUT.write_text(json.dumps({"channel": CHANNEL, "exposure_us": EXPOSURE, "binning": binning,
                               "half": HALF, "step": STEP, "fields": results}, indent=1))
    w.close()
    pump(1.0)
print(f"done: {len(results)} fields in {time.monotonic() - started:.0f} s -> {OUT}", flush=True)
