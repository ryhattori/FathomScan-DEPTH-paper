"""Find the slide on the stage: frames along lines, at the current focus.

    python slide_survey.py <out dir> <line> [<line> ...] [exp_us=1000] [channel=385]

<line>: "x:<x0>,<x1>,<step>@<y>" (along X at fixed Y) or "y:<y0>,<y1>,<step>@<x>",
stage um. Each frame (one channel, lamp lit only for it) gives its mean above a
dark frame, its 99th percentile, the share of saturated pixels and its texture
(rms of a 32-px high-pass over the mean): bare stage reads only stray light,
glass with mounting medium reads several times that, a slide edge scatters
(textured), and a paper/frosted label is far brighter. Writes survey.json and
an 8x-reduced thumbnail per frame (thumbs.npz). Moves X and Y and one lamp only;
Z is left where it is. Runs through the real FathomScan window with isolated
settings and data, as seam_reference.py does.
"""
import json
import os
import shutil
import sys
import time
from pathlib import Path

OUTD = Path(sys.argv[1]).resolve()
LINES = [a for a in sys.argv[2:] if a[:2] in ("x:", "y:")]
OPTS = dict(a.split("=", 1) for a in sys.argv[2:] if "=" in a)
EXPOSURE = float(OPTS.get("exp_us", 1000))
CHANNEL = OPTS.get("channel", "385")
CODE = Path(os.environ.get("FATHOMSCAN_CODE") or r"C:\Users\USER\FathomScan")

points = []
for spec in LINES:
    axis, rest = spec.split(":", 1)
    rng, fixed = rest.split("@")
    a0, a1, st = (float(v) for v in rng.split(","))
    n = int(round((a1 - a0) / st)) + 1
    for i in range(n):
        v = a0 + i * st
        points.append({"line": spec, "x": v if axis == "x" else float(fixed),
                       "y": float(fixed) if axis == "x" else v})

if OUTD.exists():
    shutil.rmtree(OUTD)
DATA, INI = OUTD / "data", OUTD / "settings.ini"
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
cfg["output_dir"] = str(OUTD / "scans")
cfg["auto_home"] = False
cfg["laser_af_mode"] = "off"
dst.setValue("config/last", json.dumps(cfg))
dst.sync()
os.environ["FATHOMSCAN_SETTINGS_FILE"] = str(INI)
os.environ["FATHOMSCAN_DATA_DIR"] = str(DATA)
sys.path.insert(0, str(CODE))

import numpy as np                                                  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox           # noqa: E402
for _n in ("question", "information", "warning", "critical"):
    setattr(QMessageBox, _n, staticmethod(lambda *a, **k: QMessageBox.Yes))
app = QApplication([])
from scipy import ndimage                                           # noqa: E402
from fathomscan.camera import SOFTWARE                               # noqa: E402
from fathomscan.gui import MainWindow                                # noqa: E402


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
spec = next(c for c in w._read_channels() if c.name == CHANNEL)
binning = w.image_binning()
start = [float(v) for v in w.scope.position_um()]
print(f"objective {w._objective_tag()}, start {start[0]:.0f}, {start[1]:.0f}, z {start[2]:.1f}; "
      f"{len(points)} frames at {CHANNEL} nm, {EXPOSURE / 1000:g} ms", flush=True)
w.camera.configure(exposure_us=EXPOSURE, gain_db=0.0,
                   pixel_format=w.fmt_combo.currentText(), trigger=SOFTWARE)
w.camera.set_binning(binning)
w.camera.start()
thumbs = {}
full = 4095 * 16
started = time.monotonic()
try:
    dark = np.mean([w.camera.grab().astype(np.float32) for _ in range(4)], axis=0)
    for k, p in enumerate(points):
        w.scope.move_xy(p["x"], p["y"])
        w.scope.select_channel(spec, settle=True)
        frame = w.camera.grab()
        w.scope.channel_off(spec, wait=True)
        f = frame.astype(np.float32) - dark
        m = float(f.mean())
        hp = f - ndimage.uniform_filter(f, 32)
        p.update(mean=m, p99=float(np.percentile(f, 99)), sat=float(np.mean(frame >= full - 32)),
                 texture=float(hp[64:-64, 64:-64].std() / max(abs(m), 1.0)))
        thumbs[f"t{k:04d}"] = f[::8, ::8].astype(np.float32)
        if (k + 1) % 25 == 0 or k + 1 == len(points):
            print(f"[{k + 1}/{len(points)}] {time.monotonic() - started:.0f} s", flush=True)
finally:
    try:
        w.camera.stop()
        w.camera.set_binning(1)
    except Exception as exc:                                      # noqa: BLE001
        print("restore:", exc)
    w._all_leds_off()
    (OUTD / "survey.json").write_text(json.dumps({"start": start, "exposure_us": EXPOSURE,
                                                   "channel": CHANNEL, "points": points}, indent=1))
    np.savez_compressed(str(OUTD / "thumbs.npz"), **thumbs)
    w.close()
    pump(1.0)
print("done", flush=True)
