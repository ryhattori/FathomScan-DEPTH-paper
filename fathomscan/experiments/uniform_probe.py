"""Find the uniform (flat-field) slide on the stage: short frames along a line.

    python uniform_probe.py <out dir> x0,x1,step y [exp_us=1000] [channels=385,473,568]

At each stage position (Z left where it is - nothing is focused), one frame
per channel with that channel's lamp, plus a dark frame at the same exposure.
Writes probe.json (per position and channel: mean above dark, saturation
share, and texture - the rms of a 32-px-scale high-pass relative to the mean,
which is small on a uniform slide and large on tissue) and a thumbnail per
position. Runs through the real FathomScan window with isolated settings and
data, as seam_reference.py does; moves only X and Y, and the lamps.
"""
import json
import os
import shutil
import sys
import time
from pathlib import Path

OUTD = Path(sys.argv[1]).resolve()
xs_spec, Y = sys.argv[2], float(sys.argv[3])
OPTS = dict(a.split("=", 1) for a in sys.argv[4:])
EXPOSURE = float(OPTS.get("exp_us", 1000))
CHANNELS = OPTS.get("channels", "385,473,568").split(",")
CODE = Path(os.environ.get("FATHOMSCAN_CODE") or r"C:\Users\USER\FathomScan")
x0, x1, step = (float(v) for v in xs_spec.split(","))
XS = []
x = x0
while x <= x1 + 1e-6:
    XS.append(x)
    x += step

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
from PySide6.QtGui import QImage                                    # noqa: E402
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
specs = {c.name: c for c in w._read_channels()}
binning = w.image_binning()
start = w.scope.position_um()
print(f"objective {w._objective_tag()}, binning {binning}, start at "
      f"{start[0]:.0f}, {start[1]:.0f}, z {start[2]:.1f}; {len(XS)} positions at y {Y:.0f}, "
      f"{EXPOSURE / 1000:g} ms", flush=True)
out = {"objective": w._objective_tag(), "binning": binning, "exposure_us": EXPOSURE,
       "start": list(map(float, start)), "positions": []}
w.camera.configure(exposure_us=EXPOSURE, gain_db=0.0,
                   pixel_format=w.fmt_combo.currentText(), trigger=SOFTWARE)
w.camera.set_binning(binning)
w.camera.start()
try:
    dark = w.camera.grab().astype(np.float32)
    out["dark_mean"] = float(dark.mean())
    full = 4095 * 16
    for x in XS:
        w.scope.move_xy(x, Y)
        pos = {"x": x, "y": Y, "channels": {}}
        thumbs = []
        for name in CHANNELS:
            spec = specs[name]
            w.scope.select_channel(spec, settle=True)
            frame = w.camera.grab()
            w.scope.channel_off(spec, wait=True)
            f = frame.astype(np.float32) - dark
            m = float(f.mean())
            hp = f - ndimage.uniform_filter(f, 32)
            pos["channels"][name] = {"mean": m, "sat": float(np.mean(frame >= full - 32)),
                                     "texture": float(hp[64:-64, 64:-64].std() / max(m, 1.0)),
                                     "p1": float(np.percentile(f, 1)), "p99": float(np.percentile(f, 99))}
            thumbs.append(f[::8, ::8])
        out["positions"].append(pos)
        line = "  ".join(f"{n}: {c['mean']:7.0f} tex {c['texture']:.3f} sat {100 * c['sat']:.1f}%"
                         for n, c in pos["channels"].items())
        print(f"x {x:7.0f}: {line}", flush=True)
        t = np.concatenate([np.clip(a / max(np.percentile(a, 99.5), 1.0), 0, 1) for a in thumbs], axis=1)
        g = (t * 255).astype(np.uint8)
        QImage(g.tobytes(), g.shape[1], g.shape[0], g.shape[1], QImage.Format_Grayscale8).copy().save(
            str(OUTD / f"thumb_x{int(x):06d}.png"))
finally:
    try:
        w.camera.stop()
        w.camera.set_binning(1)
    except Exception as exc:                                      # noqa: BLE001
        print("camera restore:", exc)
    w._all_leds_off()
    (OUTD / "probe.json").write_text(json.dumps(out, indent=1))
    w.close()
    pump(1.0)
print("done", flush=True)
