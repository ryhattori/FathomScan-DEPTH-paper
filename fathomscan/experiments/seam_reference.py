"""Seam-straddling reference frames: ground truth for stitching.

    python seam_reference.py <scan area folder> <out dir> [channel=385] [exp_us=<scan's>]

For every seam of a finished FathomScan scan (each pair of neighbouring
fields, along X and along Y), one extra frame is taken centred on the seam,
at the mean of the two fields' imaged heights, with the scan's own channel,
exposure, binning and lamp pulsing. A single exposure shows both sides of the
seam in their true relative position, so registering its two halves against
the two tiles gives the true offset between those tiles - with no calibration
target and no reliance on the overlap the stitcher itself used. A few frames
at field centres are taken as controls. The slide must not have been moved
since the scan.

Runs through the real FathomScan window with isolated settings and data, as
zstack_truth.py does; it moves the stage, focus and lamps.
"""
import json
import os
import shutil
import sys
import time
from pathlib import Path

SCAN = Path(sys.argv[1]).resolve()
OUTD = Path(sys.argv[2]).resolve()
OPTS = dict(a.split("=", 1) for a in sys.argv[3:])
CHANNEL = OPTS.get("channel", "385")
# FATHOMSCAN_CODE runs a given checkout (e.g. a release export) instead of the working copy
CODE = Path(os.environ.get("FATHOMSCAN_CODE") or r"C:\Users\USER\FathomScan")

acq = json.loads((SCAN / "acquisition.json").read_text())
recs = {(r["row"], r["col"]): r for r in acq["records"] if r["channel"] == CHANNEL}
EXPOSURE = float(OPTS.get("exp_us", next(iter(recs.values()))["exposure_us"]))
jobs = []
for (row, col), a in sorted(recs.items()):
    for kind, nb in (("x", (row, col + 1)), ("y", (row + 1, col))):
        b = recs.get(nb)
        if b is None:
            continue
        jobs.append({"kind": kind, "a": [row, col], "b": list(nb),
                     "x": (a["target_x_um"] + b["target_x_um"]) / 2,
                     "y": (a["target_y_um"] + b["target_y_um"]) / 2,
                     "z": (a["actual_z_um"] + b["actual_z_um"]) / 2})
rows, cols = max(k[0] for k in recs), max(k[1] for k in recs)
for rc in [(0, 0), (rows // 2, cols // 2), (rows, cols), (rows // 3, 1), (2 * rows // 3, cols - 1), (rows // 2, 0)]:
    a = recs[rc]
    jobs.append({"kind": "centre", "a": list(rc), "b": None, "x": a["target_x_um"],
                 "y": a["target_y_um"], "z": a["actual_z_um"]})

if OUTD.exists():
    shutil.rmtree(OUTD)
DATA, INI, FR = OUTD / "data", OUTD / "settings.ini", OUTD / "frames"
DATA.mkdir(parents=True)
FR.mkdir()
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
dst.setValue("config/last", json.dumps(cfg))
dst.sync()
os.environ["FATHOMSCAN_SETTINGS_FILE"] = str(INI)
os.environ["FATHOMSCAN_DATA_DIR"] = str(DATA)
sys.path.insert(0, str(CODE))

import tifffile                                                     # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox           # noqa: E402
for _n in ("question", "information", "warning", "critical"):
    setattr(QMessageBox, _n, staticmethod(lambda *a, **k: QMessageBox.Yes))
app = QApplication([])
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
scan_binning = 2 if acq["pixel_size_um"]["x"] > 1.2 else 1       # 1.69 um/px at bin 2, 4x
assert binning == scan_binning, f"image mode bins {binning}, the scan binned {scan_binning}"
print(f"{len(jobs)} frames ({sum(j['kind'] == 'x' for j in jobs)} X seams, "
      f"{sum(j['kind'] == 'y' for j in jobs)} Y seams, {sum(j['kind'] == 'centre' for j in jobs)} controls); "
      f"channel {spec.name}, {EXPOSURE / 1000:g} ms, binning {binning}", flush=True)
w.camera.configure(exposure_us=EXPOSURE, gain_db=spec.gain_db,
                   pixel_format=w.fmt_combo.currentText(), trigger=SOFTWARE)
w.camera.set_binning(binning)
w.camera.start()
started = time.monotonic()
try:
    for k, j in enumerate(jobs):
        w.scope.move_xy(j["x"], j["y"])
        j["z_actual"] = float(w.scope.move_focus(j["z"]))
        w.scope.select_channel(spec, settle=True)
        frame = w.camera.grab()
        w.scope.channel_off(spec, wait=True)
        x, y, _ = w.scope.position_um()
        j["x_actual"], j["y_actual"] = float(x), float(y)
        name = (f"{j['kind']}_r{j['a'][0]:02d}c{j['a'][1]:02d}"
                + (f"_r{j['b'][0]:02d}c{j['b'][1]:02d}" if j["b"] else "") + f"_ch{CHANNEL}.tif")
        tifffile.imwrite(str(FR / name), frame)
        j["file"] = name
        if (k + 1) % 20 == 0 or k + 1 == len(jobs):
            print(f"[{k + 1}/{len(jobs)}] {time.monotonic() - started:.0f} s", flush=True)
finally:
    try:
        w.camera.stop()
        w.camera.set_binning(1)
    except Exception as exc:                                      # noqa: BLE001
        print("camera restore:", exc)
    w._all_leds_off()
    (OUTD / "index.json").write_text(json.dumps(
        {"scan": str(SCAN), "channel": CHANNEL, "exposure_us": EXPOSURE, "binning": binning,
         "frames": [j for j in jobs if "file" in j]}, indent=1))
    w.close()
    pump(1.0)
print(f"done: {sum('file' in j for j in jobs)} frames in {time.monotonic() - started:.0f} s -> {OUTD}", flush=True)
