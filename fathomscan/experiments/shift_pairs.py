"""Half-frame shift pairs on tissue: the lamp's left-right and top-bottom balance.

    python shift_pairs.py <out dir> <fields.json> [n=8] [exp=385:4000,473:10000,568:20000]
                          [dz=0] [paired_dark=568]

For each field (x, y, z from fields.json), two stage positions half a frame
apart along X (the same tissue then lies in the right half of one frame and
the left half of the other), visited A B B A so that bleaching, linear in the
number of exposures, cancels; then the same along Y. Every visit takes all
channels at the scan's exposures, at the field's own focus height. Nothing
about the specimen survives the comparison of the two views of the same
tissue except the lamp profile's difference between the two halves of the
frame - which is exactly what a uniform slide with its own gradient cannot
tell apart from that gradient. Runs through the real FathomScan window with
isolated settings and data, as seam_reference.py does; moves X, Y, Z and the
lamps only, and puts the focus back where it was.

On the uniform slide itself (defocused by dz from each field's z) the two views
see the same patch of slide, so the slide's own gradient cancels as well.
paired_dark: channels whose lamp frames are each followed by a lamps-off frame
(saved as ..._dark.tif) - the uniform slide phosphoresces after 568.
"""
import json
import os
import shutil
import sys
import time
from pathlib import Path

OUTD = Path(sys.argv[1]).resolve()
FIELDS = json.loads(Path(sys.argv[2]).read_text())
OPTS = dict(a.split("=", 1) for a in sys.argv[3:])
N = int(OPTS.get("n", 8))
DZ = float(OPTS.get("dz", 0))
PAIRED = set(filter(None, OPTS.get("paired_dark", "").split(",")))
EXP = {k: float(v) for k, v in (p.split(":") for p in OPTS.get("exp", "385:4000,473:10000,568:20000").split(","))}
CHANNELS = list(EXP)
CODE = Path(os.environ.get("FATHOMSCAN_CODE") or r"C:\Users\USER\FathomScan")
UPP = 1.6894
HALF = {"x": 1024 * UPP, "y": 750 * UPP}         # half a frame (2048 x 1500 at bin 2), um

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
cfg["laser_af_mode"] = "off"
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
specs = {c.name: c for c in w._read_channels()}
binning = w.image_binning()
assert binning == 2, f"expected bin 2, got {binning}"
z_start = float(w.scope.position_um()[2])
current = [None]


def set_exposure(us):
    if current[0] != us:
        w.camera.stop()
        w.camera.configure(exposure_us=us, gain_db=0.0,
                           pixel_format=w.fmt_combo.currentText(), trigger=SOFTWARE)
        w.camera.set_binning(binning)
        w.camera.start()
        current[0] = us


w.camera.configure(exposure_us=EXP[CHANNELS[0]], gain_db=0.0,
                   pixel_format=w.fmt_combo.currentText(), trigger=SOFTWARE)
w.camera.set_binning(binning)
w.camera.start()
current[0] = EXP[CHANNELS[0]]
index = {"exposure_us": EXP, "half_um": HALF, "fields": [], "frames": []}
started = time.monotonic()
try:
    for i, fld in enumerate(FIELDS[:N]):
        index["fields"].append(fld)
        w.scope.move_xy(fld["x"], fld["y"])
        z = float(w.scope.move_focus(fld["z"] + DZ))
        for axis in ("x", "y"):
            for visit, side in enumerate("ABBA"):
                s = -0.5 if side == "A" else 0.5
                x = fld["x"] + (s * HALF["x"] if axis == "x" else 0.0)
                y = fld["y"] + (s * HALF["y"] if axis == "y" else 0.0)
                w.scope.move_xy(x, y)
                for ch in CHANNELS:
                    set_exposure(EXP[ch])
                    w.scope.select_channel(specs[ch], settle=True)
                    frame = w.camera.grab()
                    w.scope.channel_off(specs[ch], wait=True)
                    name = f"f{i:02d}_{axis}_{visit}{side}_ch{ch}.tif"
                    tifffile.imwrite(str(FR / name), frame)
                    rec = {"field": i, "axis": axis, "visit": visit, "side": side,
                           "channel": ch, "x": x, "y": y, "z": z, "file": name}
                    if ch in PAIRED:
                        rec["dark_file"] = name.replace(".tif", "_dark.tif")
                        tifffile.imwrite(str(FR / rec["dark_file"]), w.camera.grab())
                    index["frames"].append(rec)
        print(f"field {i} r{fld['r']}c{fld['c']} done ({time.monotonic() - started:.0f} s)", flush=True)
finally:
    try:
        w.scope.move_focus(z_start)
        w.camera.stop()
        w.camera.set_binning(1)
    except Exception as exc:                                      # noqa: BLE001
        print("restore:", exc)
    w._all_leds_off()
    (OUTD / "index.json").write_text(json.dumps(index, indent=1))
    w.close()
    pump(1.0)
print(f"done: {len(index['frames'])} frames in {time.monotonic() - started:.0f} s; focus back at {z_start:.1f}", flush=True)
