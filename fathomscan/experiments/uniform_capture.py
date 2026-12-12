"""Frames of the uniform (flat-field) slide: positions x focus offsets x channels.

    python uniform_capture.py <out dir> <positions> [dz=0] [exp=385:1000,473:1000,568:1000]
                              [repeats=1] [save=1] [channels=385,473,568] [paired_dark=568]

<positions>: "x0,x1,nx;y0,y1,ny" (a grid, stage um) or "x,y|x,y|..." (a list).
dz: focus offsets from the current Z, um, comma-separated (each position is
visited at every offset). One dark frame per exposure used, lamps off. Saves
every frame (save=1) as <out>/frames/p###_dz<dz>_ch<nm>_<rep>.tif with an
index.json, and prints per frame: mean above dark, saturated share, texture
(rms of a 32-px high-pass over the mean). The focus is put back where it was
at the end. paired_dark lists channels whose every lamp frame is followed by a
lamps-off frame at the same exposure (saved as ..._dark.tif): at long
exposures the camera's dark level moves between frames by more than a weak
channel's signal can stand. Runs through the real FathomScan window with isolated settings and
data, as seam_reference.py does; moves X, Y, Z and the lamps only.
"""
import json
import os
import shutil
import sys
import time
from pathlib import Path

OUTD = Path(sys.argv[1]).resolve()
POS_SPEC = sys.argv[2]
OPTS = dict(a.split("=", 1) for a in sys.argv[3:])
DZ = [float(v) for v in OPTS.get("dz", "0").split(",")]
CHANNELS = OPTS.get("channels", "385,473,568").split(",")
EXP = {k: float(v) for k, v in (p.split(":") for p in OPTS.get("exp", "385:1000,473:1000,568:1000").split(","))}
REPEATS = int(OPTS.get("repeats", 1))
SAVE = OPTS.get("save", "1") == "1"
PAIRED = set(filter(None, OPTS.get("paired_dark", "").split(",")))
CODE = Path(os.environ.get("FATHOMSCAN_CODE") or r"C:\Users\USER\FathomScan")

if "|" in POS_SPEC or ";" not in POS_SPEC:
    POSITIONS = [tuple(float(v) for v in p.split(",")) for p in POS_SPEC.split("|")]
else:
    (x0, x1, nx), (y0, y1, ny) = [[float(v) for v in part.split(",")] for part in POS_SPEC.split(";")]
    nx, ny = int(nx), int(ny)
    POSITIONS = [(x0 + (x1 - x0) * i / max(nx - 1, 1), y0 + (y1 - y0) * j / max(ny - 1, 1))
                 for j in range(ny) for i in (range(nx) if j % 2 == 0 else reversed(range(nx)))]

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

import numpy as np                                                  # noqa: E402
import tifffile                                                     # noqa: E402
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
start = [float(v) for v in w.scope.position_um()]
z0 = start[2]
print(f"objective {w._objective_tag()}, binning {binning}, start {start[0]:.0f}, {start[1]:.0f}, "
      f"z {z0:.1f}; {len(POSITIONS)} positions x dz {DZ} x {CHANNELS} x {REPEATS}; exposures {EXP}", flush=True)
index = {"objective": w._objective_tag(), "binning": binning, "start": start, "dz": DZ,
         "exposure_us": EXP, "frames": [], "darks": {}}
full = 4095 * 16
current_exp = [None]


def set_exposure(us):
    if current_exp[0] != us:
        w.camera.stop()
        w.camera.configure(exposure_us=us, gain_db=0.0,
                           pixel_format=w.fmt_combo.currentText(), trigger=SOFTWARE)
        w.camera.set_binning(binning)
        w.camera.start()
        current_exp[0] = us


w.camera.configure(exposure_us=EXP[CHANNELS[0]], gain_db=0.0,
                   pixel_format=w.fmt_combo.currentText(), trigger=SOFTWARE)
w.camera.set_binning(binning)
w.camera.start()
current_exp[0] = EXP[CHANNELS[0]]
darks = {}
started = time.monotonic()
try:
    for us in sorted({EXP[c] for c in CHANNELS}):
        set_exposure(us)
        stack = [w.camera.grab().astype(np.float32) for _ in range(8)]
        darks[us] = np.mean(stack, axis=0)
        name = f"dark_{int(us)}us.tif"
        tifffile.imwrite(str(FR / name), darks[us].astype(np.float32))
        index["darks"][str(us)] = {"file": name, "mean": float(darks[us].mean())}
    for p, (x, y) in enumerate(POSITIONS):
        w.scope.move_xy(x, y)
        for dz in DZ:
            z = float(w.scope.move_focus(z0 + dz))
            for ch in CHANNELS:
                set_exposure(EXP[ch])
                spec = specs[ch]
                for rep in range(REPEATS):
                    w.scope.select_channel(spec, settle=True)
                    frame = w.camera.grab()
                    w.scope.channel_off(spec, wait=True)
                    dark_now = darks[EXP[ch]]
                    paired = None
                    if ch in PAIRED:
                        paired = w.camera.grab()
                        dark_now = paired.astype(np.float32)
                    f = frame.astype(np.float32) - dark_now
                    m = float(f.mean())
                    hp = f - ndimage.uniform_filter(f, 32)
                    rec = {"p": p, "x": x, "y": y, "dz": dz, "z": z, "channel": ch, "rep": rep,
                           "exposure_us": EXP[ch], "mean": m, "sat": float(np.mean(frame >= full - 32)),
                           "texture": float(hp[64:-64, 64:-64].std() / max(abs(m), 1.0))}
                    if paired is not None:
                        rec["dark_mean"] = float(paired.mean())
                    if SAVE:
                        rec["file"] = f"p{p:03d}_dz{int(dz):+05d}_ch{ch}_{rep}.tif"
                        tifffile.imwrite(str(FR / rec["file"]), frame)
                        if paired is not None:
                            rec["dark_file"] = rec["file"].replace(".tif", "_dark.tif")
                            tifffile.imwrite(str(FR / rec["dark_file"]), paired)
                    index["frames"].append(rec)
            line = "  ".join(f"{r['channel']}: {r['mean']:7.0f} tex {r['texture']:.3f} sat {100 * r['sat']:.2f}%"
                             + (f" dark {r['dark_mean']:.0f}" if "dark_mean" in r else "")
                             for r in index["frames"] if r["p"] == p and r["dz"] == dz and r["rep"] == 0)
            print(f"p{p:03d} {x:7.0f},{y:7.0f} dz {dz:+5.0f}: {line}", flush=True)
finally:
    try:
        w.scope.move_focus(z0)
        w.camera.stop()
        w.camera.set_binning(1)
    except Exception as exc:                                      # noqa: BLE001
        print("restore:", exc)
    w._all_leds_off()
    (OUTD / "index.json").write_text(json.dumps(index, indent=1))
    w.close()
    pump(1.0)
print(f"done in {time.monotonic() - started:.0f} s; focus back at {z0:.1f}", flush=True)
