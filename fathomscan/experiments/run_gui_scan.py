"""Run one real scan through the real FathomScan window, isolated from the
user's own settings and calibration, and report where the time went.

usage: run_gui_scan.py <code_root> <tag> [key=value ...]
  laser=seed|every|off     laser AF mode for this run (default seed)
  ffexp=<us>               fine-focus exposure (default: the user's setting)
  exp=<us,us,us>           channel exposures (default: the user's)
  settle=<ms>              XY settle
  stitch=0|1               write stitched images (default: the user's)
  area=full|<n>            full saved area, or only its first n rows of fields
  order=rows|columns       field order (default: the user's)
  tiles=0|1                also save the tile images (default: the user's)
  data=<tag>               copy data from gui_runs/<tag>/data, not Documents
  fine=0|1                 refine focus on the image (0 = laser only with laser=every)
  overlap=<pct>            minimum overlap
  area_um=<x0,y0,x1,y1>    scan exactly this area (its edges, in stage um)
  afoffset=<um>            focus offset from the laser lock to the specimen
  af_at=<x,y>              press Auto focus at this stage position before scanning
  nohint=1                 forget the remembered focus heights (a far start the
                           laser must rescue, not the history)
  lockoff=<um>             the tissue-minus-lock distance 'recent runs' measured
                           (as the window would hand the scan from its records)
  timeline=1               record every camera/lamp/stage call with timestamps (timeline.json)
  mode=0|1|2               image mode: Full detail, Fast, Sensitive (exposures
                           rescaled as the window's own mode switch does)

Everything the window persists goes to gui_runs/<tag>/ ($FATHOMSCAN_RUNS/<tag>/ if set): settings.ini (a copy
of the registry settings), data/ (a copy of Documents/FathomScan - flats,
darks, calibration - so nothing the run learns reaches the real ones), and
scans/ for the images. The user's registry settings are only READ.
"""
import json
import os
import re
import shutil
import sys
import time
from pathlib import Path

CODE = Path(sys.argv[1]).resolve()
TAG = sys.argv[2]
OPTS = dict(a.split("=", 1) for a in sys.argv[3:])
S = Path(__file__).resolve().parent
# FATHOMSCAN_RUNS puts the runs somewhere durable (default: gui_runs/ next to this script)
ROOT = Path(os.environ.get("FATHOMSCAN_RUNS") or S / "gui_runs")
RUN = ROOT / TAG
if RUN.exists():
    shutil.rmtree(RUN)
DATA, SCANS, INI = RUN / "data", RUN / "scans", RUN / "settings.ini"
DATA.mkdir(parents=True)
SCANS.mkdir()
REAL = Path.home() / "Documents" / "FathomScan"
if "data" in OPTS:                                 # another run's data copy
    REAL = ROOT / OPTS["data"] / "data"
for f in REAL.iterdir():
    if f.is_file() and f.name != "fathomscan.log":
        shutil.copy2(f, DATA / f.name)

from PySide6.QtCore import QSettings                             # noqa: E402

src = QSettings("FathomScan", "FathomScan")
dst = QSettings(str(INI), QSettings.IniFormat)
for k in src.allKeys():
    dst.setValue(k, src.value(k))
cfg = json.loads(src.value("config/last"))
cfg["output_dir"] = str(SCANS)
cfg["auto_home"] = False
cfg["laser_af_mode"] = OPTS.get("laser", "seed")
if "ffexp" in OPTS:
    cfg["fine_focus_exposure_us"] = float(OPTS["ffexp"])
if "settle" in OPTS:
    cfg["settle_ms"] = int(OPTS["settle"])
if "stitch" in OPTS:
    cfg["save_stitched"] = OPTS["stitch"] == "1"
if "order" in OPTS:
    cfg["field_order"] = OPTS["order"]              # rows | columns
if "tiles" in OPTS:
    cfg["save_tiles"] = OPTS["tiles"] == "1"
if "fine" in OPTS:                                  # image focus on/off
    cfg["fine_focus"] = OPTS["fine"] == "1"
if "overlap" in OPTS:                               # minimum overlap, percent
    cfg["overlap_pct"] = float(OPTS["overlap"])
    # A config older than 16 takes the new 5 % default instead of its saved
    # overlap (gui.CONFIG_VERSION 16); mark this one current so it is kept.
    cfg["config_version"] = max(int(cfg.get("config_version", 1)), 16)
if "afoffset" in OPTS:                              # laser lock -> specimen offset, um
    cfg["autofocus_offset_um"] = float(OPTS["afoffset"])
if "exp" in OPTS:
    for ch, e in zip(cfg["channels"], OPTS["exp"].split(",")):
        ch["exposure_us"] = float(e)
if "mode" in OPTS:
    # Saved exposures belong to the saved mode, and a restore does not rescale
    # them (gui._restore), so scale here by the divisors' ratio, as
    # MainWindow._on_image_mode does: Full detail /1, Fast /4, Sensitive /1.
    DIV = [1, 4, 1]
    old, new = int(cfg.get("image_mode", 0)), int(OPTS["mode"])
    for ch in cfg["channels"]:
        ch["exposure_us"] = ch["exposure_us"] * DIV[old] / DIV[new]
    cfg["image_mode"] = new
area = OPTS.get("area", "full")
if area != "full" and cfg.get("areas"):
    # the first n rows of fields of the saved area (rows run along Y)
    a = cfg["areas"][0]
    step_y = 2324.6
    n = int(area)
    y_lo = min(a["y0_um"], a["y1_um"])
    a["y0_um"], a["y1_um"] = y_lo, y_lo + (n - 1) * step_y + 1.0
if "area_um" in OPTS and cfg.get("areas"):
    # an explicit scan area: x0,y0,x1,y1 (its edges, not the corner fields' centres)
    a = cfg["areas"][0]
    a["x0_um"], a["y0_um"], a["x1_um"], a["y1_um"] = (float(v) for v in OPTS["area_um"].split(","))
if "adaptive" in OPTS:                              # 0 = no tiers: a full sweep at every field
    cfg["adaptive_focus"] = OPTS["adaptive"] == "1"
if "tol" in OPTS:                                   # trust tolerance, um
    cfg["adaptive_tol_um"] = float(OPTS["tol"])
dst.setValue("config/last", json.dumps(cfg))
dst.sync()
os.environ["FATHOMSCAN_SETTINGS_FILE"] = str(INI)
os.environ["FATHOMSCAN_DATA_DIR"] = str(DATA)
sys.path.insert(0, str(CODE))

from PySide6.QtWidgets import QApplication, QMessageBox          # noqa: E402

said = []


def _box(kind, answer):
    def f(*args, **kwargs):
        text = " | ".join(str(a) for a in args[1:3])
        said.append((time.strftime("%H:%M:%S"), kind, text[:300]))
        print(f"[{kind}] {text[:300]}", flush=True)
        return answer
    return staticmethod(f)


QMessageBox.question = _box("question", QMessageBox.Yes)
QMessageBox.information = _box("information", QMessageBox.Ok)
QMessageBox.warning = _box("warning", QMessageBox.Ok)
QMessageBox.critical = _box("critical", QMessageBox.Ok)

app = QApplication([])
import fathomscan                                                  # noqa: E402
from fathomscan.gui import MainWindow, StitchWorker               # noqa: E402

if "audit" in OPTS or OPTS.get("notrust") == "1":
    # The audit interval is a ScanConfig default the window never sets, passed
    # straight to AdaptiveFocus; wrap the constructor rather than edit the code.
    #   audit=<n>   trusted fields between audits (verify_every; default 4)
    #   notrust=1   trust is never earned: a verify sweep at every field
    import fathomscan.acquisition as _acq
    _AF = _acq.AdaptiveFocus

    def _adaptive(*a, **k):
        if "audit" in OPTS:
            k["verify_every"] = int(OPTS["audit"])
        af = _AF(*a, **k)
        if OPTS.get("notrust") == "1":
            af.trust_after = 10 ** 9
        print(f"focus model: verify_every {af.verify_every}, trust_after {af.trust_after}, "
              f"tol {af.tol_um} um", flush=True)
        return af
    _acq.AdaptiveFocus = _adaptive

print("code:", Path(fathomscan.__file__).parent, flush=True)
if OPTS.get("nohint") == "1":
    MainWindow._recent_verified_focus = lambda self, at=None: None
    print("remembered focus heights ignored (nohint=1)", flush=True)
if "lockoff" in OPTS:
    MainWindow._recent_scan_lock_offset = lambda self, at=None: float(OPTS["lockoff"])
    print(f"lock-to-tissue distance from 'recent runs': {float(OPTS['lockoff']):+.1f} um", flush=True)


def pump(seconds):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        app.processEvents()
        time.sleep(0.02)


w = MainWindow()
w.show()
try:                                   # as gui.main() does, where it exists
    import threading as _th
    from fathomscan.detail import warm_compiled
    _th.Thread(target=warm_compiled, daemon=True).start()
except ImportError:
    pass
t0 = time.monotonic()
# NOT "w.scope is not None": the window creates the Scope object before its
# connection (a worker) finishes - the first run started 1.6 s too early and
# every stage call failed "not connected". Start enabled is the window's own
# judgement that stage AND camera are ready.
while not (w.scope is not None and w.camera is not None
           and w.btn_start.isEnabled()) and time.monotonic() - t0 < 120:
    pump(0.2)
if not (w.scope is not None and w.camera is not None and w.btn_start.isEnabled()):
    print("hardware did not connect", flush=True)
    w.close()
    sys.exit(2)
pump(3.0)
print(f"connected in {time.monotonic() - t0:.1f} s; laser mode {w._laser_mode()}, "
      f"fine-focus exposure {w.fine_exp.value():.0f} us, out {w.out_dir.text()}, "
      f"areas {[r.name for r in w.regions]}, stitched {w.chk_save_stitched.isChecked()}",
      flush=True)
assert Path(w.out_dir.text()).resolve() == SCANS.resolve(), "output dir not isolated"

if "af_at" in OPTS:                   # press Auto focus at x,y first, as a user would
    ax_, ay_ = (float(v) for v in OPTS["af_at"].split(","))
    w.scope.move_xy(ax_, ay_)
    t_af = time.monotonic()
    w._auto_focus_now()
    pump(0.5)
    while (w._tasks or not w.btn_start.isEnabled()) and time.monotonic() - t_af < 240:
        pump(0.2)
    print(f"auto focus at {ax_:.0f},{ay_:.0f}: {time.monotonic() - t_af:.1f} s, z now "
          f"{w.scope.position_um()[2]:.1f}", flush=True)
    pump(1.0)

TIMELINE = []
if OPTS.get("timeline") == "1":
    # timeline=1: timestamp every camera grab, lamp switch and stage/focus move of
    # the scan (perf_counter, thread name), written to <run>/timeline.json - where
    # each field's time actually goes, call by call.
    import threading as _thr

    def _wrap(obj, name):
        fn = getattr(obj, name, None)
        if fn is None:
            return

        def inner(*a, **k):
            t0 = time.perf_counter()
            try:
                return fn(*a, **k)
            finally:
                TIMELINE.append((name, t0, time.perf_counter(), _thr.current_thread().name,
                                 repr(a[0])[:24] if a else ""))
        # Keep the wrapped call's signature visible (inspect follows __wrapped__): the
        # scan asks whether grab takes after_exposure and move_focus takes wait, and
        # a bare wrapper made it fall back to slower paths.
        import functools as _ft
        setattr(obj, name, _ft.wraps(fn)(inner))

    for _n in ("grab", "configure", "set_binning", "set_exposure"):
        _wrap(w.camera, _n)
    for _n in ("select_channel", "channel_off", "move_focus", "move_xy", "position_um",
               "autofocus_once", "focus_um"):
        _wrap(w.scope, _n)
    print("timeline: recording camera and stage calls", flush=True)

started = time.monotonic()
w._start_scan()
if w.scan is None:
    print("the scan did not start", flush=True)
    w.close()
    sys.exit(3)
scan_end = None
quiet_since = None
while time.monotonic() - started < 45 * 60:
    pump(0.25)
    if w.scan is None and scan_end is None:
        scan_end = time.monotonic()
        print(f"scan finished after {scan_end - started:.1f} s", flush=True)
    if scan_end is not None:
        busy = any(isinstance(t, StitchWorker) and t.isRunning()
                   for t in getattr(w, "_tasks", [])) or \
            (getattr(w, "_stitcher", None) is not None)
        if busy:
            quiet_since = None
        elif quiet_since is None:
            quiet_since = time.monotonic()
        elif time.monotonic() - quiet_since > 3.0:
            break
done = (quiet_since or time.monotonic())
print(f"stitch idle after {done - started:.1f} s from Start "
      f"({done - (scan_end or done):.1f} s after the scan)", flush=True)
chip = getattr(w, "chip_scan", None)
if chip is not None:
    print("scan chip:", chip.text().strip(), flush=True)
pump(1.0)
w.close()
pump(2.0)

if TIMELINE:
    (RUN / "timeline.json").write_text(json.dumps(TIMELINE))
    print(f"timeline: {len(TIMELINE)} calls -> {RUN / 'timeline.json'}", flush=True)
log = (DATA / "fathomscan.log").read_text(encoding="utf-8", errors="replace").splitlines()
keep = re.compile(r"scan started|seconds per field|adaptive focus:|scan finished|"
                  r"stitching |stitched \d|Stitched images|total |streamed stitch|"
                  r"level:|seam warp|timing learned|final polish|flat refined|"
                  r"seam scout|written DURING|WARNING|ERROR|Traceback")
print("\n--- log ---")
for line in log:
    if keep.search(line):
        print(line[:260])
json.dump({"said": said}, open(RUN / "dialogs.json", "w"), indent=1)
