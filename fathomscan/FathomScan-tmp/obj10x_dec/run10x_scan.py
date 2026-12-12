"""10x version of FathomScan-paper/experiments/run_gui_scan.py (2026-10-06): one real scan through the
real FathomScan window, isolated from the user's settings and calibration, under guard4x (focus never
above GUARD_Z_MAX, no laser, no homing, XY over the coverslip only).

10x-specific (on top of the options below):
  objective is set to 10x (FoV 1413.12 x 1035.0 um nominal), the HL04 is NOT connected (use_autofocus
  off, laser off), remembered 4x focus heights are ignored (nohint defaults to 1),
  cal=<json>      a {"fov_scale":..,"fov_scale_y_ratio":..,"rotation_deg":..} entry stored as "10x"
                  in the run's own calibration.json copy (default: the 4x values as a first guess)
  flatdir=<dir>   copy flat_reference_4x_ch*.npy (+ .json) from here into the run's data copy
  span=<um> steps=<n>   fine-focus sweep (default: the user's span, steps)
  z0=<um> xy0=<x,y>     move here (guarded) before the scan starts; z0 is where the first sweep centres

usage: run10x_scan.py <code_root> <tag> [key=value ...]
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
OPTS.setdefault("nohint", "1")
OPTS.setdefault("laser", "off")
S = Path(__file__).resolve().parent
# Spawned atlas processes (DEPTH's fits, the face-down step) begin by running the main module's file again - this
# file, under probe_wrapper's runpy: it would start the harness and the hardware a second time. Without a file
# they run nothing of it (multiprocessing.spawn.get_preparation_data). (16 Oct 2026)
_mm = sys.modules.get("__main__")
if _mm is not None and getattr(_mm, "__file__", None) and Path(_mm.__file__).resolve() == Path(__file__).resolve():
    _mm.__dict__.pop("__file__", None)
sys.path.insert(0, str(S))
sys.path.insert(0, str(CODE))
import guard4x                                                    # noqa: E402
if "xacc" in OPTS:
    # xacc=<mm/s2>: the X axis's field steps at this acceleration, passed with each move (the controller's own
    # setting left as it is) - 19 Oct 2026 empty-holder A/B
    from fathomscan import hardware as _H
    from zaber_motion import Units as _U
    _XACC = float(OPTS["xacc"])

    def _move_xy_acc(self, x_um, y_um, wait=True):
        s_ = self._require()
        self._clamp(x_um, self.info.x_limits_um, "X")
        self._clamp(y_um, self.info.y_limits_um, "Y")
        s_.x_axis.move_absolute(x_um, _U.LENGTH_MICROMETRES, wait_until_idle=False, acceleration=_XACC,
                                acceleration_unit=_U.ACCELERATION_MILLIMETRES_PER_SECOND_SQUARED)
        s_.y_axis.move_absolute(y_um, _U.LENGTH_MICROMETRES, wait_until_idle=False)
        if wait:
            s_.x_axis.wait_until_idle()
            s_.y_axis.wait_until_idle()
    _H.Scope.move_xy = _move_xy_acc
    print(f"X steps at {_XACC:.0f} mm/s2", flush=True)
import guard10x  # noqa: E402
guard10x.install()   # aflaser=1: the one click's Auto focus may use the laser (the scan stays laser off)
if "switch" in OPTS:                                # the GIL's switch interval, s (Python's default 0.005)
    sys.setswitchinterval(float(OPTS["switch"]))
    print("GIL switch interval", sys.getswitchinterval(), flush=True)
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
# the 10x calibration entry in the run's OWN copy (the real calibration.json is never written)
calp = DATA / "calibration.json"
caldoc = json.loads(calp.read_text()) if calp.exists() else {"objectives": {}, "version": 1}
if "cal" in OPTS:
    entry = json.loads(Path(OPTS["cal"]).read_text())
else:
    four = caldoc["objectives"].get("4x", {})
    entry = {k: four[k] for k in ("fov_scale", "fov_scale_y_ratio", "rotation_deg") if k in four}
entry.setdefault("measured_at", {k: "2026-10-06T00:00:00" for k in entry})
caldoc["objectives"]["4x"] = entry
calp.write_text(json.dumps(caldoc, indent=2))
if "flatdir" in OPTS:
    for f in Path(OPTS["flatdir"]).glob("flat_reference_4x_ch*"):
        shutil.copy2(f, DATA / f.name)

from PySide6.QtCore import QSettings                             # noqa: E402

src = QSettings("FathomScan", "FathomScan")
dst = QSettings(str(INI), QSettings.IniFormat)
for k in src.allKeys():
    dst.setValue(k, src.value(k))
cfg = json.loads(src.value("config/last"))
cfg["output_dir"] = str(SCANS)
cfg["auto_home"] = False
cfg["laser_af_mode"] = OPTS.get("laser", "off")
if cfg["laser_af_mode"] != "off":
    raise SystemExit("the 10x harness runs with the laser off")
cfg["use_autofocus"] = False                       # the HL04 is not even connected
cfg["objective_mag"] = 10.0
cfg["fov_x"] = 4096 * 3.45 / 10.0                  # 1413.12 um, nominal (calibration scales it)
cfg["fov_y"] = 3000 * 3.45 / 10.0                  # 1035.0 um
cfg["config_version"] = max(int(cfg.get("config_version", 1)), 16)
if "span" in OPTS:
    cfg["fine_focus_span_um"] = float(OPTS["span"])
if "steps" in OPTS:
    cfg["fine_focus_steps"] = int(OPTS["steps"])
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
if "atlasafter" in OPTS:                            # the atlas registration after the scan on/off
    cfg["atlas_after_scan"] = OPTS["atlasafter"] == "1"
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
if "inten" in OPTS:                                 # LED intensity per channel, 0-1 (focus frames use the first's)
    for ch, v in zip(cfg["channels"], OPTS["inten"].split(",")):
        if v:
            ch["intensity"] = float(v)
    print("channel intensities:", [(c.get("name"), c.get("intensity")) for c in cfg["channels"]], flush=True)
if "mode" in OPTS:
    # Saved exposures belong to the saved mode, and a restore does not rescale
    # them (gui._restore), so scale here by the divisors' ratio, as
    # MainWindow._on_image_mode does: Full detail /1, Fast /4, Sensitive /1.
    DIV = [1, 4, 1]
    old, new = int(cfg.get("image_mode", 0)), int(OPTS["mode"])
    if "exp" not in OPTS:                          # exp= values are the exposures in the new mode, as given
        for ch in cfg["channels"]:
            ch["exposure_us"] = ch["exposure_us"] * DIV[old] / DIV[new]
    cfg["image_mode"] = new
    # the divisor these exposures belong to: without it the window's restore rescales them a second time
    # (gui._apply_config, image_exp_div; 12 Oct 2026: Fast came out at 1/16 of the saved exposures)
    cfg["image_exp_div"] = DIV[new]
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
if "areas_um" in OPTS:
    # several areas (scanned in this order, each its own folder area1, area2, ...): x0,y0,x1,y1;x0,y0,x1,y1;...
    cfg["areas"] = [dict(zip(("x0_um", "y0_um", "x1_um", "y1_um"), (float(v) for v in a.split(","))),
                         name=f"area{i}") for i, a in enumerate(OPTS["areas_um"].split(";"), 1)]
if "adaptive" in OPTS:                            # 0 = no tiers: a full sweep at every field
    cfg["adaptive_focus"] = OPTS["adaptive"] == "1"
if "tol" in OPTS:                                   # trust tolerance, um
    cfg["adaptive_tol_um"] = float(OPTS["tol"])
# the window restores a lens's own channels when it selects the lens (gui._select_objective): make the 10x's ours
prof = cfg.setdefault("lens_profiles", {}).setdefault("10x", {})
prof["channels"] = json.loads(json.dumps(cfg["channels"]))
prof["image_exp_div"] = 4
prof["fov_um"] = [cfg["fov_x"], cfg["fov_y"]]
if "ffexp" in OPTS:
    prof["fine_focus_exposure_us"] = float(OPTS["ffexp"])
print("10x lens profile:", [(c["name"], c["exposure_us"], c["intensity"]) for c in prof["channels"]],
      "focus", prof.get("fine_focus_exposure_us"), "cap", cfg.get("focus_cap_by_objective", {}).get("10x"), flush=True)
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
if OPTS.get("notop") == "1":
    # the survey's speed not capped at the Y axis' own maxspeed setting (the move's own speed is asked for;
    # the device setting is not changed)
    import fathomscan.hardware as _hw
    _hw.Scope.y_max_speed_mm_s = lambda self: None
    print("survey speed: not capped at the Y maxspeed setting", flush=True)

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

if "lazystep" in OPTS or "lazyext" in OPTS:
    # verify-sweep step (hard-coded 15 um in acquisition.py) and extensions, for this run only
    import fathomscan.acquisition as _acq2
    _lazy = _acq2.fine_focus_sweep_lazy

    def _lazy10x(*a, **k):
        if "lazystep" in OPTS:
            k["step_um"] = float(OPTS["lazystep"])
        if "lazyext" in OPTS:
            k["max_extensions"] = int(OPTS["lazyext"])
        if "lazymin" in OPTS:
            k["min_contrast"] = float(OPTS["lazymin"])
        return _lazy(*a, **k)
    _acq2.fine_focus_sweep_lazy = _lazy10x
    print(f"verify sweep: step {OPTS.get('lazystep', 15)} um, extensions {OPTS.get('lazyext', 2)}", flush=True)
if "smoothbin" in OPTS:
    # empty-field test on an n x n block-averaged frame (structure at the scale nuclei have at 4x)
    import numpy as _np
    import fathomscan.finefocus as _ff
    _sm = _ff.specimen_smoothness
    _nb = int(OPTS["smoothbin"])

    def _smooth10x(frame, grid=_ff.GRID):
        a = _np.asarray(frame, dtype=_np.float32)
        h, w = (a.shape[0] // _nb) * _nb, (a.shape[1] // _nb) * _nb
        a = a[:h, :w].reshape(h // _nb, _nb, w // _nb, _nb).mean(axis=(1, 3))
        return _sm(a, grid)
    _ff.specimen_smoothness = _smooth10x
    print(f"specimen test on {_nb}x{_nb}-averaged frames", flush=True)
if "smooth" in OPTS:
    # the weak-peak clamp forced to a value (A/B of 2026-10-07: 6 = as before the >5x change, 0 = off)
    import fathomscan.acquisition as _acq3
    _fp3 = _acq3.ScanConfig.focus_profile
    _acq3.ScanConfig.focus_profile = lambda self: dict(_fp3(self), smooth_um=float(OPTS["smooth"]))
    print(f"weak-peak clamp forced to {float(OPTS['smooth']):g} um", flush=True)
if OPTS.get("profile") == "1":
    # cProfile the after-scan seam measurement (every thread's share is summed by the sampler below)
    import cProfile
    import pstats
    import fathomscan.seamwarp as _sw
    import fathomscan.stitch as _stitch
    _mpw = _sw.measure_plan_warps

    def _profiled(*a, **k):
        import fathomscan.accel as _acc
        pm = _acc.parallel_map
        _acc.parallel_map = lambda fn, items: [fn(x) for x in items]   # serial, so cProfile sees it all
        pr = cProfile.Profile()
        t0 = time.perf_counter()
        pr.enable()
        try:
            return _mpw(*a, **k)
        finally:
            pr.disable()
            _acc.parallel_map = pm
            print(f"measure_plan_warps: {time.perf_counter() - t0:.2f} s wall", flush=True)
            pstats.Stats(pr).sort_stats("cumulative").dump_stats(str(RUN / "seamwarp.prof"))
    _sw.measure_plan_warps = _profiled
    if hasattr(_stitch, "measure_plan_warps"):
        _stitch.measure_plan_warps = _profiled
if OPTS.get("gaincheck") == "1":
    # 10x speed question (8 Oct 2026): would the leveling gains differ if solved BEFORE the final polish (so the
    # rewrite could start while the preview re-registers)? Solve them first, keep a copy, undo, then let the
    # normal order run; the gains it solves after the polish are compared in gaincheck.json.
    import json as _json
    import fathomscan.mosaic as _mos
    _pol, _lv = _mos.Mosaic.polish, _mos.Mosaic.level_gains
    _gc = {}

    def _pol_checked(self):
        self.flush(force=True)
        t0 = time.perf_counter()
        _lv(self)
        _gc["pre"] = {f"{k[0]}|{k[1]}": v for k, v in self._solved_gains.items()}
        _gc["pre_s"] = time.perf_counter() - t0
        self._solved_gains.clear()
        for e in self._placed:
            e.pop("gain", None)
        t0 = time.perf_counter()
        out = _pol(self)
        _gc["polish_s"] = time.perf_counter() - t0
        return out

    def _lv_checked(self, channels=None):
        out = _lv(self, channels)
        if "pre" in _gc:
            _gc["post"] = {f"{k[0]}|{k[1]}": v for k, v in self._solved_gains.items()}
            (RUN / "gaincheck.json").write_text(_json.dumps(_gc, indent=0))
        return out
    _mos.Mosaic.polish, _mos.Mosaic.level_gains = _pol_checked, _lv_checked
if OPTS.get("proflevel") == "1":
    # cProfile every Mosaic.level_gains call of the run -> level_<n>.prof
    import cProfile
    import fathomscan.mosaic as _mos2
    _lv2 = _mos2.Mosaic.level_gains
    _nlv = [0]

    def _lv_prof(self, channels=None):
        pr = cProfile.Profile()
        t0 = time.perf_counter()
        pr.enable()
        try:
            return _lv2(self, channels)
        finally:
            pr.disable()
            _nlv[0] += 1
            print(f"level_gains #{_nlv[0]}: {time.perf_counter() - t0:.2f} s", flush=True)
            pr.dump_stats(str(RUN / f"level_{_nlv[0]}.prof"))
    _mos2.Mosaic.level_gains = _lv_prof
if "knots" in OPTS:
    import fathomscan.gui as _g
    _g.SeamScout.KNOT_WORKERS = int(OPTS["knots"])
    print("seam scout knot workers:", _g.SeamScout.KNOT_WORKERS, flush=True)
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


try:                                   # the atlas's processes, as gui.main() sets them (16 Oct 2026)
    import os as _os
    from fathomscan import atlas as _atlas
    _atlas.DEPTH_WORKERS = 0
    _atlas.FIT_PROCESSES = 0
    if hasattr(_atlas, "FACE_PROCESSES"):
        _atlas.FACE_PROCESSES = max(1, min(6, (_os.cpu_count() or 2) // 2))
    print(f"atlas processes: DEPTH automatic, faces {getattr(_atlas, 'FACE_PROCESSES', 'n/a')}", flush=True)
except ImportError:
    pass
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

if "af_at" in OPTS:
    raise SystemExit("af_at uses the laser - not under the 10x guard")
lim = w.scope.info.focus_limits_um
print(f"focus window in force: {lim[0]:.0f}-{lim[1]:.0f} um (guard {guard4x.Z_MAX:.0f}); objective box "
      f"{w.obj_mag.value():g}x, tag {w._objective_tag()}, fov {w._fov_um()}", flush=True)
assert lim[1] <= guard4x.Z_MAX + 1e-6, "the guard did not narrow the focus travel"
assert abs(w.obj_mag.value() - 10.0) < 1e-6, "objective box is not 10x"
if "xy0" in OPTS:
    gx, gy = (float(v) for v in OPTS["xy0"].split(","))
    w.scope.move_xy(gx, gy)
if "z0" in OPTS:
    w.scope.move_focus(float(OPTS["z0"]))
if OPTS.get("focused") == "1" and hasattr(w, "_mark_focused"):
    # focused=1: z0 is the specimen's focus, found by hand (22 Oct 2026: by sweeps) - the one click then skips its
    # laser Auto focus first (gui._autofocus_then_find), which the guard refuses
    w._mark_focused()
    print("focused this session: marked", flush=True)
print("start position:", tuple(round(v, 2) for v in w.scope.position_um()), flush=True)
if False:                             # (af_at, laser path - kept for reference, never run here)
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

if "find" in OPTS:
    # find=<x0,y0,x1,y1;...>: search these (the slide holder) with the window's Find the tissue, accept its
    # proposal, then scan it (findonly=1: stop after the proposal). every=1|2, margin=<um>.
    from fathomscan.regions import Region as _Region
    w.holder = [_Region(f"slide{i}", *(float(v) for v in b.split(",")))
                for i, b in enumerate(OPTS["find"].split(";"), 1)]
    w.cmb_search.setCurrentIndex(w.cmb_search.findData("holder"))
    w._refresh_holder()
    if "slots" in OPTS:                        # slots=2,4: only those slot buttons on
        on = {int(v) - 1 for v in OPTS["slots"].split(",")}
        for i, b in enumerate(w.slot_buttons):
            b.setChecked(i in on)
    if OPTS.get("shot"):                      # a picture of the Find the tissue controls
        pump(0.5)
        w.btn_find_tissue.parentWidget().grab().save(OPTS["shot"])
    w.cmb_survey_every.setCurrentIndex(w.cmb_survey_every.findData(int(OPTS.get("every", 2))))
    if "margin" in OPTS:
        w.spin_survey_margin.setValue(float(OPTS["margin"]))
    w.SAVE_SURVEY_FRAMES = OPTS.get("frames", "1") == "1"   # every frame and its timing, for a look later
    if "speed" in OPTS:                      # the survey without stopping (every=0): glide speed, mm/s
        w.SURVEY_SPEED_MM_S = float(OPTS["speed"])
    FOUND = {}
    if OPTS.get("gapsdbg") == "1":
        # gapsdbg=1 (23 Oct 2026): every gap the gliding survey leaves, with the frames placed around it
        _sg = w._stream_gaps

        def _gaps_dbg(survey, strips, fov_y, _sg=_sg):
            out = _sg(survey, strips, fov_y)
            for area, x, y in out:
                k = next(i for i, s_ in enumerate(strips) if s_[0] == area and abs(s_[1] - x) < 1.0)
                st = strips[k]
                ys = sorted(c.y_um for c in survey.cells if c.row == -1 and c.area == area and abs(c.x_um - x) < 1.0)
                near_ = [round(v) for v in ys if abs(v - y) < 3 * fov_y]
                print(f"GAP slide {area + 1} strip {k} (of the slide: {sum(1 for s_ in strips[:k] if s_[0] == area)}) "
                      f"x {x:.0f} y {y:.0f}; strip {st[2]:.0f} -> {st[3]:.0f}; frames near: {near_}; "
                      f"{len(ys)} frames on the strip", flush=True)
            return out
        w._stream_gaps = _gaps_dbg

    def _accept(survey, boxes, result, saved):
        FOUND.update(survey=survey, boxes=boxes, result=result, saved=saved)
        w._tighten_holder_choice = OPTS.get("tighten") == "1"
        if w._tighten_holder_choice:
            FOUND["tighter"] = w._tightened_holder(survey)
        return True
    w._confirm_tissue_plan = _accept
    if OPTS.get("oneclick") == "1":
        # the window's own path: no proposal shown, the scan started by the window. Its result handler is only
        # watched (for the numbers printed below), not replaced.
        w.chk_find_then_scan.setChecked(True)
        w.chk_atlas_after.setChecked(True)
        _done = w._find_tissue_done

        def _watch(error, result, _d=_done):
            if not error and result and not result.get("aborted"):
                FOUND.update(survey=result["survey"], boxes=result["boxes"], result=result, saved=None)
            return _d(error, result)
        w._find_tissue_done = _watch
        print("one click on:", w.btn_find_tissue.text(), flush=True)
    t_find = time.monotonic()
    idle = None
    z_before = w.scope.position_um()[2]
    w._find_tissue()
    pump(0.5)
    while (any(t.isRunning() for t in w._tasks) or "result" not in FOUND) and time.monotonic() - t_find < 900:
        pump(0.2)
        if not any(t.isRunning() for t in w._tasks) and "result" not in FOUND:
            # the worker is done; the window hands over its result on its own loop - give it time
            idle = idle if "idle" in dir() and idle else time.monotonic()
            if time.monotonic() - idle > 15:
                break
        else:
            idle = None
    t_found = time.monotonic() - t_find
    if "result" not in FOUND:
        print(f"find the tissue gave no proposal after {t_found:.1f} s", flush=True)
        w.close()
        sys.exit(4)
    import threading as _thr_h
    if OPTS.get("savewait", "1") == "1":   # savewait=0: start at once, as a user pressing Start would
        for _t in [t for t in _thr_h.enumerate() if t.name == "survey-save"]:
            _t.join(60)                       # the saved survey is written in the background
    sv, res = FOUND["survey"], FOUND["result"]
    if res.get("moving"):
        print("moving:", {k: (v if not isinstance(v, list) else [round(x, 3) for x in v]) for k, v in res["moving"].items()},
              flush=True)
    print(f"find the tissue: {sv.n_visited} of {len(sv.cells)} fields looked at ({sv.n_planned} first) in "
          f"{res['seconds']:.1f} s ({res['seconds'] / max(1, sv.n_visited):.3f} s each); button to proposal "
          f"{t_found:.1f} s; threshold {sv.threshold}, contrast {sv.contrast:.2f}; z {z_before:.1f} -> "
          f"{w.scope.position_um()[2]:.1f}; saved {FOUND['saved']}", flush=True)
    for b in FOUND["boxes"]:
        print(f"  {b.name}: slide {b.area + 1}  {b.x0_um:.0f},{b.y0_um:.0f} - {b.x1_um:.0f},{b.y1_um:.0f}  "
              f"{(b.x1_um - b.x0_um) / 1e3:.1f} x {(b.y1_um - b.y0_um) / 1e3:.1f} mm  {b.area_mm2:.0f} mm2  "
              f"tissue {b.tissue_mm2:.0f} mm2 in {b.pieces} pieces  edge {b.at_edge}  "
              f"specks {len(sv.specks.get(b.area, []))}", flush=True)
    if FOUND.get("tighter"):
        print("tightened holder:", ";".join(f"{r.x0_um:.0f},{r.y0_um:.0f},{r.x1_um:.0f},{r.y1_um:.0f}"
                                            for r in FOUND["tighter"]), flush=True)
    if OPTS.get("ovw") == "1":
        # ovw=1: each searched area's overview with the proposed boxes, as the proposal dialog draws it
        from fathomscan import findtissue as _ft
        from PIL import Image as _Im
        for _a in range(len(sv.search)):
            _Im.fromarray(_ft.overview_rgb(sv, _a, FOUND["boxes"])).save(str(RUN / f"overview_area{_a + 1}.png"))
        print("overviews saved", flush=True)
    (RUN / "find_boxes.json").write_text(json.dumps([dict(name=b.name, slide=b.area + 1, x0_um=b.x0_um,
                                                          y0_um=b.y0_um, x1_um=b.x1_um, y1_um=b.y1_um)
                                                     for b in FOUND["boxes"]], indent=1))
    print("areas now:", [(r.name, round(r.x0_um), round(r.y0_um), round(r.x1_um), round(r.y1_um))
                         for r in w.regions], flush=True)
    if OPTS.get("findonly") == "1":
        if TIMELINE:
            (RUN / "timeline_find.json").write_text(json.dumps(TIMELINE))
            print(f"timeline: {len(TIMELINE)} calls", flush=True)
        (RUN / "guard_log.txt").write_text("\n".join(guard4x.LOG))
        w.close()
        pump(2.0)
        sys.exit(0)
    if TIMELINE:
        (RUN / "timeline_find.json").write_text(json.dumps(TIMELINE))
        TIMELINE.clear()

if OPTS.get("atlas") == "1":           # atlas=1: 'Then register the brain sections to an atlas'
    w.chk_atlas_after.setChecked(True)
T_BUTTON = t_find if "find" in OPTS else None
started = time.monotonic()
if OPTS.get("oneclick") == "1":
    while w.scan is None and time.monotonic() - started < 30:   # started by the window itself
        pump(0.05)
    print(f"one click: the window started the scan {time.monotonic() - t_find:.1f} s after the click", flush=True)
else:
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
        if OPTS.get("stacks") == "1":
            # stacks=1 (22 Oct 2026, the silent abort after the scan): every thread's Python stack and the child
            # processes, 5 times a second, each record written whole and flushed - the last one before an abort
            # that no handler sees (0xC0000409) shows what was running
            import threading as _thr_s
            import traceback as _tb_s
            import multiprocessing as _mp_s
            _spath = RUN / "stacks.txt"

            def _stack_sampler():
                k = 0
                while True:
                    k += 1
                    try:
                        names = {t.ident: t.name for t in _thr_s.enumerate()}
                        kids = [(c.pid, c.exitcode) for c in _mp_s.active_children()]
                        buf = [f"=== sample {k} at {time.monotonic() - started:.2f} s; children {kids}"]
                        for tid, fr in sys._current_frames().items():
                            if tid == _thr_s.get_ident():
                                continue
                            buf.append(f"--- {names.get(tid, tid)}")
                            buf.extend(ln.rstrip() for ln in _tb_s.format_stack(fr)[-8:])
                        with open(_spath, "a", encoding="utf-8") as fh_:
                            fh_.write(chr(10).join(buf) + chr(10))
                            fh_.flush()
                            os.fsync(fh_.fileno())
                    except Exception as exc_:                                  # noqa: BLE001
                        print("stack sampler:", exc_, flush=True)
                    time.sleep(0.2)
            _thr_s.Thread(target=_stack_sampler, name="stack-sampler", daemon=True).start()
            print("stack sampler on ->", _spath, flush=True)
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
try:
    print("end position:", tuple(round(v, 2) for v in w.scope.position_um()), flush=True)
except Exception as exc:                                           # noqa: BLE001
    print("end position unreadable:", exc)
if OPTS.get("memrep") == "1":
    import memreport
    print(memreport.report(w, "when the files are written"), flush=True)
if OPTS.get("atlas") == "1":
    # the atlas window opens once the files are written; wait for its placement and the 3D rebuild
    aw, t_open, t_placed, t_built = None, None, None, None
    if OPTS.get("atlasprof") == "1":
        import cProfile as _cp
        _prof = _cp.Profile()
        _prof.enable()
    while time.monotonic() - done < 600:
        pump(0.1)
        if aw is None:
            aw = next((x for x in w._image_windows if type(x).__name__ == "AtlasWindow"), None)
            if aw is not None:
                t_open = time.monotonic()
        if aw is not None and t_placed is None and any(it.section.placement is not None
                                                      and it.section.placement.source == "DEPTH"
                                                      for it in aw.items()):
            t_placed = time.monotonic()
        if aw is not None and aw._explorers and getattr(aw._explorers[-1], "volume", None) is not None:
            t_built = time.monotonic()
            break
    if OPTS.get("memrep") == "1":
        print(memreport.report(w, "when the brain is built"), flush=True)
    if OPTS.get("atlasprof") == "1":
        import io as _io
        import pstats as _ps
        _prof.disable()
        _s = _io.StringIO()
        _ps.Stats(_prof, stream=_s).sort_stats("tottime").print_stats(30)
        (RUN / "atlas_gui_profile.txt").write_text(_s.getvalue())
        print("GUI-thread profile ->", RUN / "atlas_gui_profile.txt", flush=True)
    ref = T_BUTTON if T_BUTTON is not None else started
    fmt = lambda t: "-" if t is None else f"{t - ref:.1f}"          # noqa: E731
    print(f"atlas: window open {fmt(t_open)} s, placed {fmt(t_placed)} s, 3D built {fmt(t_built)} s "
          f"(from {'the Find the tissue button' if T_BUTTON is not None else 'Start'}); files written "
          f"{done - ref:.1f} s", flush=True)
    if aw is not None:
        n_dep = sum(1 for it in aw.items() if it.section.placement is not None)
        print(f"atlas: {len(aw.entries)} slides, {len(aw.items())} sections, {n_dep} placed", flush=True)
        try:
            aw.grab().save(str(RUN / "atlas_window.png"))
            if aw._explorers:
                aw._explorers[-1].grab().save(str(RUN / "explorer_3d.png"))
        except Exception as exc:                                    # noqa: BLE001
            print("atlas screenshots failed:", exc)
(RUN / "guard_log.txt").write_text("\n".join(guard4x.LOG))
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
                  r"seam scout|written DURING|WARNING|ERROR|Traceback|find the tissue|atlas")
print("\n--- log ---")
for line in log:
    if keep.search(line):
        print(line[:260])
json.dump({"said": said}, open(RUN / "dialogs.json", "w"), indent=1)
