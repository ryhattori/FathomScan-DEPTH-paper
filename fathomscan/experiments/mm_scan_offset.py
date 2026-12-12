"""The benchmark scan in Micro-Manager with the HL04 set up as a reflection autofocus.

    mmenv\\Scripts\\python mm_scan_offset.py <positions.json> <out_dir> [start_um=23780] [offset_um=377.3] [laser_off=1] [exp=5,10,20]

Micro-Manager 2.0.3 (nightly 2026-09-28; MMCore 12.5.0) with Zaber's device
adapters (Zaber Motion Library for Micro-Manager 7.14.0) and the SpinnakerC
camera adapter, headless; acquisition by AcqEngJ through Pycro-Manager.
The HL04 is referenced on the reflection it locks onto
(set_laser_surface_reference.py), so the tissue lies at a fixed offset from
the lock. What a Micro-Manager user sets up for that is: a position list
whose Z is a height below the reflection (so each autofocus approaches the
lock from below), autofocus at every position, and a channel Z-offset that
takes focus from the lock to the tissue. That sequence is what the hook
below does at each position - move Z to start_um, full focus, then
lock + offset_um - before the first channel. Positions are visited in snake
order (Micro-Manager's grid creator's), channels, exposures and binning as
in the FathomScan run. By default the laser stays on throughout, as the
stock software leaves it: the Zaber autofocus adapter has no laser property
and its full focus fails with the laser off.

laser_off=1 is the improved condition: the hook also switches the HL04 laser
on before each autofocus and off before the exposures, through Zaber Motion
Library's WdiAutofocusProvider (enable_laser / disable_laser, which Zaber
documents for this) over the sensor's own network link, through
laser_switch_server.py (Micro-Manager's Python has no Zaber Motion Library) - Micro-Manager's
adapter reaches the sensor only through the focus axis, so the two do not
collide. As FathomScan does, focusing starts no sooner than 0.3 s after the
laser comes on; here that wait overlaps the move to the approach height. The
switching and the wait are inside the timed scan.
"""
import json
import sys
import threading
import time
from pathlib import Path

from pycromanager import Acquisition, Core, start_headless, stop_headless

MM = r"C:\Users\USER\Micro-Manager-extract\app"
CFG = r"C:\Users\USER\Downloads\benchmark-tools\nucleus_mm.cfg"
POS = json.loads(Path(sys.argv[1]).read_text())
OUT = Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)
OPTS = dict(a.split("=", 1) for a in sys.argv[3:])
START = float(OPTS.get("start_um", 23780.0))
OFFSET = float(OPTS.get("offset_um", 377.3))
LASER_OFF = OPTS.get("laser_off", "0") == "1"
LASER_WARMUP_S = 0.3
CHANNELS = [("385", 1, 5.0), ("473", 2, 10.0), ("568", 3, 20.0)]
if "exp" in OPTS:          # exp=4,10,20: exposures, ms, in channel order (3 Oct: as FathomScan and Launcher)
    CHANNELS = [(n, lamp, float(e)) for (n, lamp, _), e in zip(CHANNELS, OPTS["exp"].split(","))]

# snake by rows, as Micro-Manager's grid creator lays positions out
rows = sorted({p["row"] for p in POS})
order = []
for r in rows:
    line = sorted((p for p in POS if p["row"] == r), key=lambda p: p["col"])
    order += line if r % 2 == 0 else line[::-1]

_laser_link = None


def laser(state: str) -> None:
    """Ask laser_switch_server.py (running in an env with Zaber Motion Library) to switch the laser."""
    _laser_link.write(state + "\n")
    _laser_link.flush()
    reply = _laser_link.readline().strip()
    if not reply.startswith("ok"):
        raise RuntimeError(f"laser {state}: {reply!r}")


if LASER_OFF:
    import socket
    _sock = socket.create_connection(("127.0.0.1", int(OPTS.get("laser_port", 50817))))
    _sock.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
    _laser_link = _sock.makefile("rw", newline="\n")
    laser("off")                              # each position's hook switches it on for its autofocus

start_headless(MM, config_file=CFG, python_backend=False, core_log_path=str(OUT / "mmlog"))
core = Core()
core.set_property("Cam", "Binning", "2")
for name, lamp, _ in CHANNELS:
    for lmp in (1, 2, 3):
        core.define_config("Channel", name, "LED", f"Lamp {lmp} intensity", "100" if lmp == lamp else "0")
    core.define_config("Channel", name, "Turret", "State", "0")
core.set_shutter_device("LED")
core.set_auto_shutter(True)
print("AF band", core.get_property("AF", "Limit Min [mm]"), "-", core.get_property("AF", "Limit Max [mm]"),
      f"; start {START} um, offset {OFFSET:+.1f} um; laser",
      "off during exposures" if LASER_OFF else "on throughout", flush=True)

af_log = []
_local = threading.local()


def _core():
    # One bridge per thread, reused: a new Core() on every position deadlocked
    # the bridge after 68 positions (2026-09-30), with no call reaching the core.
    if getattr(_local, "core", None) is None:
        _local.core = Core()
    return _local.core


def hook(event):
    if event["axes"].get("channel") == CHANNELS[0][0]:
        c = _core()
        t = time.perf_counter()
        lt = {}                                   # laser timings
        if LASER_OFF:
            laser("on")
            lt["laser_on_s"] = time.perf_counter() - t
        c.set_position(START)                     # the position list's Z
        c.wait_for_device(c.get_focus_device())
        if LASER_OFF:
            rest = LASER_WARMUP_S - (time.perf_counter() - t)
            lt["laser_wait_s"] = max(rest, 0.0)
            if rest > 0:
                time.sleep(rest)
        t_af = time.perf_counter()
        try:
            c.full_focus()
            ok, err = True, ""
        except Exception as e:  # noqa: BLE001
            ok, err = False, str(e).split("\n")[0][:120]
        af_s = time.perf_counter() - t_af
        z_lock = c.get_position()
        c.set_position(z_lock + OFFSET)           # the channel Z-offset
        c.wait_for_device(c.get_focus_device())
        if LASER_OFF:
            t_off = time.perf_counter()
            laser("off")                          # dark before the first exposure
            lt["laser_off_s"] = time.perf_counter() - t_off
        af_log.append({"position": event["axes"]["position"], "seconds": af_s,
                       "focus_total_s": time.perf_counter() - t, "ok": ok, "error": err,
                       "z_lock": z_lock, "z": c.get_position(), "t": time.time(), **lt})
    return event


events = []
for i, p in enumerate(order):
    for name, _, exp in CHANNELS:
        events.append({"axes": {"position": i, "channel": name}, "x": p["x"], "y": p["y"],
                       "config_group": ["Channel", name], "exposure": exp})
t0 = time.time()
with Acquisition(directory=str(OUT), name="mm_scan", post_hardware_hook_fn=hook, show_display=False) as acq:
    acq.acquire(events)
t1 = time.time()
json.dump({"start": t0, "end": t1, "seconds": t1 - t0, "fields": len(order), "images": len(events),
           "start_um": START, "offset_um": OFFSET, "laser_off_during_exposures": LASER_OFF,
           "order": [{"row": p["row"], "col": p["col"], "x": p["x"], "y": p["y"]} for p in order],
           "autofocus": af_log}, open(OUT / "mm_timing.json", "w"), indent=1)
fails = sum(1 for a in af_log if not a["ok"])
print(f"Micro-Manager scan: {len(order)} fields, {len(events)} images in {t1 - t0:.1f} s; "
      f"autofocus failures {fails}", flush=True)
stop_headless()
if _laser_link is not None:
    laser("off")
    _laser_link.close()
