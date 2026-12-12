"""The benchmark scan in Micro-Manager, as Zaber provides it for the Nucleus.

    mmenv\Scripts\python mm_scan.py <positions.json> <out_dir>

Micro-Manager 2.0.3 (nightly 2026-09-28; MMCore 12.5.0) with its Zaber device
adapter (Zaber Motion for Micro-Manager 7.14.0) and SpinnakerC camera
adapter, run headless; acquisition by Micro-Manager's AcqEngJ through
Pycro-Manager. Same positions, order, channels, exposures and binning as the
FathomScan run; the Zaber WDI (HL04) hardware autofocus is called once per
position, after the XY move and before the first channel - which is what
Micro-Manager's multi-D acquisition does with autofocus enabled. The laser's
focus zero must already be set on the tissue (set_laser_reference.py).
"""
import json, sys, time
from pathlib import Path
from pycromanager import start_headless, Core, Acquisition, stop_headless
MM = r"C:\Users\USER\Micro-Manager-extract\app"
CFG = r"C:\Users\USER\Downloads\benchmark-tools\nucleus_mm.cfg"
POS = json.loads(Path(sys.argv[1]).read_text())
OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
CHANNELS = [("385", 1, 5.0), ("473", 2, 10.0), ("568", 3, 20.0)]

start_headless(MM, config_file=CFG, python_backend=False, core_log_path=str(OUT / "mmlog"))
core = Core()
core.set_property("Cam", "Binning", "2")
for name, lamp, _ in CHANNELS:
    for l in (1, 2, 3):
        core.define_config("Channel", name, "LED", f"Lamp {l} intensity", "100" if l == lamp else "0")
    core.define_config("Channel", name, "Turret", "State", "0")
core.set_shutter_device("LED"); core.set_auto_shutter(True)
core.set_property("AF", "Limit Min [mm]", core.get_property("AF", "Limit Min [mm]"))
print("AF limits", core.get_property("AF", "Limit Min [mm]"), "-", core.get_property("AF", "Limit Max [mm]"), flush=True)

af_log = []
def hook(event):
    if event["axes"].get("channel") == CHANNELS[0][0]:
        c = Core()
        t = time.perf_counter()
        try:
            c.full_focus(); ok = True
        except Exception as e:
            ok = False
        af_log.append({"position": event["axes"]["position"], "seconds": time.perf_counter() - t,
                       "ok": ok, "z": c.get_position(), "t": time.time()})
    return event

events = []
for i, p in enumerate(POS):
    for name, _, exp in CHANNELS:
        events.append({"axes": {"position": i, "channel": name}, "x": p["x"], "y": p["y"],
                       "config_group": ["Channel", name], "exposure": exp})
t0 = time.time()
with Acquisition(directory=str(OUT), name="mm_scan", post_hardware_hook_fn=hook, show_display=False) as acq:
    acq.acquire(events)
t1 = time.time()
json.dump({"start": t0, "end": t1, "seconds": t1 - t0, "fields": len(POS), "images": len(events),
           "autofocus": af_log}, open(OUT / "mm_timing.json", "w"), indent=1)
print(f"Micro-Manager scan: {len(POS)} fields, {len(events)} images in {t1 - t0:.1f} s; "
      f"autofocus failures {sum(1 for a in af_log if not a['ok'])}", flush=True)
stop_headless()
