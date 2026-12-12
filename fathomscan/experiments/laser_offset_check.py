"""Laser lock + fixed offset at chosen fields, against the ground truth.

    python laser_offset_check.py <out.json> <start_um> <offset_um> r,c [r,c ...]

At each field: focus to start_um (below the reflection, so the lock is
approached from below), one 'focus once', then lock + offset is where the
tissue should be; compared with the z-stack ground truth (Brenner). Read-only
apart from the moves; the laser is left as found.
"""
import json
import sys
import time
from pathlib import Path

from zaber_motion import Units
from zaber_motion.ascii import Connection
from zaber_motion.microscopy import Autofocus, WdiAutofocusProvider

UM = Units.LENGTH_MICROMETRES
OUT, START, OFFSET = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
FIELDS = [tuple(int(v) for v in a.split(",")) for a in sys.argv[4:]]
truth = {(f["row"], f["col"]): f for f in json.loads(
    Path(r"C:\Users\USER\FathomScan-paper\benchmark\truth_385.json").read_text())["fields"]}

conn = Connection.open_serial_port("COM3", direct=False)
prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
laser_was = prov.get_status().laser_on
res = []
try:
    conn.detect_devices()
    lda, xy = conn.get_device(3), conn.get_device(5)
    focus = lda.get_axis(1)
    af = Autofocus(prov.provider_id, focus, None)
    if not laser_was:
        prov.enable_laser()
        time.sleep(0.3)
    for rc in FIELDS:
        t = truth[rc]
        xy.get_axis(1).move_absolute(t["x"], UM, wait_until_idle=False)
        xy.get_axis(2).move_absolute(t["y"], UM, wait_until_idle=False)
        xy.get_axis(1).wait_until_idle()
        xy.get_axis(2).wait_until_idle()
        focus.move_absolute(START, UM)
        t0 = time.perf_counter()
        err = ""
        try:
            af.focus_once()
        except Exception as e:  # noqa: BLE001
            err = str(e).split("\n")[0][:80]
        dt = time.perf_counter() - t0
        lock = focus.get_position(UM)
        best = t["best"]["brenner"]
        res.append({"field": list(rc), "lock_um": lock, "seconds": dt, "error": err,
                    "image_um": lock + OFFSET, "truth_um": best, "dz_um": lock + OFFSET - best})
        print(f"r{rc[0]:02d}c{rc[1]:02d}: lock {lock:8.1f} ({dt:4.2f} s) -> image {lock + OFFSET:8.1f}, "
              f"truth {best:8.1f}, error {lock + OFFSET - best:+6.1f} um {err}", flush=True)
    focus.move_absolute(START + OFFSET, UM)
finally:
    if not laser_was:
        prov.disable_laser()
    prov.close()
    conn.close()
json.dump({"start_um": START, "offset_um": OFFSET, "fields": res}, open(OUT, "w"), indent=1)
