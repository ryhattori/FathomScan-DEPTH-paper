"""Where does one HL04 'focus once' settle, from each starting height?

    python hl04_basin_map.py <out.csv> <x_um> <y_um> <z_start,...|lo:hi:step>

At one field, for each starting height: move there, run the autofocus once
(the same call Zaber Launcher's 'track once' and Micro-Manager's full focus
make), and record where it settled, how long it took, and any error (a
Limit Error (FE) is what aborted Launcher's scans). The tracking limits are
whatever is set; the laser is switched on for the run and put back after;
focus returns to its starting height.
"""
import csv
import sys
import time

import numpy as np
from zaber_motion import Units
from zaber_motion.ascii import Connection
from zaber_motion.microscopy import Autofocus, WdiAutofocusProvider

UM = Units.LENGTH_MICROMETRES
out = sys.argv[1]
x, y = float(sys.argv[2]), float(sys.argv[3])
spec = sys.argv[4]
if ":" in spec:
    lo, hi, st = (float(v) for v in spec.split(":"))
    starts = list(np.arange(lo, hi + st / 2, st))
else:
    starts = [float(v) for v in spec.split(",")]

conn = Connection.open_serial_port("COM3", direct=False)
prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
laser_was = prov.get_status().laser_on
try:
    conn.detect_devices()
    lda, xy = conn.get_device(3), conn.get_device(5)
    focus = lda.get_axis(1)
    home_z = focus.get_position(UM)
    af = Autofocus(prov.provider_id, focus, None)
    lim = (af.get_limit_min(UM), af.get_limit_max(UM))
    print(f"tracking limits {lim[0]:.1f} - {lim[1]:.1f} um")
    xy.get_axis(1).move_absolute(x, UM, wait_until_idle=False)
    xy.get_axis(2).move_absolute(y, UM, wait_until_idle=False)
    xy.get_axis(1).wait_until_idle()
    xy.get_axis(2).wait_until_idle()
    if not laser_was:
        prov.enable_laser()
        time.sleep(0.3)
    rows = []
    for z0 in starts:
        focus.move_absolute(float(z0), UM)
        ai0 = float(lda.generic_command("io get ai 1").data)
        t = time.perf_counter()
        err = ""
        try:
            af.focus_once()
        except Exception as e:  # noqa: BLE001
            err = str(e).split("\n")[0][:90]
        dt = time.perf_counter() - t
        z1 = focus.get_position(UM)
        ai1 = float(lda.generic_command("io get ai 1").data)
        rows.append({"start_um": round(float(z0), 1), "ai_start_V": ai0, "end_um": round(z1, 1),
                     "moved_um": round(z1 - z0, 1), "ai_end_V": ai1, "seconds": round(dt, 2),
                     "error": err})
        print(f"from {z0:8.1f} (ai {ai0:+.3f}) -> {z1:8.1f} ({z1 - z0:+7.1f})  {dt:5.2f} s  {err}",
              flush=True)
    with open(out, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
finally:
    try:
        focus.move_absolute(home_z, UM)
    except Exception as e:  # noqa: BLE001
        print("focus restore:", e)
    if not laser_was:
        prov.disable_laser()
    prov.close()
    conn.close()
