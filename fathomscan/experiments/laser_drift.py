"""Does the HL04's error signal drift while its laser warms up?

    python laser_drift.py <out.csv> [minutes=10] [z_um=23860] [x_um=14553.444] [y_um=49959.567] [period_s=2]
                          [cycle_on_s=0] [cycle_off_s=0]

Holds the focus at one height at one field (default: the central field, just
below the reflection-A lock) and reads the focus axis's analogue input 1 (the
error signal) and digital input 1 (valid) every period_s for the given time.
By default the laser is switched on and left on - the drift of a laser warming
up from cold. With cycle_on_s / cycle_off_s it is switched on and off in that
rhythm instead (e.g. 2.7 / 0.7 s, a Micro-Manager field with the laser off for
the exposures) and read near the end of each on-phase. The laser is left ON.
"""
import csv
import sys
import time

from zaber_motion import Units
from zaber_motion.ascii import Connection
from zaber_motion.microscopy import WdiAutofocusProvider

UM = Units.LENGTH_MICROMETRES
OUT = sys.argv[1]
O = dict(a.split("=", 1) for a in sys.argv[2:])
MINUTES = float(O.get("minutes", 10))
Z = float(O.get("z_um", 23860))
X, Y = float(O.get("x_um", 14553.444)), float(O.get("y_um", 49959.567))
PERIOD = float(O.get("period_s", 2))
ON, OFF = float(O.get("cycle_on_s", 0)), float(O.get("cycle_off_s", 0))

conn = Connection.open_serial_port("COM3", direct=False)
prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
rows = []
try:
    conn.detect_devices()
    lda, xy = conn.get_device(3), conn.get_device(5)
    focus = lda.get_axis(1)
    xy.get_axis(1).move_absolute(X, UM, wait_until_idle=False)
    xy.get_axis(2).move_absolute(Y, UM, wait_until_idle=False)
    xy.get_axis(1).wait_until_idle()
    xy.get_axis(2).wait_until_idle()
    focus.move_absolute(Z, UM)

    def read():
        return (float(lda.generic_command("io get ai 1").data),
                int(lda.generic_command("io get di 1").data))

    t0 = time.perf_counter()
    prov.enable_laser()
    last_print = -60.0
    while time.perf_counter() - t0 < MINUTES * 60:
        if ON > 0:
            time.sleep(max(ON - 0.05, 0))
            t = time.perf_counter() - t0
            ai, di = read()
            prov.disable_laser()
            time.sleep(OFF)
            prov.enable_laser()
        else:
            time.sleep(PERIOD)
            t = time.perf_counter() - t0
            ai, di = read()
        rows.append((round(t, 2), ai, di))
        if t - last_print >= 60:
            print(f"{t / 60:5.1f} min  signal {ai:+.3f} V  valid {di}", flush=True)
            last_print = t
    prov.enable_laser()
finally:
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["t_s", "ai_V", "valid_di"])
        w.writerows(rows)
    prov.close()
    conn.close()
    print(f"{len(rows)} readings -> {OUT}; laser left on", flush=True)
