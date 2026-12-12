"""How long after switching the HL04 laser on can the autofocus be trusted?

    python laser_warmup.py <out.json> [fields=r05c03,r06c00,r06c01,r06c03,r09c02] [waits=0.3,0.6,1.0,2.0] [repeats=3]

Two measurements at each field, with the reflection reference of the benchmark
(approach height 23,780 um, band 23,764.5-24,010 um):

1. the error signal (focus axis analogue input 1) and the sensor's valid input,
   sampled as fast as the serial link allows for 2.5 s after the laser is
   switched on, with the focus held at the field's previous lock - how long the
   signal takes to settle;
2. one 'focus once' from the approach height after each warm-up time (the laser
   switched off before each try, as a scan that darkens it for the exposures
   would), and a control with the laser left on - lock success and height.

The laser is left off.
"""
import json
import sys
import time
from pathlib import Path

from zaber_motion import Units
from zaber_motion.ascii import Connection
from zaber_motion.microscopy import Autofocus, WdiAutofocusProvider

UM = Units.LENGTH_MICROMETRES
OUT = Path(sys.argv[1])
OPTS = dict(a.split("=", 1) for a in sys.argv[2:])
FIELDS = [(int(f[1:3]), int(f[4:6])) for f in OPTS.get("fields", "r05c03,r06c00,r06c01,r06c03,r09c02").split(",")]
WAITS = [float(v) for v in OPTS.get("waits", "0.3,0.6,1.0,2.0").split(",")]
REPEATS = int(OPTS.get("repeats", 3))
START = 23780.0
truth = {(f["row"], f["col"]): f for f in json.loads(
    Path(r"C:\Users\USER\FathomScan-paper\benchmark\truth_385.json").read_text())["fields"]}

conn = Connection.open_serial_port("COM3", direct=False)
prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
res = {"fields": [], "waits": WAITS, "repeats": REPEATS, "start_um": START}
try:
    conn.detect_devices()
    lda, xy = conn.get_device(3), conn.get_device(5)
    focus = lda.get_axis(1)
    af = Autofocus(prov.provider_id, focus, None)
    res["band_um"] = [af.get_limit_min(UM), af.get_limit_max(UM)]

    def ai():
        return float(lda.generic_command("io get ai 1").data)

    def di():
        return int(lda.generic_command("io get di 1").data)

    def lock_once():
        focus.move_absolute(START, UM)
        t = time.perf_counter()
        err = ""
        try:
            af.focus_once()
        except Exception as e:  # noqa: BLE001
            err = str(e).split("\n")[0][:60]
        return {"ok": not err, "z": focus.get_position(UM), "s": time.perf_counter() - t, "error": err}

    for rc in FIELDS:
        t = truth[rc]
        xy.get_axis(1).move_absolute(t["x"], UM, wait_until_idle=False)
        xy.get_axis(2).move_absolute(t["y"], UM, wait_until_idle=False)
        xy.get_axis(1).wait_until_idle()
        xy.get_axis(2).wait_until_idle()
        rec = {"field": list(rc), "tries": []}
        # control: laser on and left on
        prov.enable_laser()
        time.sleep(1.0)
        ctrl = [lock_once() for _ in range(REPEATS)]
        rec["control"] = ctrl
        lock_z = next((c["z"] for c in ctrl if c["ok"]), None)
        # 1. the signal right after switching on, at the lock height
        if lock_z is not None:
            focus.move_absolute(lock_z, UM)
            prov.disable_laser()
            time.sleep(0.5)
            trace = []
            t0 = time.perf_counter()
            prov.enable_laser()
            while time.perf_counter() - t0 < 2.5:
                trace.append((round(time.perf_counter() - t0, 3), ai(), di()))
            rec["trace_at_lock"] = trace
        # 2. focus once after each warm-up, from dark
        for w in WAITS:
            for _ in range(REPEATS):
                prov.disable_laser()
                focus.move_absolute(START, UM)
                time.sleep(0.2)
                t0 = time.perf_counter()
                prov.enable_laser()
                rest = w - (time.perf_counter() - t0)
                if rest > 0:
                    time.sleep(rest)
                r = lock_once()
                r["wait_s"] = w
                rec["tries"].append(r)
        prov.disable_laser()
        res["fields"].append(rec)
        oks = {w: sum(r["ok"] for r in rec["tries"] if r["wait_s"] == w) for w in WAITS}
        print(f"r{rc[0]:02d}c{rc[1]:02d}: control {sum(c['ok'] for c in ctrl)}/{REPEATS} "
              f"(lock {lock_z}); after warm-up " + ", ".join(f"{w:.1f} s {oks[w]}/{REPEATS}" for w in WAITS),
              flush=True)
finally:
    try:
        prov.disable_laser()
    finally:
        OUT.write_text(json.dumps(res, indent=1))
        prov.close()
        conn.close()
