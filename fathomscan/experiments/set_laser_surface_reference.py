"""Reference the HL04 on the reflection it locks onto, and measure the offset to the tissue.

    python set_laser_surface_reference.py <out.json> [z_ref=23862] [band_lo=23764.5] [band_hi=23965]

Referenced on the tissue itself (set_laser_reference.py), the HL04's error
signal on this slide and 4x objective is nearly flat (~0.0006 V/um) against
the focus axis's +/-0.04 V settle tolerance, so a 'focus once' stops anywhere
within ~+/-80 um of the tissue, and from below ~23.99 mm it runs to the
tracking limit (Limit Error) - benchmark/hl04/map_center_r09c02.csv and
basin_center_r09c02.csv. The reflection at ~23.86 mm has a steep error
signal (~0.009 V/um) and the laser spot is in focus there. So, as is usual
for reflection autofocus when the specimen lies beyond the sensor's linear
range: reference on that reflection, keep the tracking band clear of the
neighbouring reflections, and image the tissue at a fixed offset from the
lock. The offset is measured at the central field, the same field and
ground-truth plane the tissue reference used.

Steps, at the central field (r09c02): laser on; focus to z_ref;
set_focus_zero; tracking band [band_lo, band_hi]; then 'focus once' from
several starts in the band (all should converge); offset = the field's
ground-truth best plane (Brenner) - the lock. The laser is left ON, as
Micro-Manager's and Zaber Launcher's autofocus need it.
"""
import json
import sys
import time

from zaber_motion import Units
from zaber_motion.ascii import Connection
from zaber_motion.microscopy import Autofocus, WdiAutofocusProvider

UM = Units.LENGTH_MICROMETRES
OUT = sys.argv[1]
OPTS = dict(a.split("=", 1) for a in sys.argv[2:])
Z_REF = float(OPTS.get("z_ref", 23862.0))
BAND = (float(OPTS.get("band_lo", 23764.5)), float(OPTS.get("band_hi", 23965.0)))
X, Y = 14553.444, 49959.567                  # central field r09c02
TISSUE = 24264.5                             # its ground-truth best plane (Brenner)
if "x" in OPTS:                              # another field: x=, y=, tissue= (its Brenner best plane)
    X, Y, TISSUE = float(OPTS["x"]), float(OPTS["y"]), float(OPTS["tissue"])

conn = Connection.open_serial_port("COM3", direct=False)
prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
try:
    conn.detect_devices()
    lda, xy = conn.get_device(3), conn.get_device(5)
    focus = lda.get_axis(1)
    af = Autofocus(prov.provider_id, focus, None)
    before = {"limits_um": [af.get_limit_min(UM), af.get_limit_max(UM)],
              "laser_on": prov.get_status().laser_on}
    xy.get_axis(1).move_absolute(X, UM, wait_until_idle=False)
    xy.get_axis(2).move_absolute(Y, UM, wait_until_idle=False)
    xy.get_axis(1).wait_until_idle()
    xy.get_axis(2).wait_until_idle()
    prov.enable_laser()
    time.sleep(0.3)
    focus.move_absolute(Z_REF, UM)
    st = af.get_status()
    if not st.in_range:
        raise SystemExit("not in range at the reference height - nothing to reference")
    af.set_limit_min(BAND[0], UM)
    af.set_limit_max(BAND[1], UM)
    af.set_focus_zero()
    time.sleep(0.2)
    ai0 = float(lda.generic_command("io get ai 1").data)
    print(f"focus zero set at {Z_REF:.1f} um (signal now {ai0:+.3f} V); band {BAND[0]:.1f} - {BAND[1]:.1f} um")
    checks = []
    for z0 in (BAND[0] + 15, Z_REF - 60, Z_REF - 25, Z_REF + 25, Z_REF + 60, BAND[1] - 10):
        focus.move_absolute(z0, UM)
        t = time.perf_counter()
        err = ""
        try:
            af.focus_once()
        except Exception as e:  # noqa: BLE001
            err = str(e).split("\n")[0][:80]
        z1 = focus.get_position(UM)
        checks.append({"start": round(z0, 1), "end": round(z1, 1), "s": round(time.perf_counter() - t, 2),
                       "error": err})
        print(f"  from {z0:8.1f} -> {z1:8.1f} um  ({checks[-1]['s']:.2f} s) {err}")
    locks = [c["end"] for c in checks if not c["error"]]
    lock = sorted(locks)[len(locks) // 2] if locks else None
    offset = (TISSUE - lock) if lock is not None else None
    if lock is not None:
        focus.move_absolute(TISSUE, UM)
    out = {"field": "r09c02", "x_um": X, "y_um": Y, "z_ref_um": Z_REF, "band_um": list(BAND),
           "before": before, "checks": checks, "lock_um": lock, "tissue_um": TISSUE,
           "offset_um": offset}
    json.dump(out, open(OUT, "w"), indent=1)
    print(f"lock {lock} um; tissue {TISSUE} um; offset {offset} um (laser left on)")
finally:
    prov.close()
    conn.close()
