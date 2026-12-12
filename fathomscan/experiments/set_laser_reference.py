"""Give the HL04 a clean reference on the tissue, as a user of laser-only autofocus would.

    python set_laser_reference.py <x_um> <y_um> <z_um> [band_um=500]

Moves to the field, puts focus at the given height (the field's ground-truth
best plane), switches the laser on, and stores that height as the laser's
focus zero with a +/- band - Zaber's set_focus_zero(), the same call Zaber
Launcher's and FathomScan's reference buttons make. The laser is left ON,
because Micro-Manager's and Zaber Launcher's scans expect it on.
"""
import sys, time
from zaber_motion import Units
from zaber_motion.ascii import Connection
from zaber_motion.microscopy import WdiAutofocusProvider, Autofocus
x, y, z = (float(v) for v in sys.argv[1:4])
band = float(sys.argv[4]) if len(sys.argv) > 4 else 500.0
UM = Units.LENGTH_MICROMETRES
conn = Connection.open_serial_port("COM3")
conn.detect_devices()                     # identify, so unit conversions work
try:
    xy = conn.get_device(5)
    focus = conn.get_device(3).get_axis(1)
    xy.get_axis(1).move_absolute(x, UM, wait_until_idle=False)
    xy.get_axis(2).move_absolute(y, UM, wait_until_idle=False)
    xy.get_axis(1).wait_until_idle(); xy.get_axis(2).wait_until_idle()
    focus.move_absolute(z, UM)
    prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
    prov.enable_laser(); time.sleep(0.3)
    af = Autofocus(prov.provider_id, focus, None)
    st = af.get_status()
    print("at", round(focus.get_position(UM), 1), "status", st)
    if not st.in_range:
        raise SystemExit("sensor not in range here - nothing to reference")
    af.set_limit_min(z - band, UM); af.set_limit_max(z + band, UM)
    af.set_focus_zero()
    print(f"focus zero set at {z:.1f} um, limits {z - band:.1f} - {z + band:.1f} um; laser left on")
    # check: move away and come back with the laser
    focus.move_absolute(z + 30, UM)
    t = time.perf_counter(); af.focus_once(); dt = time.perf_counter() - t
    print(f"check: from +30 um, focus_once {dt:.2f} s -> {focus.get_position(UM):.1f} um")
    prov.close()
finally:
    conn.close()
