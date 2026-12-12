"""Where does the HL04's focus_once leave focus, from a range of starting offsets?"""
import sys, time
from zaber_motion import Units
from zaber_motion.ascii import Connection
from zaber_motion.microscopy import WdiAutofocusProvider, Autofocus
z0 = float(sys.argv[1])
UM = Units.LENGTH_MICROMETRES
conn = Connection.open_serial_port("COM3"); conn.detect_devices()
focus = conn.get_device(3).get_axis(1)
prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
af = Autofocus(prov.provider_id, focus, None)
try:
    for off in (0, 5, 10, 20, 30, 60, 100, -5, -10, -20, -30, -60, -100):
        focus.move_absolute(z0 + off, UM)
        st0 = af.get_status()
        t = time.perf_counter()
        try:
            af.focus_once(); err = ""
        except Exception as e:
            err = type(e).__name__
        dt = time.perf_counter() - t
        z = focus.get_position(UM)
        print(f"start {off:+5.0f}: in_focus {st0.in_focus!s:5} in_range {st0.in_range!s:5} -> {dt:5.2f} s, end {z - z0:+7.1f} um {err}", flush=True)
finally:
    prov.close(); conn.close()
