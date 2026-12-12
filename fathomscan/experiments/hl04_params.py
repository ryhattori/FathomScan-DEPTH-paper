"""Print the HL04's objective parameters and state (read-only).

    python hl04_params.py [out.json]
"""
import json
import sys

from zaber_motion import Units
from zaber_motion.ascii import Connection
from zaber_motion.microscopy import Autofocus, WdiAutofocusProvider

UM = Units.LENGTH_MICROMETRES
conn = Connection.open_serial_port("COM3", direct=False)
prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
try:
    conn.detect_devices()
    focus = conn.get_device(3).get_axis(1)
    af = Autofocus(prov.provider_id, focus, None)
    out = {}
    for obj in (1, 2):
        try:
            out[f"objective{obj}"] = {p.name: p.value for p in af.get_objective_parameters(obj)}
        except Exception as e:  # noqa: BLE001
            out[f"objective{obj}"] = f"unreadable: {e}"
    st = af.get_status()
    out["status"] = {"in_focus": st.in_focus, "in_range": st.in_range}
    out["laser_on"] = prov.get_status().laser_on
    out["limits_um"] = [af.get_limit_min(UM), af.get_limit_max(UM)]
    out["focus_um"] = focus.get_position(UM)
    print(json.dumps(out, indent=1))
    if len(sys.argv) > 1:
        open(sys.argv[1], "w").write(json.dumps(out, indent=1))
finally:
    prov.close()
    conn.close()
