"""Set the HL04 objective-1 magnification, keeping every other parameter.

    python hl04_set_mag.py 4.0

Read-modify-write, as FathomScan's Scope.set_objective_magnification does:
set_objective_parameters replaces the whole set, so the others are sent back
exactly as read.
"""
import sys

from zaber_motion.ascii import Connection
from zaber_motion.dto.named_parameter import NamedParameter
from zaber_motion.microscopy import Autofocus, WdiAutofocusProvider

mag = float(sys.argv[1])
conn = Connection.open_serial_port("COM3", direct=False)
prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
try:
    conn.detect_devices()
    af = Autofocus(prov.provider_id, conn.get_device(3).get_axis(1), None)
    before = list(af.get_objective_parameters(1))
    out = [NamedParameter(name=p.name, value=(mag if p.name == "magnification" else p.value)) for p in before]
    af.set_objective_parameters(1, out)
    after = {p.name: p.value for p in af.get_objective_parameters(1)}
    print("before:", {p.name: p.value for p in before})
    print("after: ", after)
finally:
    prov.close()
    conn.close()
