"""Read (and optionally set) the HL04's objective parameters.

    python hl04_objective.py            # read
    python hl04_objective.py 4          # set objective 1 magnification to 4x
"""
import sys
from zaber_motion.ascii import Connection
from zaber_motion.microscopy import WdiAutofocusProvider, Autofocus
from zaber_motion.dto.named_parameter import NamedParameter
conn = Connection.open_serial_port("COM3"); conn.detect_devices()
focus = conn.get_device(3).get_axis(1)
prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
af = Autofocus(prov.provider_id, focus, None)
try:
    params = list(af.get_objective_parameters(1))
    print("objective 1:", {p.name: p.value for p in params})
    if len(sys.argv) > 1:
        mag = float(sys.argv[1])
        out = [NamedParameter(name=p.name, value=(mag if p.name == "magnification" else p.value)) for p in params]
        af.set_objective_parameters(1, out)
        print("now       :", {p.name: p.value for p in af.get_objective_parameters(1)})
finally:
    prov.close(); conn.close()
