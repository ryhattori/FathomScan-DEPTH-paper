"""Which camera line does the X-LCA4's digital output 1 drive, and which way?

Reads the camera's LineStatusAll bitmask (bit n = Line n) with the output
off and on, a few times over. The camera stays idle (no acquisition).
"""
import time

import PySpin
from zaber_motion.ascii import Connection, DigitalOutputAction

system = PySpin.System.GetInstance()
cams = system.GetCameras()
cam = cams.GetByIndex(0)
cam.Init()
nm = cam.GetNodeMap()
status_all = PySpin.CIntegerPtr(nm.GetNode("LineStatusAll"))
sel = PySpin.CEnumerationPtr(nm.GetNode("LineSelector"))
mode = PySpin.CEnumerationPtr(nm.GetNode("LineMode"))
for e in sel.GetEntries():
    e = PySpin.CEnumEntryPtr(e)
    sel.SetIntValue(e.GetValue())
    print(f"{e.GetSymbolic()}: mode {mode.ToString()}")
sel.SetIntValue(sel.GetEntryByName("Line0").GetValue())

conn = Connection.open_serial_port("COM3", direct=False)
try:
    conn.detect_devices()
    lca = conn.get_device(2)
    print("device 2:", lca.name, "| digital outputs:", lca.io.get_channels_info().number_digital_outputs)
    print("DO states before:", lca.io.get_all_digital_outputs())
    for k in range(3):
        for action in (DigitalOutputAction.OFF, DigitalOutputAction.ON):
            lca.io.set_digital_output(1, action)
            time.sleep(0.1)
            print(f"  DO1 {action.name:3s} -> LineStatusAll = {status_all.GetValue():04b}"
                  f"   (DO read-back {lca.io.get_digital_output(1)})")
    # timing: how long does one output command take through the router?
    t0 = time.perf_counter()
    for _ in range(10):
        lca.io.set_digital_output(1, DigitalOutputAction.ON)
        lca.io.set_digital_output(1, DigitalOutputAction.OFF)
    print(f"one set_digital_output round trip: {(time.perf_counter() - t0) / 20 * 1000:.1f} ms")
    lca.io.set_digital_output(1, DigitalOutputAction.OFF)
finally:
    conn.close()
    cam.DeInit()
    del cam
    cams.Clear()
    system.ReleaseInstance()
