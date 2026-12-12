"""Does a pulse on the X-LCA4's digital output 1 trigger the camera?

Camera: hardware trigger on Line0, exposure = pulse width (TriggerWidth),
2x2 binning, Mono16, 12-bit, gamma off. Pulses of 5, 10 and 20 ms go through
Zaber Launcher's message router (shared port); frames are counted.
"""
import time

import PySpin
from zaber_motion.ascii import Connection, DigitalOutputAction

system = PySpin.System.GetInstance()
cams = system.GetCameras()
cam = cams.GetByIndex(0)
cam.Init()
nm = cam.GetNodeMap()


def enum(name, entry):
    n = PySpin.CEnumerationPtr(nm.GetNode(name))
    n.SetIntValue(n.GetEntryByName(entry).GetValue())


acquiring = False
try:
    # A run that died mid-acquisition leaves the camera streaming, and a
    # streaming camera will not change its trigger settings.
    try:
        PySpin.CCommandPtr(nm.GetNode("AcquisitionStop")).Execute()
    except Exception as e:  # noqa: BLE001
        print("stop:", str(e)[:80])
    enum("ExposureMode", "Timed")
    enum("TriggerMode", "Off")
    # Micro-Manager's Spinnaker adapter leaves SingleFrame behind: one frame,
    # then the camera ignores every later trigger.
    enum("AcquisitionMode", "Continuous")
    enum("PixelFormat", "Mono16")
    PySpin.CIntegerPtr(nm.GetNode("BinningHorizontal")).SetValue(2)
    PySpin.CIntegerPtr(nm.GetNode("BinningVertical")).SetValue(2)
    enum("AdcBitDepth", "Bit12")
    PySpin.CBooleanPtr(nm.GetNode("GammaEnable")).SetValue(False)
    enum("ExposureAuto", "Off")
    enum("TriggerSelector", "FrameStart")
    enum("TriggerSource", "Line0")
    enum("TriggerActivation", "LevelHigh")
    # Order matters: with ExposureMode = TriggerWidth the camera hides
    # TriggerMode (access NA), so trigger mode goes on first, and on the way
    # back ExposureMode must return to Timed before TriggerMode can go off.
    enum("TriggerMode", "On")
    enum("ExposureMode", "TriggerWidth")
    print("camera armed: Line0, LevelHigh, TriggerWidth", flush=True)
    cam.BeginAcquisition()
    acquiring = True
    conn = Connection.open_serial_port("COM3", direct=False)
    conn.detect_devices()
    lca = conn.get_device(2)
    for w in (5, 10, 20):
        lca.io.set_digital_output(1, DigitalOutputAction.ON)
        time.sleep(w / 1000.0)
        lca.io.set_digital_output(1, DigitalOutputAction.OFF)
        try:
            img = cam.GetNextImage(2000)
            ok = not img.IsIncomplete()
            arr = img.GetNDArray()
            img.Release()
            print(f"pulse {w:2d} ms -> frame ok={ok} shape={arr.shape} mean={float(arr.mean()):.0f}", flush=True)
        except PySpin.SpinnakerException as e:
            print(f"pulse {w:2d} ms -> NO FRAME ({str(e)[:70]})", flush=True)
    conn.close()
finally:
    if acquiring:
        try:
            cam.EndAcquisition()
        except Exception as e:  # noqa: BLE001
            print("end:", e)
    try:
        enum("ExposureMode", "Timed")
        enum("TriggerMode", "Off")
        PySpin.CIntegerPtr(nm.GetNode("BinningHorizontal")).SetValue(1)
        PySpin.CIntegerPtr(nm.GetNode("BinningVertical")).SetValue(1)
    except Exception as e:  # noqa: BLE001
        print("restore:", e)
    cam.DeInit()
    del cam
    cams.Clear()
    system.ReleaseInstance()
