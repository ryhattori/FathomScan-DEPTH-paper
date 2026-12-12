"""Print the camera's trigger/exposure state and each node's access mode.

    python camera_state.py            # report only
    python camera_state.py reset      # ExposureMode Timed, then TriggerMode Off, bin 1
"""
import sys

import PySpin

ACCESS = {PySpin.NI: "NI", PySpin.NA: "NA", PySpin.WO: "WO", PySpin.RO: "RO", PySpin.RW: "RW"}
NODES = ["AcquisitionMode", "AcquisitionFrameRateEnable", "AcquisitionFrameRate", "AcquisitionStatus", "TLParamsLocked", "SequencerMode", "SequencerConfigurationMode",
         "ExposureMode", "ExposureAuto", "TriggerMode", "TriggerSelector", "TriggerSource",
         "TriggerActivation", "TriggerOverlap", "TriggerDelay", "PixelFormat", "AdcBitDepth",
         "BinningHorizontal", "BinningVertical", "GammaEnable", "ExposureTime",
         "LineSelector", "LineMode", "LineStatus"]

system = PySpin.System.GetInstance()
cams = system.GetCameras()
cam = cams.GetByIndex(0)
cam.Init()
nm = cam.GetNodeMap()


def show():
    for name in NODES:
        node = nm.GetNode(name)
        if node is None:
            print(f"  {name:28s} (absent)")
            continue
        acc = ACCESS.get(PySpin.CValuePtr(node).GetAccessMode(), "?")
        try:
            val = PySpin.CValuePtr(node).ToString() if acc in ("RO", "RW") else "-"
        except Exception as e:  # noqa: BLE001
            val = f"<{str(e)[:40]}>"
        print(f"  {name:28s} {acc}  {val}")


def enum(name, entry):
    n = PySpin.CEnumerationPtr(nm.GetNode(name))
    n.SetIntValue(n.GetEntryByName(entry).GetValue())
    print(f"  set {name} = {entry}")


try:
    show()
    if len(sys.argv) > 1 and sys.argv[1] == "reset":
        for name, entry in (("ExposureMode", "Timed"), ("TriggerMode", "Off")):
            try:
                enum(name, entry)
            except Exception as e:  # noqa: BLE001
                print(f"  {name} -> {entry} FAILED: {str(e)[:90]}")
        for name in ("BinningHorizontal", "BinningVertical"):
            try:
                PySpin.CIntegerPtr(nm.GetNode(name)).SetValue(1)
            except Exception as e:  # noqa: BLE001
                print(f"  {name} FAILED: {str(e)[:90]}")
        print("after:")
        show()
finally:
    cam.DeInit()
    del cam
    cams.Clear()
    system.ReleaseInstance()
