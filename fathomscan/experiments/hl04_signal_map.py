"""Map the HL04's focus-error signal against focus height at one field.

    python hl04_signal_map.py <out.csv> <x_um> <y_um> [lo_um] [hi_um] [step_um=5]

The X-LDA focus axis tracks on its analog input 1 (the HL04's error signal)
and trusts it only while digital input 1 (the HL04's 'valid') is high; with
no valid signal a 'track once' first SCANS for one. Stepping the focus
through the tracking window and reading both shows where the signal crosses
zero (the heights a lock can settle at), where it is valid, and so where
each start ends up. The camera frame's peak (LEDs off, laser on) marks
where a reflecting surface is in focus. The laser is left as found; focus
returns to its starting height.
"""
import csv
import sys
import time

import numpy as np
import PySpin
from zaber_motion import Units
from zaber_motion.ascii import Connection
from zaber_motion.microscopy import WdiAutofocusProvider

UM = Units.LENGTH_MICROMETRES
out = sys.argv[1]
x, y = float(sys.argv[2]), float(sys.argv[3])
lo = float(sys.argv[4]) if len(sys.argv) > 4 else 23780.0
hi = float(sys.argv[5]) if len(sys.argv) > 5 else 24750.0
step = float(sys.argv[6]) if len(sys.argv) > 6 else 5.0

conn = Connection.open_serial_port("COM3", direct=False)
prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
system = PySpin.System.GetInstance()
cams = system.GetCameras()
cam = cams.GetByIndex(0)
cam.Init()
nm = cam.GetNodeMap()


def enum(name, entry):
    n = PySpin.CEnumerationPtr(nm.GetNode(name))
    n.SetIntValue(n.GetEntryByName(entry).GetValue())


laser_was = prov.get_status().laser_on
try:
    conn.detect_devices()
    lda, xy, lca = conn.get_device(3), conn.get_device(5), conn.get_device(2)
    focus = lda.get_axis(1)
    start_z = focus.get_position(UM)
    lca.generic_command("lamp off")                      # all LEDs off
    enum("ExposureMode", "Timed")
    enum("TriggerMode", "Off")
    enum("AcquisitionMode", "Continuous")
    enum("PixelFormat", "Mono16")
    PySpin.CIntegerPtr(nm.GetNode("BinningHorizontal")).SetValue(2)
    PySpin.CIntegerPtr(nm.GetNode("BinningVertical")).SetValue(2)
    enum("ExposureAuto", "Off")
    PySpin.CFloatPtr(nm.GetNode("ExposureTime")).SetValue(2000.0)
    cam.BeginAcquisition()
    xy.get_axis(1).move_absolute(x, UM, wait_until_idle=False)
    xy.get_axis(2).move_absolute(y, UM, wait_until_idle=False)
    xy.get_axis(1).wait_until_idle()
    xy.get_axis(2).wait_until_idle()
    if not laser_was:
        prov.enable_laser()
        time.sleep(0.3)
    rows = []
    focus.move_absolute(lo, UM)
    for z in np.arange(lo, hi + step / 2, step):
        focus.move_absolute(float(z), UM)
        time.sleep(0.03)
        ai = float(lda.generic_command("io get ai 1").data)
        di = int(lda.generic_command("io get di 1").data)
        st = prov.get_status()
        img = cam.GetNextImage(1000)
        a = img.GetNDArray().astype(np.float32)
        img.Release()
        img = cam.GetNextImage(1000)                     # a frame exposed at this height
        a = img.GetNDArray().astype(np.float32)
        img.Release()
        h, w = a.shape
        c = a[h // 2 - 200:h // 2 + 200, w // 2 - 200:w // 2 + 200]
        rows.append({"z_um": round(float(z), 2), "ai_V": ai, "valid_di": di,
                     "hl04_in_range": int(st.in_range), "hl04_laser": int(st.laser_on),
                     "spot_peak": float(np.percentile(c, 99.9)), "spot_mean": float(c.mean())})
    with open(out, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    print(f"{len(rows)} heights from {lo} to {hi} um written to {out}")
finally:
    try:
        cam.EndAcquisition()
    except Exception:  # noqa: BLE001
        pass
    try:
        PySpin.CIntegerPtr(nm.GetNode("BinningHorizontal")).SetValue(1)
        PySpin.CIntegerPtr(nm.GetNode("BinningVertical")).SetValue(1)
    except Exception:  # noqa: BLE001
        pass
    cam.DeInit()
    del cam
    cams.Clear()
    system.ReleaseInstance()
    try:
        focus.move_absolute(start_z, UM)
    except Exception as e:  # noqa: BLE001
        print("focus restore:", e)
    if not laser_was:
        prov.disable_laser()
    prov.close()
    conn.close()
