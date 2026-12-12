"""Is the benchmark slide still where the ground truth was measured?

    python hw_field_check.py <out_dir> [move=1]

Reports the stage, focus and autofocus state (read-only), then - only if the
focus axis is within 1.5 mm of the benchmark heights, i.e. the same slide
holder is in place - moves to the central field r09c02 at its ground-truth
best plane and takes one 385-nm frame (5 ms, 2x2 binned, LED lit only for
the frame). The frame is compared with FathomScan's benchmark tile of the
same field by phase correlation: a shift of a few pixels means the slide has
not moved. The laser is left as found.
"""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile

sys.path.insert(0, r"C:\Users\USER\FathomScan")
from fathomscan.camera import Camera  # noqa: E402
from zaber_motion import Units  # noqa: E402
from zaber_motion.ascii import Connection  # noqa: E402
from zaber_motion.microscopy import Autofocus, Microscope, WdiAutofocusProvider  # noqa: E402

UM = Units.LENGTH_MICROMETRES
OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)
MOVE = (dict(a.split("=", 1) for a in sys.argv[2:]).get("move", "1") == "1")
X, Y, Z = 14553.444, 49959.567, 24264.5          # r09c02 and its ground-truth plane
REF_TILE = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30\fathomscan_runs"
                r"\bench_default\scans\scan_20260930_084037\area1")


def shift(a, b):
    """Translation of b relative to a (pixels) and the normalised correlation peak."""
    a = a.astype(np.float64) - a.mean()
    b = b.astype(np.float64) - b.mean()
    fa, fb = np.fft.rfft2(a), np.fft.rfft2(b)
    r = fa.conj() * fb
    r /= np.abs(r) + 1e-12
    c = np.fft.irfft2(r, a.shape)
    k = np.unravel_index(np.argmax(c), c.shape)
    dy, dx = (k[0] if k[0] < a.shape[0] // 2 else k[0] - a.shape[0],
              k[1] if k[1] < a.shape[1] // 2 else k[1] - a.shape[1])
    return float(dx), float(dy), float(c.max())


conn = Connection.open_serial_port("COM3", direct=False)
prov = WdiAutofocusProvider.open_tcp("169.254.66.83", 27)
report = {}
try:
    conn.detect_devices()
    scope = Microscope.find(conn)
    focus = scope.focus_axis
    af = Autofocus(prov.provider_id, focus, None)
    st = prov.get_status()
    report["before"] = {"x_um": scope.x_axis.get_position(UM), "y_um": scope.y_axis.get_position(UM),
                        "z_um": focus.get_position(UM), "laser_on": bool(st.laser_on),
                        "af_limits_um": [af.get_limit_min(UM), af.get_limit_max(UM)]}
    print("state:", json.dumps(report["before"]), flush=True)
    if not MOVE:
        raise SystemExit(0)
    if abs(report["before"]["z_um"] - Z) > 1500:
        raise SystemExit("the focus axis is far from the benchmark heights - not moving")
    scope.x_axis.move_absolute(X, UM, wait_until_idle=False)
    scope.y_axis.move_absolute(Y, UM, wait_until_idle=False)
    scope.x_axis.wait_until_idle()
    scope.y_axis.wait_until_idle()
    focus.move_absolute(Z, UM)
    led = scope.illuminator.get_channel(1)
    cam = Camera()
    cam.open()
    try:
        cam.configure(exposure_us=5000.0)
        cam.set_binning(2)
        cam.start()
        cam.wait_until_triggerable()
        led.set_intensity(1.0)
        led.on()
        try:
            img = cam.grab()
        finally:
            led.off()
        cam.stop()
    finally:
        cam.close()
    tifffile.imwrite(str(OUT / "r09c02_385_now.tif"), img)
    acq = json.loads((REF_TILE / "acquisition.json").read_text())
    rec = [r for r in acq["records"] if r["channel"] == "385" and r["row"] == 9 and r["col"] == 2][0]
    ref = tifffile.imread(str(REF_TILE / rec["file"]))
    dx, dy, peak = shift(ref, img)
    report["check"] = {"frame_mean": float(img.mean()), "shape": list(img.shape),
                       "shift_px": [dx, dy], "shift_um": [dx * 1.69, dy * 1.69], "peak": peak,
                       "ref_file": rec["file"]}
    print("check:", json.dumps(report["check"]), flush=True)
finally:
    (OUT / "hw_field_check.json").write_text(json.dumps(report, indent=1))
    prov.close()
    conn.close()
