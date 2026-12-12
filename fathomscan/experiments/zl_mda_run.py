"""Run Zaber Launcher's Multi-D Acquisition and record what the camera sees.

    python zl_mda_run.py <out_dir> [n=342] [timeout_s=1500]

Zaber Launcher does not grab images: its MDA pulses the X-LCA4's digital
output 1 (wired to the camera's Line0) once per image, and the camera's own
software is expected to record. Here that software is this script: the camera
is armed for a hardware trigger with the exposure set by the pulse width
(TriggerWidth - Zaber's "Exposure (Pulse Width)"), at the benchmark's image
settings (2x2 binning, Mono16, 12-bit, gamma off, 0 dB), and every frame is
saved in arrival order. Nothing else touches the devices during the run.

What each frame shows is then read from Launcher's own device log
(%LOCALAPPDATA%/Zaber Launcher/logs/zmlLogs): per trigger ("io set do 1 1
schedule <ms>") the lamp that was lit, the XY move targets in force, and the
focus height after that position's autofocus ("move track once", then
"get pos"). Frame k is trigger k. The MDA is started by pressing Launcher's
own Start Acquisition button (and Continue on its camera-trigger notice)
through the Chrome DevTools Protocol; scan time runs from that press to the
end of the last trigger pulse.
"""
import glob
import json
import os
import queue
import re
import sys
import threading
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import PySpin
import tifffile

from cdp import CDP

OUT = Path(sys.argv[1])
OPTS = dict(a.split("=", 1) for a in sys.argv[2:])
N = int(OPTS.get("n", 342))
TIMEOUT = float(OPTS.get("timeout_s", 1500))
LAMP_CHANNEL = {1: "385", 2: "473", 3: "568"}
if "grid" in OPTS:          # x0_um,y0_um,sx_um,sy_um: the whole grid's first field and spacing,
    X0, Y0, SX, SY = (float(v) for v in OPTS["grid"].split(",")[:4])   # so tiles get global r/c
else:
    POS = json.load(open(r"C:\Users\USER\FathomScan-paper\benchmark\positions_default.json"))
    X0 = min(p["x"] for p in POS if p["col"] == 0)
    Y0 = min(p["y"] for p in POS if p["row"] == 0)
    SX = (max(p["x"] for p in POS) - X0) / max(p["col"] for p in POS)
    SY = (max(p["y"] for p in POS) - Y0) / max(p["row"] for p in POS)
FRAMES = OUT / "frames"
TILES = OUT / "tiles"
FRAMES.mkdir(parents=True, exist_ok=True)
TILES.mkdir(parents=True, exist_ok=True)
LOGDIR = Path(os.environ["LOCALAPPDATA"]) / "Zaber Launcher" / "logs" / "zmlLogs"

# ---- camera -----------------------------------------------------------------
system = PySpin.System.GetInstance()
cams = system.GetCameras()
cam = cams.GetByIndex(0)
cam.Init()
nm = cam.GetNodeMap()


def enum(name, entry, nodemap=None):
    n = PySpin.CEnumerationPtr((nodemap or nm).GetNode(name))
    n.SetIntValue(n.GetEntryByName(entry).GetValue())


def restore_camera():
    for step in (lambda: enum("ExposureMode", "Timed"), lambda: enum("TriggerMode", "Off"),
                 lambda: PySpin.CIntegerPtr(nm.GetNode("BinningHorizontal")).SetValue(1),
                 lambda: PySpin.CIntegerPtr(nm.GetNode("BinningVertical")).SetValue(1)):
        try:
            step()
        except Exception as e:  # noqa: BLE001
            print("restore:", str(e)[:90], flush=True)


enum("ExposureMode", "Timed")
enum("TriggerMode", "Off")
enum("AcquisitionMode", "Continuous")     # SingleFrame (left by other software) takes one frame only
enum("PixelFormat", "Mono16")
PySpin.CIntegerPtr(nm.GetNode("BinningHorizontal")).SetValue(2)
PySpin.CIntegerPtr(nm.GetNode("BinningVertical")).SetValue(2)
enum("AdcBitDepth", "Bit12")
PySpin.CBooleanPtr(nm.GetNode("GammaEnable")).SetValue(False)
enum("ExposureAuto", "Off")
enum("GainAuto", "Off")
PySpin.CFloatPtr(nm.GetNode("Gain")).SetValue(0.0)
enum("TriggerSelector", "FrameStart")
enum("TriggerSource", "Line0")
enum("TriggerActivation", "LevelHigh")
enum("TriggerMode", "On")                 # before TriggerWidth, which hides TriggerMode
enum("ExposureMode", "TriggerWidth")
snm = cam.GetTLStreamNodeMap()
enum("StreamBufferHandlingMode", "OldestFirst", snm)
enum("StreamBufferCountMode", "Manual", snm)
PySpin.CIntegerPtr(snm.GetNode("StreamBufferCountManual")).SetValue(100)

# ---- writer thread ----------------------------------------------------------------
jobs = queue.Queue()


def writer():
    while True:
        item = jobs.get()
        if item is None:
            return
        path, arr = item
        tifffile.imwrite(str(path), arr)


wt = threading.Thread(target=writer, daemon=True)
wt.start()


def buttons(c):
    return c.eval("[...document.querySelectorAll('button')].map(b => b.innerText.trim())")


# ---- run ------------------------------------------------------------------------
c = CDP()
est = c.eval("(document.body.innerText.match(/Estimated Total Time: ([0-9:]+)/) || [])[1] || ''")
frames = []
cam.BeginAcquisition()
t_press = t_continue = None
try:
    t_press = time.time()
    print("Start Acquisition:", c.click_text("Start Acquisition", "button"), flush=True)
    for _ in range(40):                    # Launcher's "is the camera set to trigger?" notice
        if "Continue" in buttons(c):
            t_continue = time.time()
            print("Continue:", c.click_text("Continue", "button"), flush=True)
            break
        time.sleep(0.1)
    t0 = t_continue or t_press
    last = time.monotonic()
    k = 0
    while k < N:
        try:
            img = cam.GetNextImage(1000)
        except PySpin.SpinnakerException:
            idle = time.monotonic() - last
            b = buttons(c)
            # Stopped: Launcher's result notice is up (its Close button - an
            # autofocus fault shows one, hiding Start Acquisition behind it),
            # or the form is back with Start Acquisition and no Stop Now.
            # Waiting for Start alone sat out the whole 180 s after every fault.
            if idle > 3 and ("Close" in b or ("Start Acquisition" in b and "Stop Now" not in b)):
                print(f"Launcher stopped after {k} frames", flush=True)
                break
            if idle > 180 or time.time() - t0 > TIMEOUT:
                print(f"giving up after {k} frames", flush=True)
                break
            continue
        t = time.time()
        last = time.monotonic()
        ok = not img.IsIncomplete()
        arr = np.array(img.GetNDArray(), copy=True)
        img.Release()
        jobs.put((FRAMES / f"frame_{k:04d}.tif", arr))
        frames.append({"index": k, "t": t, "complete": ok, "mean": float(arr.mean())})
        k += 1
        if k % 30 == 0:
            print(f"{k} frames ({t - t0:.1f} s)", flush=True)
finally:
    try:
        cam.EndAcquisition()
    except Exception as e:  # noqa: BLE001
        print("end:", e)
    restore_camera()
    jobs.put(None)
    wt.join()
    message = ""
    for _ in range(60):                    # let Launcher finish / show its message
        b = buttons(c)
        if "Close" in b or ("Start Acquisition" in b and "Stop Now" not in b):
            break
        time.sleep(0.5)
    message = c.eval("[...document.querySelectorAll('.modal')].filter(m => m.getBoundingClientRect().width > 0)"
                     ".map(m => m.innerText).join(' || ')")
    t_done = time.time()
    if OPTS.get("close") == "1" and "Close" in buttons(c):
        # The whole-slide runs restart after a fault: Launcher's result notice
        # has to go before the next Start Acquisition can be pressed.
        time.sleep(0.5)
        print("Close:", c.click_text("Close", "button"), flush=True)
    cam.DeInit()
    del cam
    cams.Clear()
    system.ReleaseInstance()

# ---- what each trigger was: Launcher's device log ---------------------------------
time.sleep(1.0)
logfile = max(glob.glob(str(LOGDIR / "*.txt")), key=os.path.getmtime)
LINE = re.compile(r"^(\d{4}/\d\d/\d\d \d\d:\d\d:\d\d\.\d+) (TX|RX) Line: (.*)$")
events = []
with open(logfile, encoding="utf-8", errors="replace") as f:
    for line in f:
        m = LINE.match(line.strip())
        if not m:
            continue
        ts = datetime.strptime(m.group(1), "%Y/%m/%d %H:%M:%S.%f").timestamp()
        if ts < t0 - 1 or ts > t_done + 1:
            continue
        events.append((ts, m.group(2), m.group(3)))

xy = {1: None, 2: None}
z_focused = None
lamp = None
af = []                      # per position: (t_start, t_end, z_after, ok)
pending_af = None
pending_getpos = {}
triggers = []
errors = []
for ts, d, body in events:
    body = body.split(":")[0] if d == "TX" else body
    if d == "TX":
        m = re.match(r"/5 ([12]) (\d+) move abs (-?\d+)", body)
        if m:
            xy[int(m.group(1))] = int(m.group(3)) / 1000.0
            continue
        m = re.match(r"/3 1 (\d+) move track once", body)
        if m:
            pending_af = {"t0": ts, "id": m.group(1)}
            continue
        m = re.match(r"/3 1 (\d+) get pos", body)
        if m:
            pending_getpos[m.group(1)] = ts
            continue
        m = re.match(r"/3 1 \d+ move abs (-?\d+)", body)
        if m:
            z_focused = int(m.group(1)) / 1000.0
            continue
        # a preset's focus offset arrives as a relative move after the lock
        # (as zl_log.py already reads it): "move abs <lock>", "move rel <offset>"
        m = re.match(r"/3 1 \d+ move rel (-?\d+)", body)
        if m and z_focused is not None:
            z_focused = z_focused + int(m.group(1)) / 1000.0
            continue
        m = re.match(r"/2 ([1-4]) \d+ lamp on", body)
        if m:
            lamp = int(m.group(1))
            continue
        m = re.match(r"/2 0 \d+ io set do 1 1 schedule ([\d.]+)", body)
        if m:
            triggers.append({"t": ts, "pulse_ms": float(m.group(1)), "lamp": lamp,
                             "x": xy[1], "y": xy[2], "z": z_focused,
                             "af_index": len(af) - 1})
            continue
    else:
        m = re.match(r"@03 1 (\d+) (OK|RJ) (IDLE|BUSY) (\S+) (-?\d+)", body)
        if m and m.group(1) in pending_getpos:
            pending_getpos.pop(m.group(1))
            if pending_af is not None:
                af.append({"t_start": pending_af["t0"], "t_end": ts, "z": int(m.group(5)) / 1000.0,
                           "flag": m.group(4)})
                pending_af = None
        parts = body.split(":")[0].split()          # @03 1 <id> OK|RJ IDLE|BUSY <flag> <data>
        if len(parts) >= 6 and parts[0].startswith("@") and (parts[3] == "RJ" or parts[5] != "--"):
            errors.append((ts, body))

recs = []
for k, fr in enumerate(frames):
    if k >= len(triggers):
        break
    tr = triggers[k]
    col = int(round((tr["x"] - X0) / SX))
    row = int(round((tr["y"] - Y0) / SY))
    ch = LAMP_CHANNEL.get(tr["lamp"], f"lamp{tr['lamp']}")
    fn = f"r{row:03d}_c{col:03d}_ch{ch}.tif"
    os.replace(FRAMES / f"frame_{k:04d}.tif", TILES / fn)
    a = af[tr["af_index"]] if 0 <= tr["af_index"] < len(af) else None
    recs.append({"row": row, "col": col, "channel": ch, "file": fn, "x": tr["x"], "y": tr["y"],
                 "z": tr["z"], "z_af": a["z"] if a else None,
                 "af_seconds": (a["t_end"] - a["t_start"]) if a else None,
                 "pulse_ms": tr["pulse_ms"], "t_trigger": tr["t"], "t_frame": fr["t"],
                 "frame_mean": fr["mean"], "complete": fr["complete"]})
t_last = (triggers[-1]["t"] + triggers[-1]["pulse_ms"] / 1000.0) if triggers else None
summary = {"software": "Zaber Launcher Multi-D Acquisition", "launcher_estimate": est,
           "t_press": t_press, "t_continue": t_continue, "t_start": t0, "t_last_pulse_end": t_last,
           "seconds": (t_last - t0) if t_last else None, "frames": len(frames),
           "triggers": len(triggers), "positions_done": len({(r['row'], r['col']) for r in recs}),
           "autofocus_runs": len(af), "launcher_message": message, "device_errors": errors[:20],
           "log": logfile, "records": recs}
(TILES / "records.json").write_text(json.dumps(summary, indent=1))
print(f"Zaber Launcher MDA: {len(frames)} frames / {len(triggers)} triggers, "
      f"{summary['positions_done']} positions, {summary['seconds'] or 0:.1f} s start-to-last-pulse "
      f"(Launcher estimate {est}); message: {message[:200]!r}", flush=True)
