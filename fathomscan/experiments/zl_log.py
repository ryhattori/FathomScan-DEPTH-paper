"""Read Zaber Launcher's device log (zmlLogs) for one Multi-D Acquisition run.

    python zl_log.py <records.json>     # re-derive a run's per-trigger facts in place

Per camera trigger ("/2 0 io set do 1 1 schedule <ms>"): the lamp lit just
before it, the XY move targets in force, and the focus height (the last
"/3 1 move abs" - after that position's autofocus). Per autofocus
("/3 1 move track once"): start, the moment Launcher next addressed the
focus axis with a real command (it polls with bare "/3 1" while tracking),
and the height reported by the following "get pos". Device replies carrying
a warning flag or a rejection are collected as errors.
"""
import json
import re
import sys
from datetime import datetime
from pathlib import Path

LINE = re.compile(r"^(\d{4}/\d\d/\d\d \d\d:\d\d:\d\d\.\d+) (TX|RX) Line: (.*)$")


def read(logfile, t0, t1):
    events = []
    with open(logfile, encoding="utf-8", errors="replace") as f:
        for line in f:
            m = LINE.match(line.strip())
            if not m:
                continue
            ts = datetime.strptime(m.group(1), "%Y/%m/%d %H:%M:%S.%f").timestamp()
            if t0 <= ts <= t1:
                events.append((ts, m.group(2), m.group(3).split(":")[0]))
    return events


def parse(logfile, t0, t1):
    xy = {1: None, 2: None}
    z = None
    lamp = None
    af, triggers, errors = [], [], []
    open_af = None
    getpos = {}
    for ts, d, body in read(logfile, t0, t1):
        if d == "TX":
            if open_af is not None and re.match(r"/3 1 \d+ (get pos|move abs)", body):
                open_af["t_end"] = ts               # Launcher reads/uses the result = done
                af.append(open_af)
                open_af = None
            m = re.match(r"/5 ([12]) \d+ move abs (-?\d+)", body)
            if m:
                xy[int(m.group(1))] = int(m.group(2)) / 1000.0
                continue
            m = re.match(r"/3 1 \d+ move track once", body)
            if m:
                open_af = {"t_start": ts, "z_start": z, "z": None}
                continue
            m = re.match(r"/3 1 (\d+) get pos", body)
            if m:
                getpos[m.group(1)] = af[-1] if af else None
                continue
            m = re.match(r"/3 1 \d+ move abs (-?\d+)", body)
            if m:
                z = int(m.group(1)) / 1000.0
                continue
            # A preset's focus offset can arrive as a relative move (Launcher
            # sends "move rel <nm>" after the first position's lock).
            m = re.match(r"/3 1 \d+ move rel (-?\d+)", body)
            if m and z is not None:
                z = z + int(m.group(1)) / 1000.0
                continue
            m = re.match(r"/2 ([1-4]) \d+ lamp on", body)
            if m:
                lamp = int(m.group(1))
                continue
            m = re.match(r"/2 0 \d+ io set do 1 1 schedule ([\d.]+)", body)
            if m:
                triggers.append({"t": ts, "pulse_ms": float(m.group(1)), "lamp": lamp,
                                 "x": xy[1], "y": xy[2], "z": z, "af": len(af) - 1})
        else:
            parts = body.split()
            if len(parts) >= 7 and parts[0] == "@03" and parts[2] in getpos:
                a = getpos.pop(parts[2])
                if a is not None and a["z"] is None:
                    try:
                        a["z"] = int(parts[6]) / 1000.0
                    except ValueError:
                        pass
            if len(parts) >= 6 and parts[0].startswith("@") and (parts[3] == "RJ" or parts[5] != "--"):
                errors.append((ts, body))
            elif parts and parts[0].startswith("!") and len(parts) >= 4 and parts[3] != "--":
                errors.append((ts, body))
    if open_af is not None:
        af.append(open_af)                          # tracking that never finished (the abort)
    return triggers, af, errors


if __name__ == "__main__":
    path = Path(sys.argv[1])
    d = json.loads(path.read_text())
    t_end = max(r["t_frame"] for r in d["records"]) + 30
    triggers, af, errors = parse(d["log"], d["t_start"] - 1, t_end)
    assert len(triggers) >= len(d["records"]), (len(triggers), len(d["records"]))
    for r, tr in zip(d["records"], triggers):
        a = af[tr["af"]] if 0 <= tr["af"] < len(af) else None
        r["z"] = tr["z"]
        r["z_af"] = a["z"] if a else None
        r["af_seconds"] = (a["t_end"] - a["t_start"]) if a and a.get("t_end") else None
        r["af_z_start"] = a["z_start"] if a else None
    d["autofocus_runs"] = len(af)
    d["autofocus"] = af
    d["device_errors"] = errors[:40]
    d["n_device_errors"] = len(errors)
    path.write_text(json.dumps(d, indent=1))
    done = [a for a in af if a.get("t_end")]
    print(f"{len(triggers)} triggers, {len(af)} autofocus runs ({len(done)} finished), "
          f"{len(errors)} device warnings/errors; first: {errors[:3]}")
