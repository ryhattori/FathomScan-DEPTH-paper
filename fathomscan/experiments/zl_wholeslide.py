"""Zaber Launcher's Multi-D Acquisition over a whole slide, one row segment at a time.

    python zl_wholeslide.py <out_dir> <fathomscan acquisition.json> zref_mm=<mm>
                            [af=reference] [rows=<first>-<last>] [timeout_s=600]

Launcher stops its acquisition at the first autofocus fault (Limit Error) and
returns the stage to where it started, so it cannot finish a slide whose lock
fails anywhere. To image the whole slide anyway, as a user restarting it would:
each row of FathomScan's grid runs as its own one-row grid (zl_mda_config.py
grid=...), recorded by zl_mda_run.py; when a run stops early, the field whose
autofocus faulted is skipped - noted in the records - the focus axis's warning
flags are cleared (through Launcher's message router), and the row restarts at
the next field. Every run's tiles land in <out>/tiles under the whole grid's row
and column; <out>/tiles/records.json lists every run (its Launcher-measured time,
positions done, Launcher's message), every skipped field and all frames.

Launcher must run with --remote-debugging-port=9222, with presets 385/473/568
(zl_presets.py) and the HL04 referenced (set_laser_surface_reference.py).
"""
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PY = sys.executable
OUT = Path(sys.argv[1]).resolve()
ACQ = json.loads(Path(sys.argv[2]).read_text())
OPTS = dict(a.split("=", 1) for a in sys.argv[3:])
ZREF = OPTS["zref_mm"]
AF = OPTS.get("af", "reference")
TIMEOUT = float(OPTS.get("timeout_s", 600))
grid = ACQ["grid"]
tiles = {(t["row"], t["col"]): t for t in grid["tiles"]}
NR, NC = grid["n_rows"], grid["n_cols"]
X0, Y0 = tiles[(0, 0)]["x_um"], tiles[(0, 0)]["y_um"]
SX, SY = grid["step_x_um"], grid["step_y_um"]
r_first, r_last = (int(v) for v in OPTS.get("rows", f"0-{NR - 1}").split("-"))
CHANNELS = len([c for c in ACQ["config"]["channels"] if c.get("enabled", True)])

TILES = OUT / "tiles"
RUNS = OUT / "runs"
TILES.mkdir(parents=True, exist_ok=True)
RUNS.mkdir(parents=True, exist_ok=True)
state_path = OUT / "progress.json"
state = json.loads(state_path.read_text()) if state_path.exists() else {"runs": [], "skipped": []}


def clear_faults():
    """Clear the focus axis's warning flags (an autofocus Limit Error leaves FE set)."""
    from zaber_motion.ascii import Connection                    # noqa: PLC0415
    try:
        with Connection.open_serial_port("COM3", direct=False) as conn:
            before = conn.generic_command("warnings", device=3, axis=1).data
            conn.generic_command("warnings clear", device=3, axis=1)
            after = conn.generic_command("warnings", device=3, axis=1).data
        return before, after
    except Exception as exc:                                     # noqa: BLE001
        return f"error: {exc}", None


def save():
    state_path.write_text(json.dumps(state, indent=1))


t_all = time.monotonic()
for row in range(r_first, r_last + 1):
    done_cols = {r["col"] for run in state["runs"] if run["row"] == row for r in run["records"]}
    skipped_cols = {s["col"] for s in state["skipped"] if s["row"] == row}
    c = 0
    while c < NC and (c in done_cols or c in skipped_cols):
        c += 1
    while c < NC:
        n = NC - c
        tag = f"r{row:03d}_c{c:03d}"
        run_dir = RUNS / tag
        if run_dir.exists():
            shutil.rmtree(run_dir)
        g = f"{X0 + c * SX:.3f},{Y0 + row * SY:.3f},{SX:.3f},{SY:.3f},{n},1"
        cfg = subprocess.run([PY, str(HERE / "zl_mda_config.py"), f"af={AF}", f"zref_mm={ZREF}", f"grid={g}"],
                             capture_output=True, text=True, timeout=300)
        if cfg.returncode != 0:
            print(f"{tag}: configuring the grid failed:\n{cfg.stdout[-800:]}\n{cfg.stderr[-1500:]}", flush=True)
            raise SystemExit(2)
        # Presets innermost - one autofocus per position, then every channel
        order = subprocess.run([PY, str(HERE / "zl_order.py")], capture_output=True, text=True, timeout=120)
        if order.returncode != 0:
            print(f"{tag}: dimension order:\n{order.stdout[-500:]}\n{order.stderr[-800:]}", flush=True)
            raise SystemExit(4)
        t_run = time.monotonic()
        run = subprocess.run([PY, str(HERE / "zl_mda_run.py"), str(run_dir), f"n={CHANNELS * n}",
                              f"timeout_s={TIMEOUT}", f"grid={X0},{Y0},{SX},{SY}", "close=1"],
                             capture_output=True, text=True, timeout=TIMEOUT + 300)
        rec_path = run_dir / "tiles" / "records.json"
        if not rec_path.exists():
            print(f"{tag}: no records ({run.returncode}):\n{run.stdout[-800:]}\n{run.stderr[-1500:]}", flush=True)
            raise SystemExit(3)
        res = json.loads(rec_path.read_text())
        recs = [r for r in res["records"] if r["row"] == row and c <= r["col"] < NC]
        for r in recs:
            src = run_dir / "tiles" / r["file"]
            if src.exists():
                shutil.move(str(src), str(TILES / r["file"]))
        cols = sorted({r["col"] for r in recs})
        complete = [k for k in cols if sum(1 for r in recs if r["col"] == k) == CHANNELS]
        entry = {"row": row, "col_start": c, "n": n, "seconds": res.get("seconds"),
                 "wall_s": time.monotonic() - t_run, "positions_done": len(complete),
                 "autofocus_runs": res.get("autofocus_runs"), "message": res.get("launcher_message", "")[:300],
                 "device_errors": res.get("device_errors", [])[:5], "records": recs}
        state["runs"].append(entry)
        if len(complete) == n:
            print(f"{tag}: {n} fields in {res.get('seconds') or 0:.1f} s", flush=True)
            save()
            break
        # stopped early: the next field after the last complete one is where the lock failed
        failed = c + len(complete)
        flags = clear_faults()
        state["skipped"].append({"row": row, "col": failed, "message": entry["message"],
                                 "flags_before_after": flags})
        save()
        print(f"{tag}: stopped after {len(complete)} of {n} fields ({res.get('seconds') or 0:.1f} s); "
              f"skipping r{row}c{failed}; flags {flags}", flush=True)
        c = failed + 1

# one records.json for the lot, as the single-run benchmark folders have
all_recs = [r for run in state["runs"] for r in run["records"]]
summary = {"software": "Zaber Launcher Multi-D Acquisition (one row segment per run; a field whose autofocus "
                       "faulted is skipped and the row restarted at the next field)",
           "grid": {"n_rows": NR, "n_cols": NC, "x0_um": X0, "y0_um": Y0, "step_x_um": SX, "step_y_um": SY},
           "rows": [r_first, r_last], "runs": len(state["runs"]),
           "seconds": sum(run["seconds"] or 0.0 for run in state["runs"]),
           "wall_s_this_call": time.monotonic() - t_all,
           "positions_done": len({(r["row"], r["col"]) for r in all_recs}),
           "skipped": state["skipped"],
           "run_list": [{k: v for k, v in run.items() if k != "records"} for run in state["runs"]],
           "records": all_recs}
(TILES / "records.json").write_text(json.dumps(summary, indent=1))
print(f"done: {summary['positions_done']} fields imaged, {len(state['skipped'])} skipped, {summary['runs']} runs, "
      f"{summary['seconds']:.0f} s of Launcher acquisition", flush=True)
