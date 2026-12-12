"""The tool benchmark, per run and per field, for Fig. 5, Extended Data and Supplementary Table 3.

    python benchmark_summary.py

For every run: which of the 114 fields it imaged, at what height (385 nm),
whether its autofocus failed there, the error against the z-stack ground
truth (best plane by the Brenner measure; FathomScan's own score alongside),
and its timing - Start to last image, to stitched files where the tool writes
them, and offline stitching in Fiji where that was measured. Writes
analysis/benchmark_summary.json (per run) and analysis/benchmark_errors.json
(per field).
"""
import glob
import json
import re
import statistics as st
from pathlib import Path

HERE = Path(__file__).resolve().parent
BENCH = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30")
GUI = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\benchmark_2026-09-30\fathomscan_runs")
DOF = 10.0
MIN_CONTRAST = {"brenner": 1.2, "fathomscan": 1.15}
truth = {(f["row"], f["col"]): f for f in
         json.loads((HERE.parent / "benchmark" / "truth_385.json").read_text())["fields"]}
GRID = sorted(truth)
FIJI_FROM = {BENCH / "micromanager_pair_off": BENCH / "micromanager_offset",
             BENCH / "micromanager_pair_on": BENCH / "micromanager_offset"}

RUNS = [
    # label, kind, where, software, focus, group
    ("FathomScan", "fs", "bench_default", "FathomScan",
     "image-based, predicted from neighbours; the laser seeds the first fields", "main"),
    ("Micro-Manager", "rec", BENCH / "micromanager_offset", "Micro-Manager 2.0.3, AcqEngJ",
     "HL04 full focus from 23.78 mm, then +377.3 um", "main"),
    # the improved condition: the same, plus a Pycro-Manager step that switches the laser
    # on for each autofocus and off before the exposures (mm_scan_offset.py laser_off=1).
    # The afternoon pair (mm_pair.sh) ran both conditions back to back, each after its own
    # fresh reference; the first laser-off run (15:03) reused the morning's offset.
    ("Micro-Manager, laser on (afternoon pair)", "rec", BENCH / "micromanager_pair_on",
     "Micro-Manager 2.0.3, AcqEngJ", "HL04 full focus from 23.78 mm, then + the offset measured just before",
     "main"),
    ("Micro-Manager, laser off", "rec", BENCH / "micromanager_pair_off", "Micro-Manager 2.0.3, AcqEngJ",
     "HL04 full focus from 23.78 mm, then + the offset measured just before; laser off during exposures",
     "main"),
    ("Micro-Manager, laser off (first run, 15:03)", "rec", BENCH / "micromanager_laseroff",
     "Micro-Manager 2.0.3, AcqEngJ", "HL04 full focus from 23.78 mm, then +377.3 um; laser off during exposures",
     "pair"),
    ("Zaber Launcher", "rec", BENCH / "zaberlauncher_surface", "Zaber Launcher 2026.7.29-1 Multi-D",
     "HL04 track once from 23.78 mm, then +377.3 um", "main"),
    ("Zaber Launcher, no autofocus", "rec", BENCH / "zaberlauncher_noaf", "Zaber Launcher 2026.7.29-1 Multi-D",
     "none: every field at the central field's in-focus height", "main"),
    ("Laser lock + offset, every field", "survey", HERE.parent / "benchmark" / "hl04" / "lock_survey_all.json",
     "the HL04 alone (survey)", "HL04 focus once from 23.78 mm at each field, then +377.3 um", "main"),
    ("FathomScan, laser only (tissue reference)", "fs", "bench_laser2",
     "FathomScan (laser every field, image focus off)", "HL04 referenced on the tissue", "tissue"),
    ("Micro-Manager (tissue reference)", "rec", BENCH / "micromanager", "Micro-Manager 2.0.3, AcqEngJ",
     "HL04 referenced on the tissue", "tissue"),
    ("Zaber Launcher (tissue reference)", "rec", BENCH / "zaberlauncher_refmode",
     "Zaber Launcher 2026.7.29-1 Multi-D", "HL04 referenced on the tissue; AF from the reference height", "tissue"),
    ("Zaber Launcher (tissue reference, from previous focus)", "rec", BENCH / "zaberlauncher",
     "Zaber Launcher 2026.7.29-1 Multi-D", "HL04 referenced on the tissue; AF from the previous height", "tissue"),
    ("FathomScan, laser only (stale reference)", "fs", "bench_laser",
     "FathomScan (laser every field, image focus off)", "HL04 reference left from an earlier slide", "tissue"),
]


def log_total(tag):
    p = GUI / tag / "data" / "fathomscan.log"
    if not p.exists():
        return None
    m = re.findall(r"total (?:(\d+) min )?(\d+) s from Start", p.read_text(encoding="utf-8", errors="replace"))
    return 60 * int(m[-1][0] or 0) + int(m[-1][1]) if m else None


def load(kind, where):
    """{(row, col): {"z": um, "failed": bool}}, seconds, af seconds list, extra."""
    if kind == "survey":
        d = json.loads(Path(where).read_text())
        fields = {tuple(q["field"]): {"z": q["image_um"], "failed": bool(q["error"])} for q in d["fields"]}
        return fields, None, [q["seconds"] for q in d["fields"]], {}
    if kind == "fs":
        hits = glob.glob(str(GUI / where / "scans" / "scan_*" / "area1" / "acquisition.json"))
        if not hits:
            return None
        acq = json.loads(Path(hits[0]).read_text())
        fields = {}
        for r in acq["records"]:
            if r["channel"] == "385":
                fields[(r["row"], r["col"])] = {"z": r["actual_z_um"],
                                                "failed": r.get("autofocus_ok") is False}
        return fields, acq["summary"]["elapsed_s"], [], {"stitched_s": log_total(where),
                                                         "aborted": acq["summary"].get("aborted")}
    tiles = Path(where) / "tiles"
    if not (tiles / "records.json").exists():
        return None
    d = json.loads((tiles / "records.json").read_text())
    zaber = "launcher_estimate" in d
    fields, afs = {}, []
    for r in d["records"]:
        if r["channel"] != "385":
            continue
        z = r["z"] if (zaber or r.get("z_af") is None) else r["z_af"]
        failed = (r.get("af_ok") is False)
        fields[(r["row"], r["col"])] = {"z": z, "failed": failed}
        if r.get("af_seconds") is not None:
            afs.append(r["af_seconds"])
    extra = {}
    fj = Path(where) / "fiji" / "fiji_timing.json"
    if fj.exists():
        extra["fiji_s"] = json.loads(fj.read_text())["total_inside_s"]
    elif Path(where) in FIJI_FROM:
        # Fiji could not finish these tiles on this PC (the disk filled, 2026-09-30
        # 15:56); the tiles are the same number and size as the laser-on run's, so
        # that run's Fiji time stands in, and says so.
        src = FIJI_FROM[Path(where)]
        extra["fiji_s"] = json.loads((src / "fiji" / "fiji_timing.json").read_text())["total_inside_s"]
        extra["fiji_from"] = src.name
    if zaber:
        extra["launcher_message"] = d.get("launcher_message", "")
    return fields, d["seconds"], afs, extra


summary, per_field = [], {}
for label, kind, where, software, focus, group in RUNS:
    got = load(kind, where)
    if got is None:
        print(f"{label}: no data yet")
        continue
    fields, seconds, afs, extra = got
    rows = []
    for rc in GRID:
        t = truth[rc]
        q = {"row": rc[0], "col": rc[1], "imaged": rc in fields}
        if rc in fields:
            q["z_um"] = fields[rc]["z"]
            q["failed"] = fields[rc]["failed"]
            for m in MIN_CONTRAST:
                good = (not t["edge"][m]) and t["contrast"][m] >= MIN_CONTRAST[m]
                q[f"error_{m}_um"] = (fields[rc]["z"] - t["best"][m]) if good else None
            q["error_um"] = q["error_brenner_um"]
        rows.append(q)
    per_field[label] = rows
    rec = {"label": label, "software": software, "focus": focus, "group": group,
           "fields": len(fields), "of": len(GRID), "completed": len(fields) >= len(GRID),
           "scan_s": seconds, "af_failures": sum(1 for q in rows if q.get("failed")), **extra}
    if afs:
        rec["af_median_s"] = st.median(afs)
    for m in MIN_CONTRAST:
        e = sorted(abs(q[f"error_{m}_um"]) for q in rows if q.get(f"error_{m}_um") is not None)
        if e:
            rec[m] = {"n": len(e), "abs_err": e, "median": st.median(e), "p90": e[int(0.9 * (len(e) - 1))],
                      "within_dof": sum(x <= DOF for x in e) / len(e)}
    summary.append(rec)
    b = rec.get("brenner", {})
    print(f"{label:52s} {rec['fields']:3d}/114  {seconds or 0:6.0f} s  "
          f"stitched {rec.get('stitched_s') or '-'}  fiji {rec.get('fiji_s') and round(rec['fiji_s'])}  "
          f"|dz| median {b.get('median', float('nan')):6.1f}  in DOF {100 * b.get('within_dof', 0):3.0f}%  "
          f"AF fails {rec['af_failures']}  AF median {rec.get('af_median_s', float('nan')):.2f} s")
(HERE / "benchmark_summary.json").write_text(json.dumps(summary, indent=1))
(HERE / "benchmark_errors.json").write_text(json.dumps(per_field, indent=1))
