"""FathomScan's focus error, split by the tier that set each field.

    python tier_errors.py [truth=<json>] [root=<runs dir>] [out=<json>] [run_tag ...]

Defaults: the morning benchmark (benchmark/truth_385.json, run bench_default).
Reads each run's acquisition.json (fine_focus_mode per field: seeded, learn,
bracket, verify, verify+escalated, trust, empty) and scores the imaged height
against the reference z-stacks, by the Brenner measure and by FathomScan's
own score, with the same contrast and edge rules as benchmark_summary.py.
A field whose reference peak sits at the edge of its stack is counted in
"edge" rather than silently dropped. Writes analysis/tier_errors.json (or out=).
"""
import glob
import json
import statistics as st
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARGS = [a for a in sys.argv[1:] if "=" not in a]
OPTS = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
TRUTH = Path(OPTS.get("truth", HERE.parent / "benchmark" / "truth_385.json"))
GUI = Path(OPTS.get("root", r"E:\Ryoma\FathomScan-data\from_C_ZaberScope"
                            r"\benchmark_2026-09-30\fathomscan_runs"))
OUT = Path(OPTS.get("out", HERE / "tier_errors.json"))
DOF = 10.0
MIN_CONTRAST = {"brenner": 1.2, "fathomscan": 1.15}
truth = {(f["row"], f["col"]): f for f in json.loads(TRUTH.read_text())["fields"]}


def stats(e):
    a = sorted(abs(x) for x in e)
    if not a:
        return {"n": 0}
    return {"n": len(a), "median": st.median(a), "p90": a[int(.9 * (len(a) - 1))],
            "max": a[-1], "signed_median": st.median(e),
            "within_dof": sum(x <= DOF for x in a) / len(a)}


def run(tag):
    path = Path(glob.glob(str(GUI / tag / "scans" / "scan_*" / "area1" / "acquisition.json"))[0])
    acq = json.loads(path.read_text())
    recs = [r for r in acq["records"] if r["channel"] == "385"]
    fields, by = [], {}
    for r in recs:
        t = truth.get((r["row"], r["col"]))
        f = {"row": r["row"], "col": r["col"], "tier": r["fine_focus_mode"],
             "z": r["actual_z_um"], "detail": r["fine_focus_detail"]}
        for m in MIN_CONTRAST:
            if t is None or t["contrast"][m] < MIN_CONTRAST[m]:
                f[m] = None                           # no usable reference here
            elif t["edge"][m]:
                f[m] = "edge"                         # reference peak outside the stack
            else:
                f[m] = r["actual_z_um"] - t["best"][m]
        fields.append(f)
    tiers = sorted({f["tier"] for f in fields}) + ["all"]
    for tier in tiers:
        sel = [f for f in fields if tier == "all" or f["tier"] == tier]
        by[tier] = {"fields": len(sel)}
        for m in MIN_CONTRAST:
            by[tier][m] = stats([f[m] for f in sel if isinstance(f[m], float)])
            by[tier][m]["edge"] = sum(f[m] == "edge" for f in sel)
    return {"acquisition": str(path), "summary": acq["summary"], "tiers": by, "fields": fields}


out = {"truth": str(TRUTH)}
for tag in ARGS or ["bench_default"]:
    out[tag] = run(tag)
    print(f"== {tag}  ({out[tag]['summary']['elapsed_s']:.0f} s, {out[tag]['summary']['n_tiles']} fields)")
    for tier, b in out[tag]["tiers"].items():
        line = f"  {tier:17s} {b['fields']:3d} fields"
        for m in MIN_CONTRAST:
            s = b[m]
            if s["n"]:
                line += (f" | {m}: n {s['n']:3d} |dz| med {s['median']:5.1f} p90 {s['p90']:5.1f}"
                         f" signed {s['signed_median']:+5.1f} in DOF {100 * s['within_dof']:3.0f}%"
                         + (f" edge {s['edge']}" if s["edge"] else ""))
        print(line)
OUT.write_text(json.dumps(out, indent=1))
