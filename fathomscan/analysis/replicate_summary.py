"""The replicate benchmark of 30 Sep 2026 (evening): three FathomScan runs of
area1 at release defaults (61b3fb2), scored against a fresh reference.

    python replicate_summary.py [tags=a,b,...] [truth=<json>] [drift=<json>] [out=<json>]

Per run: time to the last image and to stitched files, tiers, and the focus
error against benchmark/replicate/truth_rep_385.json (Brenner primary, own
score alongside; reference peaks at a stack edge counted, not dropped).
Pooled over runs: error by tier, per ARM - runs whose tags differ only in a
trailing number (ab_rel1, ab_rel2 ...) are one arm. Across runs: how far
apart an arm's runs put the same field. Drift: the 12 fields stacked again
after the reference. Writes analysis/replicate_summary.json (or out=).
The late-evening focus A/B: tags=ab_rel1,ab_dev1,ab_rel2,ab_dev2,ab_rel3,ab_dev3
truth=benchmark/replicate/truth_ab_385.json drift=.../truth_ab_drift_385.json.
"""
import glob
import json
import re
import statistics as st
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REF = HERE.parent / "benchmark" / "replicate"
ROOT = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
OPTS = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
TAGS = OPTS.get("tags", "rep1,rep2,rep3").split(",")
TRUTH = Path(OPTS.get("truth", REF / "truth_rep_385.json"))
DRIFT = Path(OPTS.get("drift", REF / "truth_rep_drift_385.json"))
OUT = Path(OPTS.get("out", HERE / "replicate_summary.json"))
DOF = 10.0
MIN_CONTRAST = {"brenner": 1.2, "fathomscan": 1.15}
truth = {(f["row"], f["col"]): f for f in json.loads(TRUTH.read_text())["fields"]}


def arm_of(tag):
    return re.sub(r"\d+$", "", tag)


def err(t, z, m):
    if t is None or t["contrast"][m] < MIN_CONTRAST[m]:
        return None
    return "edge" if t["edge"][m] else z - t["best"][m]


def stats(errs):
    e = [x for x in errs if isinstance(x, float)]
    a = sorted(abs(x) for x in e)
    out = {"n": len(a), "edge": sum(x == "edge" for x in errs)}
    if a:
        out.update(median=st.median(a), p90=a[int(.9 * (len(a) - 1))], max=a[-1],
                   signed_median=st.median(e), within_dof=sum(x <= DOF for x in a) / len(a))
    return out


def fmt(s):
    if not s["n"]:
        return "n 0"
    return (f"n {s['n']:3d} |dz| med {s['median']:4.1f} p90 {s['p90']:5.1f} "
            f"in DOF {100 * s['within_dof']:3.0f}%" + (f" (+{s['edge']} at edge)" if s["edge"] else ""))


runs, pooled = {}, {}
for tag in TAGS:
    folder = Path(glob.glob(str(ROOT / tag / "scans" / "scan_*" / "area1"))[0])
    acq = json.loads((folder / "acquisition.json").read_text())
    log = (ROOT / tag / "data" / "fathomscan.log").read_text(encoding="utf-8", errors="replace")
    m = re.search(r"total (?:(\d+) min )?(\d+) s from Start", log)
    to_files = (int(m.group(1) or 0) * 60 + int(m.group(2))) if m else None
    recs = {(r["row"], r["col"]): r for r in acq["records"] if r["channel"] == "385"}
    tiers = {}
    arm = pooled.setdefault(arm_of(tag), {})
    for r in recs.values():
        tiers[r["fine_focus_mode"]] = tiers.get(r["fine_focus_mode"], 0) + 1
        for mt in MIN_CONTRAST:
            e = err(truth.get((r["row"], r["col"])), r["actual_z_um"], mt)
            arm.setdefault(r["fine_focus_mode"], {}).setdefault(mt, []).append(e)
            arm.setdefault("all", {}).setdefault(mt, []).append(e)
    runs[tag] = {
        "folder": str(folder), "fields": len(recs), "scan_s": acq["summary"]["elapsed_s"],
        "start_to_files_s": to_files, "tiers": tiers,
        "laser_start": "laser seed not needed" not in log,
        **{mt: stats([err(truth.get(k), r["actual_z_um"], mt) for k, r in recs.items()])
           for mt in MIN_CONTRAST},
        "z": {f"{k[0]},{k[1]}": r["actual_z_um"] for k, r in recs.items()},
    }
    rr = runs[tag]
    print(f"{tag}: {rr['fields']} fields, scan {rr['scan_s']:.0f} s, files {to_files} s from Start, "
          f"{'laser' if rr['laser_start'] else 'image'} start, tiers {tiers}")
    print(f"   brenner {fmt(rr['brenner'])}\n   own     {fmt(rr['fathomscan'])}")

by_tier, spread = {}, {}
keys = sorted(truth)
for arm, tiers_d in pooled.items():
    tags = [t for t in TAGS if arm_of(t) == arm]
    print(f"\n{arm}: pooled over {len(tags)} run(s), by tier:")
    by_tier[arm] = {t: {mt: stats(v) for mt, v in d.items()} for t, d in tiers_d.items()}
    for t, d in sorted(by_tier[arm].items(), key=lambda kv: kv[0] == "all"):
        print(f"  {t:17s} brenner {fmt(d['brenner'])} | own {fmt(d['fathomscan'])}")
    if len(tags) > 1:
        spread[arm] = {f"{k[0]},{k[1]}": max(runs[t]["z"][f"{k[0]},{k[1]}"] for t in tags) -
                       min(runs[t]["z"][f"{k[0]},{k[1]}"] for t in tags) for k in keys}
        sp = sorted(spread[arm].values())
        print(f"  run-to-run height range per field ({len(tags)} runs): median {st.median(sp):.1f} um, "
              f"p90 {sp[int(.9 * (len(sp) - 1))]:.1f}, max {sp[-1]:.1f}")
    s = [runs[t]["scan_s"] for t in tags]
    f = [runs[t]["start_to_files_s"] for t in tags if runs[t]["start_to_files_s"] is not None]
    print(f"  scan time {min(s):.0f}-{max(s):.0f} s (mean {st.mean(s):.0f})"
          + (f", stitched files {min(f)}-{max(f)} s from Start" if f else ""))

drift = {}
dpath = DRIFT
if dpath.exists():
    for f in json.loads(dpath.read_text())["fields"]:
        t = truth[(f["row"], f["col"])]
        for mt in MIN_CONTRAST:
            if not (f["edge"][mt] or t["edge"][mt]) and min(f["contrast"][mt], t["contrast"][mt]) >= MIN_CONTRAST[mt]:
                drift.setdefault(mt, []).append(f["best"][mt] - t["best"][mt])
    for mt, d in drift.items():
        print(f"drift ({mt}), after minus during the reference, {len(d)} fields: "
              f"median {st.median(d):+.1f} um, range {min(d):+.1f} to {max(d):+.1f}")

OUT.write_text(json.dumps(
    {"truth": str(TRUTH), "runs": runs, "by_tier": by_tier, "spread_um": spread,
     "drift_um": drift}, indent=1))
