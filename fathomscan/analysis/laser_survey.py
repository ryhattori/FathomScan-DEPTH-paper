"""The HL04 as a reflection autofocus, at every field of the benchmark region.

    python laser_survey.py

Reads benchmark/hl04/lock_survey_all.json (experiments/laser_offset_check.py:
at each field, focus to 23.78 mm, below the reflection, one 'focus once',
then lock + the offset measured at the central field), and the z-stack
ground truth. Per field: whether the lock held, the lock height, the
distance from the lock to the tissue's best plane (Brenner), and the error of
lock + fixed offset. Writes analysis/laser_survey.json.
"""
import json
import statistics as st
from pathlib import Path

HERE = Path(__file__).resolve().parent
B = HERE.parent / "benchmark"
DOF = 10.0
survey = json.loads((B / "hl04" / "lock_survey_all.json").read_text())
truth = {(f["row"], f["col"]): f for f in json.loads((B / "truth_385.json").read_text())["fields"]}

fields = []
for f in survey["fields"]:
    rc = tuple(f["field"])
    t = truth[rc]
    ok_truth = (not t["edge"]["brenner"]) and t["contrast"]["brenner"] >= 1.2
    fields.append({"row": rc[0], "col": rc[1], "locked": not f["error"], "lock_um": f["lock_um"],
                   "seconds": f["seconds"], "truth_um": t["best"]["brenner"] if ok_truth else None,
                   "lock_to_tissue_um": (t["best"]["brenner"] - f["lock_um"]) if ok_truth else None,
                   "error_um": f["dz_um"] if ok_truth else None})
locked = [f for f in fields if f["locked"]]
scored = [f for f in locked if f["error_um"] is not None]
err = sorted(abs(f["error_um"]) for f in scored)
dist = [f["lock_to_tissue_um"] for f in scored]
summary = {
    "fields": len(fields), "locked": len(locked), "failed": [(f["row"], f["col"]) for f in fields if not f["locked"]],
    "offset_um": survey["offset_um"], "start_um": survey["start_um"],
    "scored": len(scored), "abs_err_median_um": st.median(err), "abs_err_p90_um": err[int(0.9 * (len(err) - 1))],
    "within_dof": sum(e <= DOF for e in err) / len(err),
    "lock_to_tissue_median_um": st.median(dist), "lock_to_tissue_range_um": [min(dist), max(dist)],
    "lock_to_tissue_sd_um": st.pstdev(dist),
    "lock_seconds_median": st.median(f["seconds"] for f in locked),
}
(HERE / "laser_survey.json").write_text(json.dumps({"summary": summary, "fields": fields}, indent=1))
for k, v in summary.items():
    print(f"{k:28s} {v}")
