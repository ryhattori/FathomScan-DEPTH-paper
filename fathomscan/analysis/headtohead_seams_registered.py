"""Put the scan placed by its seams into the head-to-head's seam panel (3 October 2026, evening).

    python headtohead_seams_registered.py

headtohead_seams.json scored FathomScan on fs_4 (code 6dafa9d: fields at their calibrated stage
positions). reg_1 is the same slide, grid and settings with every field placed by its seams
(seamwarp.measure_rigid / solve_positions, streamed); seam_truth.py scored its delivered image against
its own seam-straddling frames, taken right after it (seam_ref_reg_1/seam_truth.json). The
afternoon's frames (seam_ref/, taken for fs_4) no longer matched the tissue nine hours later - the
sections drift on this slide, and the control frames (true difference 0) read up to 2.6 um against
reg_1's image while its own tiles reproduce rigidly (scratchpad self_controls.py).
This makes reg_1 the "FathomScan" entry and keeps fs_4 as "FathomScan, stage lattice (fs_4)".
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REF = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03\seam_ref_reg_1")
p = HERE / "headtohead_seams.json"
out = json.loads(p.read_text())
if "FathomScan, stage lattice (fs_4)" not in out:
    out["FathomScan, stage lattice (fs_4)"] = out["FathomScan"]
d = json.loads((REF / "seam_truth.json").read_text())
errs = [((s["fathomscan_err_um"][0] ** 2 + s["fathomscan_err_um"][1] ** 2) ** 0.5, s["kind"])
        for s in d["seams"] if "fathomscan_err_um" in s]
out["FathomScan"] = {"seams": len(d["seams"]), "scored": len(errs), "errors_um": [e for e, _ in errs],
                     "kinds": [k for _, k in errs], "summary": d["summary"].get("fathomscan_err_um"),
                     "truth_file": "seam_ref_reg_1/seam_truth.json", "run": "reg_1 (fields placed by their seams)"}
p.write_text(json.dumps(out, indent=1))
for tool, v in out.items():
    s = v["summary"] or {}
    print(f"{tool:34s} scored {v['scored']:3d}/{v['seams']:3d} seams, median {s.get('median_um', float('nan')):.2f} um, "
          f"p90 {s.get('p90_um', float('nan')):.2f} um")
