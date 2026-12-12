"""Five ways to place the fields of one scan, scored on the same seams (4 October 2026).

    python seam_methods_same_scan.py

All against the seam-straddling frames taken right after reg_1 (seam_ref_reg_1/seam_truth.json,
truth_px per seam), so every row is the same 285 seams of the same scan:
  nominal      stage positions at the objective's nominal scale (4x, 1.725 um per pixel), no rotation
  stored       the calibration stored when the objective was installed (28 Sep: fov_scale 0.97977,
               Y ratio 0.99968, angle -0.06 deg)
  lattice      the calibration recalibrated from every seam (30 Sep: 0.97937, 0.99979, -0.084 deg) -
               the stage lattice FathomScan starts from (= seam_truth.py's stage_err_um, checked)
  fiji         Fiji's Grid/Collection registration of the same tiles (fiji_register_only.py)
  seams        FathomScan, every field placed by its seams during the scan (seam_placed_score.py)
  ashlar       ASHLAR's EdgeAligner on the same tiles (experiments/ashlar_register.py), if run
  mist         MIST's global positions for the same tiles (experiments/mist_register.py), if run
  bigstitcher  BigStitcher's registered layout (experiments/bigstitcher_register.py), if run
Writes analysis/seam_methods_same_scan.json.
"""
import json
import re
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

HERE = Path(__file__).resolve().parent
H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
A = next((H / "fathomscan_runs" / "reg_1" / "scans").glob("scan_*/area1"))
T = json.loads((H / "seam_ref_reg_1" / "seam_truth.json").read_text())
UPP = T["um_per_px"]
SENSE = T["rotation_sense"]
CAL = {"nominal": (1.0, 1.0, 0.0),
       "stored": (0.9797725602867254, 0.9996788169287775, -0.06),
       "lattice": (0.9793700937053026, 0.9997892694355531, -0.084)}


def read_layout(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)(?:, [-\d.eE]+)?\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = np.array([float(m.group(4)), float(m.group(3))])
    return out


def rotmap(deg):
    if deg == 0:
        return np.eye(2)
    img = np.zeros((401, 401), np.float32)
    img[200, 300] = 1.0
    cy, cx = ndi.center_of_mass(ndi.rotate(img, 50 * deg, reshape=False, order=1))
    a = np.arctan2(cy - 200, cx - 200) / 50
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, s], [-s, c]])


lat = read_layout(A / "TileConfiguration_ch385.txt")          # (y, x) px at the recalibrated scale
fiji = read_layout(A / "TileConfiguration_385.registered.txt")
placed = {(tuple(r["a"]), tuple(r["b"])): r for r in
          json.loads((HERE / "seam_placed_reg_1.json").read_text())["seams"]}
s_cal, r_cal, _ = CAL["lattice"]
rot = {k: rotmap(SENSE * v[2]) for k, v in CAL.items()}



def read_mist(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.search(r"file: r(\d+)_c(\d+)_ch\d+\.tif;.*position: \(([-\d.eE]+), ([-\d.eE]+)\)", line)
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = np.array([float(m.group(4)), float(m.group(3))])
    return out


extra = {}
if (A / "ashlar_positions.json").exists():
    extra["ashlar"] = {tuple(int(q) for q in k.split(",")): np.array(v) for k, v in
                       json.loads((A / "ashlar_positions.json").read_text())["positions_yx_px"].items()}
mist_p = next(A.glob("mist/*global-positions-0.txt"), None)
if mist_p:
    extra["mist"] = read_mist(mist_p)
if (A / "TileConfiguration_bigstitcher.txt").exists():
    extra["bigstitcher"] = read_layout(A / "TileConfiguration_bigstitcher.txt")
rows = {k: [] for k in ("nominal", "stored", "lattice", "fiji", "seams", *extra)}
check = []
for s in T["seams"]:
    if "truth_px" not in s:
        continue
    a, b = tuple(s["a"]), tuple(s["b"])
    t = np.array(s["truth_px"])
    step = lat[b] - lat[a]                                     # (dy, dx), recalibrated px
    for k, (sm, rm, _deg) in CAL.items():
        step_m = np.array([step[0] * (s_cal * r_cal) / (sm * rm), step[1] * s_cal / sm])
        e = (step_m - rot[k] @ t) * UPP
        rows[k].append((s["kind"], float(np.hypot(*e))))
        if k == "lattice":
            check.append(float(np.hypot(*(e - np.array(s["stage_err_um"])))))
    if a in fiji and b in fiji:
        rows["fiji"].append((s["kind"], float(np.hypot(*(((fiji[b] - fiji[a]) - t) * UPP)))))
    for name, lay in extra.items():
        if a in lay and b in lay:
            rows[name].append((s["kind"], float(np.hypot(*(((lay[b] - lay[a]) - t) * UPP)))))
    if (a, b) in placed:
        rows["seams"].append((s["kind"], float(np.hypot(*placed[(a, b)]["placed_err_um"]))))
print(f"lattice row reproduces seam_truth.py's stage error to {max(check):.4f} um (max)")
out = {"truth": str(H / "seam_ref_reg_1" / "seam_truth.json"), "methods": {}}
for k, v in rows.items():
    e = np.array([x[1] for x in v])
    kinds = [x[0] for x in v]
    summ = {"n": len(e), "median_um": float(np.median(e)), "p90_um": float(np.percentile(e, 90))}
    for kind in ("x", "y"):
        ek = np.array([x[1] for x in v if x[0] == kind])
        summ[f"median_{kind}_um"] = float(np.median(ek))
    out["methods"][k] = {"errors_um": e.tolist(), "kinds": kinds, "summary": summ}
    print(f"{k:8s} n {summ['n']:3d}  median {summ['median_um']:6.2f} um  p90 {summ['p90_um']:6.2f}  "
          f"X {summ['median_x_um']:.2f}  Y {summ['median_y_um']:.2f}")
(HERE / "seam_methods_same_scan.json").write_text(json.dumps(out, indent=1))
