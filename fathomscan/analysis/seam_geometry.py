"""How far stage coordinates alone would misplace neighbouring fields.

Every adjacent pair of the example scan (385 nm, the nuclear stain) is
measured with FathomScan's own full-resolution pairwise correlation
(stitchcheck.measure_pair: high-passed, zero-padded, sub-pixel), which uses no
stage information. Against those measurements:
  nominal   - stage step / nominal pixel size, camera assumed square
  global    - the best single scale and rotation per axis (what calibration
              stores), so what is left is per-pair: stage repeatability
"""
import json, math, sys, statistics as st
from pathlib import Path
import numpy as np, tifffile
sys.path.insert(0, r"C:\Users\USER\FathomScan")
from fathomscan.stitchcheck import measure_pair, MIN_PEAK

SCAN = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\scan_20260929_160445\area1")
CH = "385"
acq = json.loads((SCAN / "acquisition.json").read_text())
recs = {(r["row"], r["col"]): r for r in acq["records"] if r["channel"] == CH}
img = {}
def tile(rc):
    if rc not in img:
        img[rc] = tifffile.imread(str(SCAN / recs[rc]["file"])).astype(np.float32)
    return img[rc]
h, w = tile((0, 0)).shape
nominal_upp = 3.45 * 2 / 4.0                       # sensor px x binning / objective
pairs = []
for (r, c), rec in sorted(recs.items()):
    for axis, nb in (("X", (r, c + 1)), ("Y", (r + 1, c))):
        if nb not in recs:
            continue
        a, b = rec, recs[nb]
        step = math.hypot(b["actual_x_um"] - a["actual_x_um"], b["actual_y_um"] - a["actual_y_um"])
        along, across, peak = measure_pair(tile((r, c)), tile(nb), axis)
        pairs.append(dict(axis=axis, a=[r, c], b=list(nb), step_um=step, along=along, across=across, peak=peak))
    if len(img) > 40:
        img.clear()
good = [p for p in pairs if p["peak"] >= MIN_PEAK]
print(f"{len(pairs)} pairs, {len(good)} with enough texture (peak >= {MIN_PEAK})")
out = {"nominal_upp": nominal_upp, "tile_px": [w, h], "pairs": pairs, "axes": {}}
for axis in ("X", "Y"):
    g = [p for p in good if p["axis"] == axis]
    if not g:
        continue
    upp = st.median(p["step_um"] / abs(p["along"]) for p in g)        # measured um/px
    rot = st.median(math.degrees(math.atan2(p["across"], abs(p["along"]))) for p in g)
    res = []
    for p in g:
        pred_along = p["step_um"] / upp
        pred_across = abs(p["along"]) * math.tan(math.radians(rot))
        d_al = (abs(p["along"]) - pred_along) * upp
        d_ac = (p["across"] - pred_across) * upp
        res.append(math.hypot(d_al, d_ac))
        p["resid_um"] = math.hypot(d_al, d_ac)
    nom = [abs(p["step_um"] / nominal_upp - abs(p["along"])) * nominal_upp for p in g]
    nom_rot = [abs(p["across"]) * nominal_upp for p in g]
    out["axes"][axis] = dict(n=len(g), upp=upp, rot_deg=rot, scale_vs_nominal=upp / nominal_upp,
                             resid_med_um=st.median(res), resid_p90_um=sorted(res)[int(.9 * (len(res) - 1))],
                             resid_max_um=max(res), nominal_err_med_um=st.median(math.hypot(a, b) for a, b in zip(nom, nom_rot)))
    print(axis, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in out["axes"][axis].items()})
Path("seam_geometry.json").write_text(json.dumps(out, indent=1))
