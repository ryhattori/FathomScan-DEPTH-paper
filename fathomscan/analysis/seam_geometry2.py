"""Second pass over seam_geometry.json: drop gross false matches, then fit.

A pair is kept when its measured displacement is within 150 um of the stage
step at the measured X scale - a gate two orders wider than the residuals it
is meant to reveal, so it removes correlation failures (hundreds of um off)
without shaping what is left.
"""
import json, math, statistics as st
from pathlib import Path
d = json.loads(Path("seam_geometry.json").read_text())
pairs = d["pairs"]
UPP0 = 1.69          # to gate only; the fit below re-measures the scale
GATE = 150.0
out = {"axes": {}, "gate_um": GATE}
for axis in ("X", "Y"):
    allp = [p for p in pairs if p["axis"] == axis]
    tex = [p for p in allp if p["peak"] >= 0.1]
    kept = [p for p in tex if abs(abs(p["along"]) * UPP0 - p["step_um"]) < GATE and abs(p["across"]) * UPP0 < GATE]
    upp = st.median(p["step_um"] / abs(p["along"]) for p in kept)
    rot = st.median(math.degrees(math.atan2(p["across"], abs(p["along"]))) for p in kept)
    res, nom = [], []
    for p in kept:
        d_al = (abs(p["along"]) - p["step_um"] / upp) * upp
        d_ac = (p["across"] - abs(p["along"]) * math.tan(math.radians(rot))) * upp
        res.append(math.hypot(d_al, d_ac))
        n_al = (abs(p["along"]) - p["step_um"] / d["nominal_upp"]) * d["nominal_upp"]
        n_ac = p["across"] * d["nominal_upp"]
        nom.append(math.hypot(n_al, n_ac))
    res.sort(); nom.sort()
    out["axes"][axis] = dict(pairs=len(allp), textured=len(tex), kept=len(kept), upp=upp, rot_deg=rot,
                             scale_vs_nominal=upp / d["nominal_upp"],
                             resid_um=res, nominal_err_um=nom,
                             resid_med=st.median(res), resid_p90=res[int(.9 * (len(res) - 1))], resid_max=res[-1],
                             nominal_med=st.median(nom))
    a = out["axes"][axis]
    print(f"{axis}: {a['kept']}/{a['textured']} textured pairs kept ({a['pairs']} in all); "
          f"{upp:.4f} um/px ({100*(upp/d['nominal_upp']-1):+.2f}% vs nominal), rotation {rot:+.3f} deg; "
          f"per-pair residual median {a['resid_med']:.2f} um, p90 {a['resid_p90']:.2f}, max {a['resid_max']:.2f}; "
          f"nominal-geometry error median {a['nominal_med']:.1f} um")
Path("seam_geometry_fit.json").write_text(json.dumps(out, indent=1))
