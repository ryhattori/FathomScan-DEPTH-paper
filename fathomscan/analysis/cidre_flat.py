"""CIDRE against FathomScan's illumination references, on the seams of the held-out scans of basic_flat.py (13 Nov 2026).

    <fsbench-venv>/python cidre_flat.py

CIDRE (Smith et al., Nat. Methods 2015) estimates a gain v and a zero-light surface z retrospectively from a scan's
tiles. Its ImageJ plugin (experiments/cidre/README.md: compiled from source, one line fixed) is fitted with its defaults
on each scan's own 108 tiles per channel, (a) as scanned, and (b) with FathomScan's dark frame subtracted first (as
BaSiC's main row in basic_flat.py). Tiles are corrected as the plugin does, (I - z) / v, and scored exactly as in
basic_flat.py (every column and row seam: median log ratio of the two fields' views of the same tissue).
Writes analysis/cidre_flat.json.
"""
import json
import subprocess
import time
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
src = (HERE / "basic_flat.py").read_text(encoding="utf-8")
exec(src[src.index("import json"):src.index("dark_ref = np.load")])          # its paths, scan_tests and rms_ci
FIJI = Path(r"C:\Users\USER\Downloads\benchmark-tools\fiji\Fiji")
JAVA = FIJI / "java" / "win64" / "zulu21.42.19-ca-jdk21.0.7-win_x64" / "bin" / "java.exe"
CP = f"{FIJI / 'jars' / 'ij-1.54p.jar'};C:\FathomScan-tmp\cidre\patched"
WORK = Path(r"C:\FathomScan-tmp\cidre")


def fit(folder, mask, dest):
    if not (dest / "cidre_model_v.csv").exists():
        p = subprocess.run([str(JAVA), "-cp", CP, "CidreRun", str(folder), mask, str(dest)], capture_output=True, text=True)
        (dest.parent / (dest.name + ".log")).write_text(p.stdout + "\n--- stderr ---\n" + p.stderr)
        if p.returncode:
            raise SystemExit(f"CIDRE failed on {dest.name}: see its log")
    v = np.loadtxt(str(dest / "cidre_model_v.csv"), delimiter=",", dtype=np.float32)
    z = np.loadtxt(str(dest / "cidre_model_z.csv"), delimiter=",", dtype=np.float32)
    line = [l for l in (dest.parent / (dest.name + ".log")).read_text().splitlines() if l.startswith("CIDRERUN")][-1]
    return v, z, line


dark_ref = np.load(str(REFS / "dark_reference_bin2.npz"))
out = {"scans": {}, "fit": {}}
for tag in ("e3_B1", "e3_D3"):
    S = next((RUNS / tag / "scans").glob("scan_*/area1"))
    names = sorted(p.name for p in S.glob("r*_c*_ch385.tif"))
    for ch in CH:
        dark = (dark_ref["offset"] + dark_ref["rate"] * EXP[ch]).astype(np.float32)
        sub = WORK / "tiles" / f"{tag}_{ch}_darksub"
        if not sub.exists():
            sub.mkdir(parents=True)
            for n in names:
                n = n.replace("_ch385", f"_ch{ch}")
                t = tifffile.imread(str(S / n)).astype(np.float32) - dark
                tifffile.imwrite(str(sub / n), np.clip(np.rint(t), 0, 65535).astype(np.uint16))
        t0 = time.perf_counter()
        v1, z1, l1 = fit(S, f"r*_c*_ch{ch}.tif", WORK / "models" / f"{tag}_{ch}_raw")
        v2, z2, l2 = fit(sub, f"r*_c*_ch{ch}.tif", WORK / "models" / f"{tag}_{ch}_darksub")
        out["fit"][f"{tag}_{ch}"] = {"raw": l1, "darksub": l2, "v_corner_min": [float(v1.min() / v1.max()), float(v2.min() / v2.max())],
                                     "z_median": [float(np.median(z1)), float(np.median(z2))]}
        rows = {"none": scan_tests(S, ch, np.ones((H, W), np.float32), dark),
                "cidre": scan_tests(S, ch, v1 / v1.mean(), z1),
                "cidre_darksub": scan_tests(S, ch, v2 / v2.mean(), dark + z2)}
        out["scans"].setdefault(tag, {})[ch] = rows
        print(f"{tag} {ch}: " + " | ".join(f"{n}: col {r['col_mean_pct']:+.1f} row {r['row_mean_pct']:+.1f} "
                                            f"rms {r['col_rms_pct']:.1f}/{r['row_rms_pct']:.1f}" for n, r in rows.items()),
              f"({time.perf_counter() - t0:.0f} s)", flush=True)
out["rms_ci"] = {}
for name in ("none", "cidre", "cidre_darksub"):
    out["rms_ci"][name] = {ch: rms_ci([out["scans"][t][ch][name] for t in out["scans"]]) for ch in CH}
    print(name, {ch: [round(v, 1) for v in out["rms_ci"][name][ch]] for ch in CH})
(HERE / "cidre_flat.json").write_text(json.dumps(out, indent=1))
print("wrote cidre_flat.json")
