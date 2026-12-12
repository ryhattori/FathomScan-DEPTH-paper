"""fathomscan.uniformcal (the joint lamp + slide solve) on the 2 October uniform-slide frames.

    python uniformcal_check.py

Two independent sets, both defocused -800 um: flat_main (25 positions on a 2-mm
grid) and uniform_shift (6 places x half-frame pairs in X and Y). Each is solved
on its own; the profiles are then put through the same tissue checks as the
installed references (two 1 October scans neither was made from: the two tiles'
views of every overlap, and the row-seam brightness). Writes
<flat dir>/solved/uniformcal_check.json and the profiles as uc_<set>_4x_ch*.npy.
"""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, r"C:\Users\USER\FathomScan")
from fathomscan import uniformcal                                  # noqa: E402

ROOT = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\flat_2026-10-02")
REFS = Path(r"C:\Users\USER\Documents\FathomScan")
UPP = 1.6894
CH = ("385", "473", "568")
_src = (HERE / "uniform_shift_fit.py").read_text(encoding="utf-8").split("F_u = {ch:")[0]
_g = {"__file__": str(HERE / "uniform_shift_fit.py"), "__name__": "usf"}
exec(compile(_src, "uniform_shift_fit.py", "exec"), _g)


def shift_of(x, y, x0, y0):
    # this rig's stitch flags (invert_stitch_x False, invert_stitch_y True)
    return uniformcal.content_shift_px((x - x0, y - y0), (UPP, UPP), False, True)


def load_main(ch):
    idx = json.loads((ROOT / "flat_main" / "index.json").read_text())
    darks = {float(k): tifffile.imread(str(ROOT / "flat_main" / "frames" / v["file"])).astype(np.float32)
             for k, v in idx["darks"].items()}
    by = {}
    for r in idx["frames"]:
        if r["channel"] != ch:
            continue
        a = tifffile.imread(str(ROOT / "flat_main" / "frames" / r["file"])).astype(np.float32)
        d = (tifffile.imread(str(ROOT / "flat_main" / "frames" / r["dark_file"])).astype(np.float32)
             if "dark_file" in r else darks[float(r["exposure_us"])])
        by.setdefault(r["p"], {"x": r["x"], "y": r["y"], "f": []})["f"].append(a - d)
    x0 = np.mean([v["x"] for v in by.values()]); y0 = np.mean([v["y"] for v in by.values()])
    frames = [np.mean(v["f"], axis=0) for _, v in sorted(by.items())]
    shifts = [shift_of(v["x"], v["y"], x0, y0) for _, v in sorted(by.items())]
    times = [2.6 * p for p in sorted(by)]
    return frames, shifts, times


def load_shift(ch):
    idx = json.loads((ROOT / "uniform_shift" / "index.json").read_text())
    dark = np.load(str(REFS / "dark_reference_bin2.npz"))["offset"].astype(np.float32)
    by, order = {}, {}
    for n, r in enumerate(idx["frames"]):
        if r["channel"] != ch:
            continue
        a = tifffile.imread(str(ROOT / "uniform_shift" / "frames" / r["file"])).astype(np.float32)
        d = (tifffile.imread(str(ROOT / "uniform_shift" / "frames" / r["dark_file"])).astype(np.float32)
             if "dark_file" in r else dark)
        key = (r["field"], r["axis"], r["side"])
        by.setdefault(key, {"x": r["x"], "y": r["y"], "f": []})["f"].append(a - d)
        order.setdefault(key, []).append(n)
    x0 = np.mean([v["x"] for v in by.values()]); y0 = np.mean([v["y"] for v in by.values()])
    keys = sorted(by)
    frames = [np.mean(by[k]["f"], axis=0) for k in keys]
    shifts = [shift_of(by[k]["x"], by[k]["y"], x0, y0) for k in keys]
    times = [1.1 * float(np.mean(order[k])) / 3 for k in keys]
    return frames, shifts, times


dark_ref = np.load(str(REFS / "dark_reference_bin2.npz"))
report = {}
for name, loader in (("main", load_main), ("shift", load_shift)):
    for ch in CH:
        frames, shifts, times = loader(ch)
        out = uniformcal.calibrate(frames, shifts, times)
        P = out["profile"]
        np.save(str(ROOT / "solved" / f"uc_{name}_4x_ch{ch}.npy"), P)
        installed = np.load(str(REFS / f"flat_reference_4x_ch{ch}.npy"))
        rat = P / installed
        rat /= rat.mean()
        dark = (dark_ref["offset"] + dark_ref["rate"] * {"385": 4e-3, "473": 10e-3, "568": 20e-3}[ch]).astype(np.float32)
        tests = {tag: _g["scan_tests"](tag, ch, P, dark) for tag in ("e3_B1", "e3_D3")}
        report.setdefault(name, {})[ch] = {
            "frames": len(frames), "split_half_rms_pct": 100 * out["split_half_rms"],
            "residual_rms_pct": 100 * out["residual_rms"], "drift_pct_per_min": 100 * out["drift_per_min"],
            "vs_installed_rms_pct": float(100 * rat.std()),
            "tissue": {t: {k: v[k] for k in ("col_mean_pct", "row_mean_pct", "row_seam_brightness")}
                       for t, v in tests.items()}}
        b, d = tests["e3_B1"], tests["e3_D3"]
        print(f"{name:5s} {ch}: {len(frames)} frames; split-half {100 * out['split_half_rms']:.2f}%, residual "
              f"{100 * out['residual_rms']:.2f}%, drift {100 * out['drift_per_min']:+.2f}%/min; vs installed "
              f"{100 * rat.std():.2f}% rms | tissue col {b['col_mean_pct']:+.1f}/{d['col_mean_pct']:+.1f}  row "
              f"{b['row_mean_pct']:+.1f}/{d['row_mean_pct']:+.1f}  seam {b['row_seam_brightness']:.3f}/"
              f"{d['row_seam_brightness']:.3f}", flush=True)
(ROOT / "solved" / "uniformcal_check.json").write_text(json.dumps(report, indent=1))
