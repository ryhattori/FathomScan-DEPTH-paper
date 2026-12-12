"""BaSiC against FathomScan's illumination references, on the seams of held-out scans (4 October 2026).

    <fsbench-venv>/python basic_flat.py

BaSiC (Peng et al., Nat. Commun. 2017; basicpy) estimates a flat field (and optionally a dark field)
retrospectively from the tiles of a scan. It is fitted here on each scan's own 108 tiles per channel
(e3_B1 and e3_D3, 1 October; neither was used for any of FathomScan's references), with its default
parameters, and scored exactly as FathomScan's references were (uniform_shift_fit.scan_tests): for every
column and row seam, the median log ratio of the two fields' views of the same tissue in the overlap,
after dark subtraction and division by the profile; mean and r.m.s. over seams, in percent.

Rows scored: no correction; FathomScan's current references (uniform slide, corrected in focus on the
specimen, 3 October; Documents/FathomScan/flat_reference_4x_ch*.npy); BaSiC flat field with FathomScan's
dark frame; BaSiC flat and dark fields; BaSiC flat field with its smoothness autotuned (basicpy autotune). The specimen-based and uniform-slide references of 2 October are
rescored from their kept files (checked against uniform_shift_fit.json). Every seam's step is kept, and
the r.m.s. carries a 95% bootstrap CI over seams. Writes analysis/basic_flat.json.
"""
import json
import re
import time
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage
from basicpy import BaSiC

HERE = Path(__file__).resolve().parent
RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
REFS = Path(r"C:\Users\USER\Documents\FathomScan")
FIT = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\flat_2026-10-02\solved\uniform_shift_fit.json")
H, W = 1500, 2048
CH = ("385", "473", "568")
EXP = {"385": 4e-3, "473": 10e-3, "568": 20e-3}


def positions(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))
    return out


def expand(ref):
    yi = np.clip((np.arange(H) * ref.shape[0]) // H, 0, ref.shape[0] - 1)
    xi = np.clip((np.arange(W) * ref.shape[1]) // W, 0, ref.shape[1] - 1)
    up = ndimage.uniform_filter(ref[np.ix_(yi, xi)].astype(np.float64), 3, mode="nearest")
    return (up / up.mean()).astype(np.float32)


def scan_tests(S, ch, P, dark):
    """As uniform_shift_fit.scan_tests (column and row seams only)."""
    pos = positions(S / "TileConfiguration_ch385.txt")
    cache = {}

    def tile(k):
        if k not in cache:
            cache[k] = (tifffile.imread(str(S / f"r{k[0]:03d}_c{k[1]:03d}_ch{ch}.tif")).astype(np.float32) - dark) / P
        return cache[k]
    res = {"x": [], "y": []}
    for (r, c), (px, py) in sorted(pos.items()):
        for axis, nb in (("x", (r, c + 1)), ("y", (r + 1, c))):
            if nb not in pos:
                continue
            dx, dy = int(round(pos[nb][0] - px)), int(round(pos[nb][1] - py))
            ya, yb, xa, xb = max(0, dy), min(H, dy + H), max(0, dx), min(W, dx + W)
            a = ndimage.uniform_filter(tile((r, c))[ya:yb, xa:xb][8:-8, 8:-8], 9)
            b = ndimage.uniform_filter(tile(nb)[ya - dy:yb - dy, xa - dx:xb - dx][8:-8, 8:-8], 9)
            ok = (a > np.percentile(a, 40)) & (b > np.percentile(b, 40)) & (a > 0) & (b > 0)
            if ok.sum() > 2000:
                res[axis].append(float(np.median(np.log(a[ok] / b[ok]))))
    return {"col_mean_pct": 100 * float(np.mean(res["x"])), "row_mean_pct": 100 * float(np.mean(res["y"])),
            "col_rms_pct": 100 * float(np.sqrt(np.mean(np.square(res["x"])))),
            "row_rms_pct": 100 * float(np.sqrt(np.mean(np.square(res["y"])))), "n": [len(res["x"]), len(res["y"])],
            "col_pct": [100 * v for v in res["x"]], "row_pct": [100 * v for v in res["y"]]}


def rms_ci(rows, n=4000, seed=0):
    """r.m.s. step over all seams of each scan (columns and rows together), averaged over the scans, with a
    95% bootstrap CI resampling seams within each scan."""
    rng = np.random.default_rng(seed)
    per = [np.array(r["col_pct"] + r["row_pct"]) for r in rows]
    est = float(np.mean([np.sqrt(np.mean(v ** 2)) for v in per]))
    boots = [np.mean([np.sqrt(np.mean(rng.choice(v, v.size) ** 2)) for v in per]) for _ in range(n)]
    return est, float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


dark_ref = np.load(str(REFS / "dark_reference_bin2.npz"))
current = {ch: expand(np.load(str(REFS / f"flat_reference_4x_ch{ch}.npy"))) for ch in CH}
# the references of 2 October, from their kept files: the specimen-based walk (installed until that
# morning) and the uniform slide's (before its tilt fix and the in-focus correction)
specimen = {ch: expand(np.load(str(REFS / f"flat_reference_4x_ch{ch}.npy.walk-20260929"))) for ch in CH}
uniform = {ch: expand(np.load(str(FIT.parent / f"flat_uniform_4x_ch{ch}.npy"))) for ch in CH}
prev = json.loads(FIT.read_text())["scans"]
out = {"scans": {}, "fit_s": {}}
for tag in ("e3_B1", "e3_D3"):
    S = next((RUNS / tag / "scans").glob("scan_*/area1"))
    names = sorted(p.name for p in S.glob("r*_c*_ch385.tif"))
    for ch in CH:
        dark = (dark_ref["offset"] + dark_ref["rate"] * EXP[ch]).astype(np.float32)
        stack = np.stack([tifffile.imread(str(S / n.replace("_ch385", f"_ch{ch}"))) for n in names]).astype(np.float32)
        t = time.perf_counter()
        b1 = BaSiC(get_darkfield=False)
        b1.fit(stack - dark)
        b2 = BaSiC(get_darkfield=True)
        b2.fit(stack)
        b3 = BaSiC(get_darkfield=False)
        b3.autotune(stack - dark)
        b3.fit(stack - dark)
        flat3 = np.asarray(b3.flatfield, np.float32)
        out.setdefault("autotuned_smoothness", {})[f"{tag}_{ch}"] = float(b3.smoothness_flatfield)
        out["fit_s"][f"{tag}_{ch}"] = time.perf_counter() - t
        flat1 = np.asarray(b1.flatfield, np.float32)
        flat2 = np.asarray(b2.flatfield, np.float32)
        dark2 = np.asarray(b2.darkfield, np.float32)
        rows = {"none": scan_tests(S, ch, np.ones((H, W), np.float32), dark),
                "current": scan_tests(S, ch, current[ch], dark),
                "basic_flat": scan_tests(S, ch, flat1 / flat1.mean(), dark),
                "basic_flat_dark": scan_tests(S, ch, flat2 / flat2.mean(), dark2),
                "basic_autotuned": scan_tests(S, ch, flat3 / flat3.mean(), dark),
                "specimen (2 Oct)": scan_tests(S, ch, specimen[ch], dark),
                "uniform (2 Oct)": scan_tests(S, ch, uniform[ch], dark)}
        for name, key in (("specimen (2 Oct)", "stored"), ("uniform (2 Oct)", "uniform")):
            print(f"  check {name}: row {rows[name]['row_mean_pct']:+.2f} vs stored {prev[tag][ch][key]['row_mean_pct']:+.2f}, "
                  f"col {rows[name]['col_mean_pct']:+.2f} vs {prev[tag][ch][key]['col_mean_pct']:+.2f}", flush=True)
        out["scans"].setdefault(tag, {})[ch] = rows
        print(f"{tag} {ch}: " + " | ".join(f"{n}: col {r['col_mean_pct']:+.1f} row {r['row_mean_pct']:+.1f}"
                                            for n, r in rows.items()), flush=True)
out["rms_ci"] = {}
for name in out["scans"]["e3_B1"]["385"]:
    out["rms_ci"][name] = {ch: rms_ci([out["scans"][t][ch][name] for t in out["scans"]]) for ch in CH}
    print(name, {ch: [round(v, 1) for v in out["rms_ci"][name][ch]] for ch in CH})
(HERE / "basic_flat.json").write_text(json.dumps(out, indent=1))
print("wrote basic_flat.json")
