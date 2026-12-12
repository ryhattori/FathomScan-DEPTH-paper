"""The 4x lamp profile from the uniform slide, against the stored references.

    python uniform_flat.py [out dir]

Frames: experiments/uniform_capture.py on 2 October 2026, 25 defocused (-800
um) positions on the slide's bright plateau (stage X 40.5-48.5 mm, Y 46.5-54.5
mm), 2 repeats; 385 at 2 ms, 473 at 1.2 ms (about 22,000 counts), 568 at 200 ms
with each frame's own lamps-off frame subtracted (the slide phosphoresces: the
frame after a 568 exposure reads ~1,260 counts more over the slide than over
empty stage). Stray light (lamp on, nothing in the field) from three empty
positions is subtracted per channel (1% of the signal at 385, 0.1% at 473, 40%
at 568).

The slide is not perfectly uniform (about +/-8% across the plateau), so each
frame is modelled as F(pixel) x S(stage position of that pixel), S a smooth
quadratic in log over the plateau: the lamp stays put in the frame while the
slide moves under it. Alternating median-of-ratios for F and least squares for
S converges in a few rounds. F is then smoothed lightly (gaussian 4 px).

Checks, all written to uniform_flat.json:
  - precision: F from even positions against F from odd positions;
  - against the stored references (Documents/FathomScan/flat_reference_4x_ch*.npy,
    expanded to the frame exactly as fathomscan.mosaic does - nearest-neighbour
    then a 3x3 box): the ratio new/old in the strips the scan's seams use, which
    predicts the row-seam dimming measured on the tissue scans (5/10/11%);
  - the same strip ratio from tissue: e3_B1's raw tiles corrected by each
    profile, overlaps averaged, the seam metric of launcher_af_side_by_side.py.
Writes F at full resolution (float32 .npy, mean 1) per channel to the out dir.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage

HERE = Path(__file__).resolve().parent
ROOT = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\flat_2026-10-02")
MAIN, STRAY = ROOT / "flat_main", ROOT / "stray_empty"
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "solved"
REFS = Path(r"C:\Users\USER\Documents\FathomScan")
SCAN = next((Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs\e3_B1\scans")).glob("scan_*/area1"))
CHANNELS = ("385", "473", "568")
UPP = 1.6894
DS = 8                       # the S fit runs on 8x-reduced frames
H, W = 1500, 2048
OV_Y = 122                   # the scans' row overlap, px (8.1%)
rng = np.random.default_rng(20261002)


def load(folder):
    idx = json.loads((folder / "index.json").read_text())
    darks = {float(k): tifffile.imread(str(folder / "frames" / v["file"])).astype(np.float32)
             for k, v in idx["darks"].items()}
    return idx, darks


def signal(folder, rec, darks):
    a = tifffile.imread(str(folder / "frames" / rec["file"])).astype(np.float32)
    if "dark_file" in rec:
        d = tifffile.imread(str(folder / "frames" / rec["dark_file"])).astype(np.float32)
    else:
        d = darks[float(rec["exposure_us"])]
    return a - d


def per_position(folder, ch):
    idx, darks = load(folder)
    pos = {}
    for r in idx["frames"]:
        if r["channel"] == ch:
            pos.setdefault(r["p"], {"x": r["x"], "y": r["y"], "frames": []})["frames"].append(signal(folder, r, darks))
    return [{"x": v["x"], "y": v["y"], "img": np.mean(v["frames"], axis=0)} for _, v in sorted(pos.items())]


def reduce(a, k=DS):
    h, w = (a.shape[0] // k) * k, (a.shape[1] // k) * k
    return a[:h, :w].reshape(h // k, k, w // k, k).mean(axis=(1, 3))


def stage_coords(x, y, shape, k):
    """Stage um of each pixel of a frame (reduced by k) taken at stage (x, y):
    image x runs with stage x, image y against stage y."""
    h, w = shape
    v, u = np.mgrid[0:h, 0:w]
    X = x + ((u + 0.5) * k - W / 2) * UPP
    Y = y - ((v + 0.5) * k - H / 2) * UPP
    return X, Y


def basis(X, Y, cx, cy):
    a, b = (X - cx) / 4000.0, (Y - cy) / 4000.0
    return np.stack([np.ones_like(a), a, b, a * a, a * b, b * b], -1)


def solve(frames, rounds=6):
    """F (full res, mean 1) and the slide's log S coefficients."""
    cx = np.mean([f["x"] for f in frames])
    cy = np.mean([f["y"] for f in frames])
    small = [reduce(f["img"]) for f in frames]
    B = [basis(*stage_coords(f["x"], f["y"], s.shape, DS), cx, cy) for f, s in zip(frames, small)]
    coef = np.zeros(6)
    for _ in range(rounds):
        S = [np.exp(b @ coef) for b in B]
        F = np.median([s / q for s, q in zip(small, S)], axis=0)
        F /= F.mean()
        # log(frame / F) = log S(stage) : least squares over a sample of pixels
        Ls = np.concatenate([np.log(np.maximum(s / F, 1e-6)).ravel() for s in small])
        Bs = np.concatenate([b.reshape(-1, 6) for b in B])
        pick = rng.choice(len(Ls), size=min(len(Ls), 400_000), replace=False)
        new, *_ = np.linalg.lstsq(Bs[pick], Ls[pick], rcond=None)
        new[0] = 0.0                                   # the scale belongs to F
        if np.max(np.abs(new - coef)) < 1e-5:
            coef = new
            break
        coef = new
    # full resolution, with the converged S
    full = []
    for f in frames:
        X, Y = stage_coords(f["x"], f["y"], f["img"].shape, 1)
        full.append(f["img"] / np.exp(basis(X, Y, cx, cy) @ coef))
    F = np.median(full, axis=0)
    F = ndimage.gaussian_filter(F, 4.0, mode="nearest")
    return (F / F.mean()).astype(np.float32), coef


def expand_like_fathomscan(ref, shape=(H, W)):
    """mosaic._upsample (nearest) then _box_blur(.., 1), normalised - what scans divide by."""
    h, w = shape
    yi = np.clip((np.arange(h) * ref.shape[0]) // h, 0, ref.shape[0] - 1)
    xi = np.clip((np.arange(w) * ref.shape[1]) // w, 0, ref.shape[1] - 1)
    up = ref[np.ix_(yi, xi)].astype(np.float64)
    pad = np.pad(up, 1, mode="edge")
    c = np.cumsum(np.cumsum(pad, 0), 1)
    c = np.pad(c, ((1, 0), (1, 0)))
    out = (c[3:, 3:] - c[:-3, 3:] - c[3:, :-3] + c[:-3, :-3]) / 9.0
    out = out[:h, :w]
    return (out / out.mean()).astype(np.float32)


def strip_prediction(R):
    """Row-seam brightness a profile ratio R predicts: the seam strip (both tiles'
    edge rows, averaged) over the bands a strip-width beyond it, as the seam metric."""
    ov = OV_Y
    strip = 0.5 * (R[:ov].mean() + R[H - ov:].mean())
    bands = 0.5 * (R[2 * ov:4 * ov].mean() + R[H - 4 * ov:H - 2 * ov].mean())
    return float(strip / bands)


def positions(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))
    return out


def tissue_seams(ch, profile, dark):
    """The seam metric on e3_B1's rows 0-4 x cols 0-5, raw tiles divided by `profile`."""
    pos = positions(SCAN / "TileConfiguration_ch385.txt")
    ratios = []
    for r in range(4):
        for c in range(6):
            lo, up = (r, c), (r + 1, c)
            a = (tifffile.imread(str(SCAN / f"r{lo[0]:03d}_c{lo[1]:03d}_ch{ch}.tif")).astype(np.float32) - dark) / profile
            b = (tifffile.imread(str(SCAN / f"r{up[0]:03d}_c{up[1]:03d}_ch{ch}.tif")).astype(np.float32) - dark) / profile
            ov = int(round(pos[up][1] + H - pos[lo][1]))
            xs = slice(300, W - 300)
            strip = 0.5 * (np.median(a[3:ov - 3, xs], 0) + np.median(b[H - ov + 3:H - 3, xs], 0))
            above = np.median(b[H - 4 * ov:H - 2 * ov, xs], 0)
            below = np.median(a[2 * ov:4 * ov, xs], 0)
            ok = (above > np.percentile(above, 40)) & (below > np.percentile(below, 40)) & (strip > 0)
            if ok.sum() > 100:
                ratios.append(float(np.median(strip[ok] / (0.5 * (above[ok] + below[ok])))))
    return float(np.median(ratios)), len(ratios)


OUT.mkdir(parents=True, exist_ok=True)
dark_ref = np.load(str(REFS / "dark_reference_bin2.npz"))
report = {"channels": {}}
for ch in CHANNELS:
    frames = per_position(MAIN, ch)
    stray_frames = per_position(STRAY, ch)
    stray = np.mean([f["img"] for f in stray_frames], axis=0)
    stray_s = ndimage.gaussian_filter(stray, 8.0, mode="nearest")
    level = float(np.mean([f["img"].mean() for f in frames]))
    F_nostray, _ = solve(frames)
    for f in frames:
        f["img"] = f["img"] - stray_s
    F, coef = solve(frames)
    Fe, _ = solve(frames[0::2])
    Fo, _ = solve(frames[1::2])
    split = float(np.std(Fe / Fo) / np.sqrt(2))
    np.save(str(OUT / f"flat_uniform_4x_ch{ch}.npy"), F)
    old = expand_like_fathomscan(np.load(str(REFS / f"flat_reference_4x_ch{ch}.npy")))
    R = F / old
    R /= R.mean()
    # the coarse grid itself: F cut to the stored 29 x 40 cells and expanded the same way
    cells = np.add.reduceat(np.add.reduceat(F.astype(np.float64), np.linspace(0, H, 30).astype(int)[:-1], 0),
                            np.linspace(0, W, 41).astype(int)[:-1], 1)
    cells /= np.outer(np.diff(np.linspace(0, H, 30).astype(int)), np.diff(np.linspace(0, W, 41).astype(int)))
    coarse = expand_like_fathomscan(cells.astype(np.float32))
    Rc = F / coarse
    Rc /= Rc.mean()
    # what scans subtract before dividing (fathomscan.darkframe: offset + rate x s)
    exp_s = {"385": 4e-3, "473": 10e-3, "568": 20e-3}[ch]
    dark = (dark_ref["offset"] + dark_ref["rate"] * exp_s).astype(np.float32)
    t_old = tissue_seams(ch, old, dark)
    t_new = tissue_seams(ch, F, dark)
    t_coarse = tissue_seams(ch, coarse, dark)
    t_nostray = tissue_seams(ch, F_nostray, dark)
    np.save(str(OUT / f"flat_uniform_nostray_4x_ch{ch}.npy"), F_nostray)
    q = lambda a: [round(float(np.percentile(a, p)), 3) for p in (0, 1, 50, 99, 100)]
    report["channels"][ch] = {
        "signal_counts": level, "stray_counts": float(stray.mean()),
        "slide_log_coef": coef.tolist(), "split_half_rms_pct": 100 * split,
        "new_profile": {"min_p1_med_p99_max": q(F), "corners": [round(float(F[s].mean()), 3) for s in
                        ((slice(0, 20), slice(0, 20)), (slice(0, 20), slice(-20, None)),
                         (slice(-20, None), slice(0, 20)), (slice(-20, None), slice(-20, None)))]},
        "new_over_old": {"rms_pct": float(100 * R.std()), "min_max": [float(R.min()), float(R.max())],
                         "seam_prediction": strip_prediction(R),
                         "edges_top_bottom_left_right": [float(R[:OV_Y].mean()), float(R[-OV_Y:].mean()),
                                                         float(R[:, :234].mean()), float(R[:, -234:].mean())]},
        "coarse_grid_error": {"rms_pct": float(100 * Rc.std()), "seam_prediction": strip_prediction(Rc)},
        "tissue_seams": {"old": t_old, "new": t_new, "new_on_29x40": t_coarse, "new_without_stray": t_nostray},
        "stray_effect_rms_pct": float(100 * np.std(F / F_nostray / np.mean(F / F_nostray))),
    }
    print(f"{ch}: signal {level:.0f}, stray {stray.mean():.0f}; split-half {100 * split:.2f}% rms; "
          f"new/old rms {100 * R.std():.1f}% (range {R.min():.3f}-{R.max():.3f}), predicted seam {strip_prediction(R):.3f}; "
          f"29x40 grid costs {100 * Rc.std():.2f}% rms (seam {strip_prediction(Rc):.3f}); "
          f"tissue seams old {t_old[0]:.3f} -> new {t_new[0]:.3f} (29x40: {t_coarse[0]:.3f}; no stray "
          f"subtraction: {t_nostray[0]:.3f}), n {t_old[1]}", flush=True)
(OUT / "uniform_flat.json").write_text(json.dumps(report, indent=1))
