"""The 4x lamp references before and after the uniform-slide calibration (review figure).

    python flat_before_after.py

Two scans of the same 108-field region minutes apart on 2 October 2026, same
code, laser off: flat_old1 with the 2026-09-29 shift-walk references,
flat_new1 with the uniform-slide ones (analysis/uniform_flat.py +
uniform_shift_fit.py). a: FathomScan's own stitched output across a 2 x 3 block
of fields, both at the same display levels; ticks mark each row seam. b: the
median brightness profile across all 102 row seams of each scan, per channel
(each seam's profile scaled to its own median first). c: the two views of the
same tissue in each overlap, as the mean log ratio of tile to neighbour, on two
earlier scans neither reference was made from (e3_B1, e3_D3; from
analysis/uniform_shift_fit.json).

Writes figures/review/flat_before_after.{pdf,png}.
"""
import glob
import json
import re
import sys
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
sys.path.insert(0, str(PAPER))
sys.path.insert(0, r"C:\Users\USER\FathomScan")
from figlib import CH, DARK, render                              # noqa: E402
from fathomscan.mosaic import display_colour                      # noqa: E402

RUNS = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\replicate_2026-09-30\fathomscan_runs")
FIT = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\flat_2026-10-02\solved\uniform_shift_fit.json")
TW, TH = 2048, 1500
CHANNELS = ("385", "473", "568")
LEVELS = {"385": (20.0, 99.6, 0.95), "473": (20.0, 99.95, 0.55), "568": (20.0, 99.2, 1.0)}
OV = 122
BLOCK = (5, 7, 2, 4)            # rows 5-6, columns 2-3 (+ half a field either side)


def positions(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))
    return out


def scan(tag):
    S = Path(glob.glob(str(RUNS / tag / "scans" / "scan_*" / "area1"))[0])
    return S, positions(S / "TileConfiguration_ch385.txt"), {ch: tifffile.memmap(str(S / f"stitched_ch{ch}.tif")) for ch in CHANNELS}


def seam_profiles(pos, img):
    out = {}
    for ch, m in img.items():
        profs = []
        for (r, c), (px, py) in pos.items():
            if (r + 1, c) not in pos:
                continue
            y0 = int(round(py))
            block = np.asarray(m[y0 - 400:y0 + OV + 400, int(px) + 300:int(px) + TW - 300], np.float32)
            row = np.median(block, axis=1)
            if np.median(row) > 0:
                profs.append(row / np.median(row))
        out[ch] = np.median(np.array(profs), axis=0)
    return out


old_S, old_pos, old_img = scan("flat_old1")
new_S, new_pos, new_img = scan("flat_new1")
r0, r1, c0, c1 = BLOCK
x_a = int(old_pos[(r0, c0)][0]) + TW // 4
x_b = int(old_pos[(r0, c1)][0]) - TW // 4 + TW
y_a = int(old_pos[(r1, c0)][1]) + TH // 3
y_b = int(old_pos[(r0, c0)][1]) + TH - TH // 3
step = 3
crop = {name: {ch: np.asarray(img[ch][y_a:y_b:step, x_a:x_b:step], np.float32) for ch in CHANNELS}
        for name, img in (("old", old_img), ("new", new_img))}
levels = {}
for ch in CHANNELS:
    both = np.concatenate([crop["old"][ch].ravel(), crop["new"][ch].ravel()])
    both = both[both > 0]
    lo_p, hi_p, wgt = LEVELS[ch]
    levels[ch] = (float(np.percentile(both, lo_p)), float(np.percentile(both, hi_p)), wgt)


def merge(parts):
    rgb = None
    for i, ch in enumerate(CHANNELS):
        lo, hi, wgt = levels[ch]
        v = np.clip((parts[ch] - lo) / max(hi - lo, 1.0), 0, 1) * wgt
        part = v[..., None] * (np.asarray(display_colour(ch, i), np.float32) / 255.0)
        rgb = part if rgb is None else rgb + part
    return (np.clip(rgb, 0, 1) * 255).astype(np.uint8)


rgb = {k: merge(v) for k, v in crop.items()}
seams_y = sorted({int(round(p[1])) for (r, c), p in old_pos.items() if r0 <= r <= r1 and y_a < p[1] < y_b})
prof = {"old": seam_profiles(old_pos, old_img), "new": seam_profiles(new_pos, new_img)}
fit = json.loads(FIT.read_text())["scans"]

# the installed references (Documents/FathomScan: uniform slide x tilt) on the same two scans
_src = (HERE / "uniform_shift_fit.py").read_text(encoding="utf-8").split("F_u = {ch:")[0]
_g = {"__file__": str(HERE / "uniform_shift_fit.py"), "__name__": "usf"}
exec(compile(_src, "uniform_shift_fit.py", "exec"), _g)
INSTALLED = Path(r"C:\Users\USER\Documents\FathomScan")
_dark_ref = np.load(str(INSTALLED / "dark_reference_bin2.npz"))
AFTER = {}
for ch in CHANNELS:
    _P = np.load(str(INSTALLED / f"flat_reference_4x_ch{ch}.npy")).astype(np.float32)
    _dark = (_dark_ref["offset"] + _dark_ref["rate"] * {"385": 4e-3, "473": 10e-3, "568": 20e-3}[ch]).astype(np.float32)
    AFTER[ch] = {}
    for tag in ("e3_B1", "e3_D3"):
        r = _g["scan_tests"](tag, ch, _P / _P.mean(), _dark)
        AFTER[ch][tag] = {"row": r["row_mean_pct"], "col": r["col_mean_pct"], "seam": r["row_seam_brightness"]}
    print(ch, AFTER[ch], flush=True)


def draw(f):
    h, w = rgb["old"].shape[:2]
    pw = 86.0
    ph = pw * h / w
    f.label(0, 0, "a")
    for j, (name, title) in enumerate((("old", "Before: 2026-09-29 references (shift walk)"),
                                       ("new", "After: uniform-slide references"))):
        x = 3 + j * (pw + 4)
        f.text(x + pw / 2, 4.5, title, 6.0, DARK, bold=True, align="center")
        f.image(x, 7, pw, ph, rgb[name])
        for sy in seams_y:
            yy = 7 + (sy - y_a) / step / h * ph
            f.line(x - 1.6, yy, x - 0.2, yy, DARK, 0.4)
            f.line(x - 1.6, yy + OV / step / h * ph, x - 0.2, yy + OV / step / h * ph, DARK, 0.4)
    f.text(3, 7 + ph + 3.0, "Same region and display levels; ticks bracket each row overlap. Fields 2 x 3 "
           "(rows 5-6, columns 2-3); 385/473/568 nm as cyan/green/red.", 4.8, "#555555")
    y0 = 7 + ph + 9
    f.label(0, y0 - 3, "b")
    aw, ah = 49.0, 30.0
    for j, ch in enumerate(CHANNELS):
        x = 12 + j * (aw + 9.5)
        ax = f.axes(x, y0 + 3, aw, ah, (-400, OV + 400), (0.90, 1.10), xticks=(-400, 0, OV, OV + 400),
                    yticks=(0.9, 0.95, 1.0, 1.05, 1.1), xlabel="rows from the overlap's top edge",
                    ylabel="brightness / median" if j == 0 else "", size=5.0)
        ax.vband(0, OV, "#999999", 0.18)
        rel = np.arange(len(prof["old"][ch])) - 400
        ax.plot(rel, prof["old"][ch], color="#999999", width=0.6)
        ax.plot(rel, prof["new"][ch], color=CH[ch], width=0.8)
        f.text(x + aw / 2, y0 + 1.5, f"{ch} nm: median over 102 row seams", 5.2, DARK, bold=True, align="center")
    f.text(12, y0 + ah + 12, "grey: before; colour: after; shaded: the overlap. Before, each tile's bottom "
           "was brighter than the next tile's top (a step at the seam); after, no step.", 4.8, "#555555")
    y1 = y0 + ah + 20
    f.label(0, y1 - 3, "c")
    f.text(12, y1 + 1, "Same tissue seen by both tiles of an overlap - mean log ratio, two earlier scans "
           "(e3_B1 / e3_D3) neither reference was made from:", 5.2, DARK)
    rows = [("", "row seams, before", "row seams, after", "column seams, before", "column seams, after")]
    for ch in CHANNELS:
        b, d = fit["e3_B1"][ch], fit["e3_D3"][ch]
        a = AFTER[ch]
        rows.append((f"{ch} nm",
                     f"{b['stored']['row_mean_pct']:+.1f} / {d['stored']['row_mean_pct']:+.1f}%",
                     f"{a['e3_B1']['row']:+.1f} / {a['e3_D3']['row']:+.1f}%",
                     f"{b['stored']['col_mean_pct']:+.1f} / {d['stored']['col_mean_pct']:+.1f}%",
                     f"{a['e3_B1']['col']:+.1f} / {a['e3_D3']['col']:+.1f}%"))
    xs = [12, 32, 70, 108, 146]
    for i, row in enumerate(rows):
        for k, cell in enumerate(row):
            f.text(xs[k], y1 + 6 + i * 3.4, cell, 5.0, DARK, bold=(i == 0 or k == 0))


h, w = rgb["old"].shape[:2]
render(draw, 180.0, 7 + 86.0 * h / w + 9 + 30.0 + 20 + 22, PAPER / "figures" / "review" / "flat_before_after")
