"""How flat is each delivered whole-slide image across a field? (3 October 2026 head-to-head)

    python headtohead_flat.py

The same tissue is in every tool's image at the same stage position, so dividing a tool's
delivered image (FathomScan's stitched file; Fiji's fused image of the Micro-Manager and
Launcher tiles) by FathomScan's (run fs_1) block by block cancels the specimen exactly and
leaves the brightness pattern that tool leaves across each field (fall-off not corrected,
seams). Each field's footprint is cut into 16 x 12 blocks; a block's value is the median of
its pixels in the tool's image over the same in fs_1, using blocks where fs_1 shows tissue
(brighter than twice the glass level); each field's blocks are divided by the field's own
central blocks, and the median over fields is the pattern. A second FathomScan run (fs_2)
against fs_1 is the floor of the method. FathomScan's own flatness is known independently
from the uniform slide (row seams <=2%, Methods). Reported per tool and channel: the
pattern, its corner/centre ratio (four corner blocks against the central 4 x 4) and its
5th-95th percentile range. Writes analysis/headtohead_flat.json.
"""
import glob
import json
import re
import sys
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
NBX, NBY = 16, 12
CHANNELS = ("385", "473", "568")


def read_layout(path):
    """{(row, col): (y0, x0)} tile origins in the file's pixels."""
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)(?:, [-\d.eE]+)?\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(4)), float(m.group(3)))
    return out


def fathomscan_source(tag):
    area = Path(glob.glob(str(H / "fathomscan_runs" / tag / "scans" / "scan_*" / "area1"))[0])
    lay = read_layout(area / "TileConfiguration_ch385.txt")
    imgs = {ch: area / f"stitched_ch{ch}.tif" for ch in CHANNELS}
    return lay, imgs


def fiji_source(run_dir, fiji_sub, layout_name):
    lay = read_layout(run_dir / "tiles" / layout_name)
    y0 = min(v[0] for v in lay.values())
    x0 = min(v[1] for v in lay.values())
    lay = {k: (v[0] - y0, v[1] - x0) for k, v in lay.items()}          # Fiji fuses from the minimum
    imgs = {ch: run_dir / fiji_sub / f"ch{ch}" / "img_t1_z1_c1" for ch in CHANNELS}
    return lay, imgs


def open_image(p):
    try:
        return tifffile.memmap(str(p))
    except Exception:  # noqa: BLE001 - compressed or odd layout: read it whole
        return tifffile.imread(str(p))


TH, TW = 1500, 2048            # a field at 2 x 2 binning, as every tool saved it


def blocks(img, y0, x0):
    """NBY x NBX block medians of one field's footprint, or None where it leaves the image."""
    y0, x0 = int(round(y0)), int(round(x0))
    if y0 < 0 or x0 < 0 or y0 + TH > img.shape[0] or x0 + TW > img.shape[1]:
        return None
    f = np.asarray(img[y0:y0 + TH, x0:x0 + TW], np.float32)
    return np.median(f.reshape(NBY, TH // NBY, NBX, TW // NBX), axis=(1, 3))


def summarise(stack):
    pat = np.nanmedian(np.array(stack), axis=0)
    pat = pat / np.nanmedian(pat[NBY // 2 - 2:NBY // 2 + 2, NBX // 2 - 2:NBX // 2 + 2])
    corners = np.nanmean([pat[0, 0], pat[0, -1], pat[-1, 0], pat[-1, -1]])
    return {"fields": len(stack), "pattern": np.round(pat, 4).tolist(), "corner_centre": float(corners),
            "p5": float(np.nanpercentile(pat, 5)), "p95": float(np.nanpercentile(pat, 95)),
            "min": float(np.nanmin(pat)), "max": float(np.nanmax(pat))}


REF = "fs_1"
ref_lay, ref_imgs = fathomscan_source(REF)
SOURCES = {"FathomScan (fs_2 / fs_1)": lambda: fathomscan_source("fs_2"),
           "Micro-Manager + AF": lambda: fiji_source(H / "micromanager", "fiji", "TileConfiguration_385.registered.txt"),
           "Zaber Launcher, no AF": lambda: fiji_source(H / "launcher_noaf", "fiji", "TileConfiguration_385.registered.txt"),
           "Zaber Launcher + AF": lambda: fiji_source(H / "launcher_af", "fiji_stage", "TileConfiguration_385.txt")}
tools = {}
for tool, src in SOURCES.items():
    try:
        tools[tool] = src()
    except Exception as exc:  # noqa: BLE001
        print(f"{tool}: not available ({exc})")
out = {"reference": REF, "blocks": [NBY, NBX], "tools": {t: {} for t in tools}}
for ch in CHANNELS:
    R = open_image(ref_imgs[ch])
    sm = np.asarray(R[::16, ::16], np.float32)
    glass = float(np.percentile(sm[sm > 0], 20))
    ref_blocks = {rc: blocks(R, *v) for rc, v in ref_lay.items()}
    for tool, (lay, imgs) in tools.items():
        if not Path(imgs[ch]).exists():
            continue
        X = open_image(imgs[ch])
        stack, agree = [], []
        for rc, v in sorted(lay.items()):
            rb, xb = ref_blocks.get(rc), blocks(X, *v)
            if rb is None or xb is None:
                continue
            ok = (rb > 2.0 * glass) & (xb > 0)
            if ok.mean() < 0.5:                      # mostly glass: nothing to compare
                continue
            q = np.where(ok, xb / np.maximum(rb, 1e-6), np.nan)
            cen = np.nanmedian(q[NBY // 2 - 2:NBY // 2 + 2, NBX // 2 - 2:NBX // 2 + 2])
            if not np.isfinite(cen) or cen <= 0:
                continue
            stack.append(q / cen)
            # the same tissue in both? the block pattern of the two should correlate strongly
            a, b = np.log(rb[ok]), np.log(xb[ok])
            if a.size > 10 and a.std() > 0 and b.std() > 0:
                agree.append(float(np.corrcoef(a, b)[0, 1]))
        if not stack:
            continue
        r = summarise(stack)
        r["content_correlation_median"] = float(np.median(agree)) if agree else None
        out["tools"][tool][ch] = r
        print(f"{tool:26s} {ch}: {r['fields']:3d} fields, corner/centre {r['corner_centre']:.2f}, "
              f"5-95% {r['p5']:.2f}-{r['p95']:.2f}, min {r['min']:.2f} "
              f"(same-tissue correlation {r['content_correlation_median']:.2f})")
(HERE / "headtohead_flat.json").write_text(json.dumps(out, indent=1))
