"""FathomScan's own flatness, absolutely: two of its scans on different field grids (3 October 2026).

    python headtohead_flat_self.py

fs_1 (8 x 21 fields over the whole slide) and trim_03 (7 x 18 over the tissue, 2% overlap) imaged the
same tissue with fields in different places: trim_03's row step is 114 um longer and its column step
127 um shorter, so a point at a given position in an fs_1 field falls at positions spread over most of
a trim_03 field. Dividing fs_1 by trim_03 at the same stage points, block by block (16 x 12 per fs_1
field; same tissue, so the specimen cancels), and taking the median over fields leaves fs_1's own
pattern across a field over trim_03's average - FathomScan's residual flat-field error, with no other
tool as the reference. Reported per channel: the pattern, corner/centre, 5-95% range. Writes
analysis/headtohead_flat_self.json.
"""
import glob
import json
import re
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
T = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\speed_2026-10-02\fathomscan_runs")
NBX, NBY, TH, TW = 16, 12, 1500, 2048


def area(root, tag):
    return Path(glob.glob(str(root / tag / "scans" / "scan_*" / "area1"))[0])


def layout(a):
    out = {}
    for line in (a / "TileConfiguration_ch385.txt").read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(4)), float(m.group(3)))
    return out


def meta(p):
    with tifffile.TiffFile(str(p)) as t:
        return json.loads(t.pages[0].description)["fathomscan"]


bh, bw = TH // NBY, TW // NBX


def pattern(A, B):
    """A over B at the same stage points, folded onto A's fields: {channel: summary}."""
    lay = layout(A)
    res = {}
    for ch in ("385", "473", "568"):
        res[ch] = one_channel(A, B, lay, ch)
    return res


def one_channel(A, B, lay, ch):
    pa, pb = A / f"stitched_ch{ch}.tif", B / f"stitched_ch{ch}.tif"
    ma, mb = meta(pa), meta(pb)
    ua, ub = ma["um_per_px"], mb["um_per_px"]
    xa0, _, _, ya1 = ma["stage_rect_um"]
    xb0, _, _, yb1 = mb["stage_rect_um"]
    ia, ib = tifffile.memmap(str(pa)), tifffile.memmap(str(pb))
    sm = np.asarray(ia[::16, ::16], np.float32)
    glass = float(np.percentile(sm[sm > 0], 20))
    stack = []
    for (r, c), (y0, x0) in lay.items():
        y0, x0 = int(round(y0)), int(round(x0))
        if y0 < 0 or x0 < 0 or y0 + TH > ia.shape[0] or x0 + TW > ia.shape[1]:
            continue
        fa = np.asarray(ia[y0:y0 + TH, x0:x0 + TW], np.float32)
        ra = np.median(fa.reshape(NBY, bh, NBX, bw), axis=(1, 3))
        q = np.full((NBY, NBX), np.nan, np.float32)
        for i in range(NBY):
            for j in range(NBX):
                if ra[i, j] <= 2 * glass:
                    continue
                # the block's stage position, then the same place in trim_03
                py, px = y0 + (i + 0.5) * bh, x0 + (j + 0.5) * bw
                sx, sy = xa0 + px * ua, ya1 - py * ua
                qy, qx = (yb1 - sy) / ub, (sx - xb0) / ub
                yy, xx = int(round(qy - bh / 2)), int(round(qx - bw / 2))
                if yy < 0 or xx < 0 or yy + bh > ib.shape[0] or xx + bw > ib.shape[1]:
                    continue
                vb = float(np.median(np.asarray(ib[yy:yy + bh, xx:xx + bw], np.float32)))
                if vb > 0:
                    q[i, j] = ra[i, j] / vb
        if np.mean(np.isfinite(q)) < 0.5:
            continue
        cen = np.nanmedian(q[NBY // 2 - 2:NBY // 2 + 2, NBX // 2 - 2:NBX // 2 + 2])
        if np.isfinite(cen) and cen > 0:
            stack.append(q / cen)
    pat = np.nanmedian(np.array(stack), axis=0)
    pat = pat / np.nanmedian(pat[NBY // 2 - 2:NBY // 2 + 2, NBX // 2 - 2:NBX // 2 + 2])
    cc = float(np.nanmean([pat[0, 0], pat[0, -1], pat[-1, 0], pat[-1, -1]]))
    d = {"fields": len(stack), "pattern": np.round(pat, 4).tolist(), "corner_centre": cc,
         "p5": float(np.nanpercentile(pat, 5)), "p95": float(np.nanpercentile(pat, 95)),
         "edge_rows": [float(np.nanmean(pat[0])), float(np.nanmean(pat[-1]))],
         "edge_cols": [float(np.nanmean(pat[:, 0])), float(np.nanmean(pat[:, -1]))]}
    print(f"{ch}: {len(stack)} fields, corner/centre {cc:.3f}, 5-95% {d['p5']:.3f}-{d['p95']:.3f}, "
          f"top/bottom rows {d['edge_rows'][0]:.3f}/{d['edge_rows'][1]:.3f}, "
          f"left/right cols {d['edge_cols'][0]:.3f}/{d['edge_cols'][1]:.3f}")
    return d


# The morning's references (fs_1 over trim_03): what the other tools' ratios to fs_1 are made absolute
# with. "current": the references installed at 16:30 after the 473-nm fix (flat_residual.py install),
# measured the same way on flatA_2 over flatB_2 (the default grid over a 25%-overlap grid).
print("fs_1 / trim_03 (the morning's references)")
out = pattern(area(H / "fathomscan_runs", "fs_1"), area(T, "trim_03"))
print("flatA_2 / flatB_2 (current references)")
out["current"] = pattern(area(H / "fathomscan_runs", "flatA_2"), area(H / "fathomscan_runs", "flatB_2"))
(HERE / "headtohead_flat_self.json").write_text(json.dumps(out, indent=1))
