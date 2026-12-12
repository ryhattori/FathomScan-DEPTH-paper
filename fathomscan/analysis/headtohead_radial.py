"""Brightness against distance from the field centre, per tool and channel (3 October 2026 head-to-head).

    python headtohead_radial.py

Same tissue, so the specimen cancels:
  FathomScan   fs_1 over trim_03 (its own scan with fields elsewhere on the same tissue): its residual
               flat-field error, with no other tool as the reference.
  the others   their delivered image over fs_1, times FathomScan's own profile: the fall-off each leaves.
Each field's footprint is cut into 16 x 12 blocks (~216 x 211 um), each block the median of its pixels;
blocks where fs_1 shows no tissue (< 2x the glass level) are left out; each field is divided by its own
central 4 x 4 blocks. Blocks are binned by their distance from the field centre (0.25 mm bins, to the
corners at ~2 mm); per field, the mean of each bin; over fields, the median and its bootstrap 95% CI.
Writes analysis/headtohead_radial.json.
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
BH, BW = TH // NBY, TW // NBX
UPP = 1.69
CH = ("385", "473", "568")
EDGES = np.arange(0.0, 2.26, 0.25)                     # mm
rng = np.random.default_rng(0)
yy, xx = np.mgrid[0:NBY, 0:NBX]
RAD = np.hypot(((xx + 0.5) * BW - TW / 2) * UPP, ((yy + 0.5) * BH - TH / 2) * UPP) / 1000.0
BIN = np.digitize(RAD, EDGES) - 1
NB = len(EDGES) - 1


def read_layout(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)(?:, [-\d.eE]+)?\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(4)), float(m.group(3)))
    return out


def area(root, tag):
    return Path(glob.glob(str(root / tag / "scans" / "scan_*" / "area1"))[0])


def open_image(p):
    try:
        return tifffile.memmap(str(p))
    except Exception:  # noqa: BLE001
        return tifffile.imread(str(p))


def blocks(img, y0, x0):
    y0, x0 = int(round(y0)), int(round(x0))
    if y0 < 0 or x0 < 0 or y0 + TH > img.shape[0] or x0 + TW > img.shape[1]:
        return None
    f = np.asarray(img[y0:y0 + TH, x0:x0 + TW], np.float32)
    return np.median(f.reshape(NBY, BH, NBX, BW), axis=(1, 3))


def radial(q):
    """Per-bin mean of one field's centre-normalised blocks."""
    cen = np.nanmedian(q[NBY // 2 - 2:NBY // 2 + 2, NBX // 2 - 2:NBX // 2 + 2])
    if not np.isfinite(cen) or cen <= 0:
        return None
    q = q / cen
    return np.array([np.nanmean(q[BIN == b]) if np.any(np.isfinite(q[BIN == b])) else np.nan for b in range(NB)])


def summary(per_field):
    a = np.array(per_field)
    med = np.nanmedian(a, axis=0)
    boots = np.array([np.nanmedian(a[rng.integers(0, len(a), len(a))], axis=0) for _ in range(1000)])
    return {"n_fields": int(len(a)), "median": med.tolist(),
            "ci_lo": np.nanpercentile(boots, 2.5, axis=0).tolist(),
            "ci_hi": np.nanpercentile(boots, 97.5, axis=0).tolist()}


A = area(H / "fathomscan_runs", "fs_1")
LA = read_layout(A / "TileConfiguration_ch385.txt")
out = {"bins_mm": EDGES.tolist(), "tools": {}}

# ---- FathomScan's own: fs_1 over trim_03 at the same stage points
B = area(T, "trim_03")


def meta(p):
    with tifffile.TiffFile(str(p)) as t:
        return json.loads(t.pages[0].description)["fathomscan"]


own_profile = {}


def own(A, B, LA):
    """A's delivered image over B's at the same stage points, folded on A's fields: {ch: summary}."""
    res = {}
    for ch in CH:
        res[ch] = own_channel(A, B, LA, ch)
    return res


def own_channel(A, B, LA, ch):
    pa, pb = A / f"stitched_ch{ch}.tif", B / f"stitched_ch{ch}.tif"
    ma, mb = meta(pa), meta(pb)
    ia, ib = tifffile.memmap(str(pa)), tifffile.memmap(str(pb))
    sm = np.asarray(ia[::16, ::16], np.float32)
    glass = float(np.percentile(sm[sm > 0], 20))
    per = []
    for (r, c), (y0, x0) in LA.items():
        ra = blocks(ia, y0, x0)
        if ra is None:
            continue
        q = np.full((NBY, NBX), np.nan, np.float32)
        for i in range(NBY):
            for j in range(NBX):
                if ra[i, j] <= 2 * glass:
                    continue
                py, px = round(y0) + (i + 0.5) * BH, round(x0) + (j + 0.5) * BW
                sx, sy = ma["stage_rect_um"][0] + px * ma["um_per_px"], ma["stage_rect_um"][3] - py * ma["um_per_px"]
                qy = (mb["stage_rect_um"][3] - sy) / mb["um_per_px"] - BH / 2
                qx = (sx - mb["stage_rect_um"][0]) / mb["um_per_px"] - BW / 2
                yb, xb = int(round(qy)), int(round(qx))
                if yb < 0 or xb < 0 or yb + BH > ib.shape[0] or xb + BW > ib.shape[1]:
                    continue
                vb = float(np.median(np.asarray(ib[yb:yb + BH, xb:xb + BW], np.float32)))
                if vb > 0:
                    q[i, j] = ra[i, j] / vb
        if np.mean(np.isfinite(q)) >= 0.5:
            rp = radial(q)
            if rp is not None:
                per.append(rp)
    s = summary(per)
    print(f"FathomScan {A.parts[-4]} / {B.parts[-4]} {ch}: {s['n_fields']} fields; "
          + " ".join(f"{v:.2f}" for v in s["median"]))
    return s


# The morning's references (fs_1 over trim_03) make the others absolute: their ratios are to fs_1.
morning = own(A, B, LA)
for ch in CH:
    own_profile[ch] = np.array(morning[ch]["median"])
out["morning_references"] = {"FathomScan": morning}

# ---- the others: their delivered image over fs_1, times FathomScan's own profile
for tool, run, sub, lay in (("Micro-Manager + AF", "micromanager", "fiji", "TileConfiguration_385.registered.txt"),
                            ("Zaber Launcher + AF", "launcher_af", "fiji_stage", "TileConfiguration_385.txt"),
                            ("Zaber Launcher, no AF", "launcher_noaf", "fiji", "TileConfiguration_385.registered.txt")):
    L = read_layout(H / run / "tiles" / lay)
    my, mx = min(v[0] for v in L.values()), min(v[1] for v in L.values())
    L = {k: (v[0] - my, v[1] - mx) for k, v in L.items()}
    for ch in CH:
        R = tifffile.memmap(str(A / f"stitched_ch{ch}.tif"))
        sm = np.asarray(R[::16, ::16], np.float32)
        glass = float(np.percentile(sm[sm > 0], 20))
        X = open_image(H / run / sub / f"ch{ch}" / "img_t1_z1_c1")
        per = []
        for rc, v in L.items():
            if rc not in LA:
                continue
            rb, xb = blocks(R, *LA[rc]), blocks(X, *v)
            if rb is None or xb is None:
                continue
            ok = (rb > 2 * glass) & (xb > 0)
            if ok.mean() < 0.5:
                continue
            rp = radial(np.where(ok, xb / np.maximum(rb, 1e-6), np.nan))
            if rp is not None:
                per.append(rp * own_profile[ch])
        s = summary(per)
        out["tools"].setdefault(tool, {})[ch] = s
        print(f"{tool} {ch}: {s['n_fields']} fields; " + " ".join(f"{v:.2f}" for v in s["median"]))
# FathomScan as it is now: the references installed at 16:30 (the 473-nm fix), flatA_2 over flatB_2
AC = area(H / "fathomscan_runs", "flatA_2")
out["tools"]["FathomScan"] = own(AC, area(H / "fathomscan_runs", "flatB_2"),
                                 read_layout(AC / "TileConfiguration_ch385.txt"))
(HERE / "headtohead_radial.json").write_text(json.dumps(out, indent=1))
