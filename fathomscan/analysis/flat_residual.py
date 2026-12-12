"""FathomScan's residual flat-field error, measured in focus on the tissue, and (optionally) the corrected references.

    python flat_residual.py <scan A tag> <scan B tag> [install]

A and B are whole-slide scans of the same tissue on different field grids (flat_self_scans.sh: the default
grid and 25% overlap, whose steps differ by ~0.5 mm, so a point of tissue falls at every position within a
field across the slide). Both were corrected with the same references F, so each delivers I/F x specimen,
where I is the true illumination-and-collection profile. A over B at the same stage points cancels the
specimen; averaged over A's fields, by position within a field, it leaves R = I/F up to a constant: what
the reference gets wrong. B over A on B's grid gives the same; the two are averaged. 32 x 30 blocks per
field (64 x 50 px), tissue blocks only (> 2x the glass level), each field normalised to its centre, median
over fields; a smooth surface (polynomial, total degree 4) is fitted to it.

The reference was 800 um out of focus on the uniform slide (2 Oct); the fall-off of a defocused emitter is
not that of the in-focus specimen, which is what this measures. With `install`: F' = F x R (where the
output was too bright, the reference was too weak), renormalised to F's own mean, written over the live
references in Documents\\FathomScan with the old ones kept as *.npy.uniform-20261002 and the JSON noting it.
Writes analysis/flat_residual_<A>_<B>.json.
"""
import glob
import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03\fathomscan_runs")
LIVE = Path(r"C:\Users\USER\Documents\FathomScan")
TH, TW = 1500, 2048
NBX, NBY = 32, 30
BH, BW = TH // NBY, TW // NBX
CH = ("385", "473", "568")
TAG_A, TAG_B = sys.argv[1], sys.argv[2]
INSTALL = "install" in sys.argv[3:]


def area(tag):
    return Path(glob.glob(str(H / tag / "scans" / "scan_*" / "area1"))[0])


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


def residual(pa, pb, lay):
    """Median over pa's fields of (pa / pb at the same stage point), per block, each field at its centre = 1."""
    ma, mb = meta(pa), meta(pb)
    ia, ib = tifffile.memmap(str(pa)), tifffile.memmap(str(pb))
    sm = np.asarray(ia[::16, ::16], np.float32)
    glass = float(np.percentile(sm[sm > 0], 20))
    stack = []
    for (y0, x0) in lay.values():
        y0, x0 = int(round(y0)), int(round(x0))
        if y0 < 0 or x0 < 0 or y0 + TH > ia.shape[0] or x0 + TW > ia.shape[1]:
            continue
        fa = np.asarray(ia[y0:y0 + TH, x0:x0 + TW], np.float32)
        ra = np.median(fa.reshape(NBY, BH, NBX, BW), axis=(1, 3))
        q = np.full((NBY, NBX), np.nan, np.float32)
        for i in range(NBY):
            for j in range(NBX):
                if ra[i, j] <= 2 * glass:
                    continue
                py, px = y0 + (i + 0.5) * BH, x0 + (j + 0.5) * BW
                sx = ma["stage_rect_um"][0] + px * ma["um_per_px"]
                sy = ma["stage_rect_um"][3] - py * ma["um_per_px"]
                yb = int(round((mb["stage_rect_um"][3] - sy) / mb["um_per_px"] - BH / 2))
                xb = int(round((sx - mb["stage_rect_um"][0]) / mb["um_per_px"] - BW / 2))
                if yb < 0 or xb < 0 or yb + BH > ib.shape[0] or xb + BW > ib.shape[1]:
                    continue
                vb = float(np.median(np.asarray(ib[yb:yb + BH, xb:xb + BW], np.float32)))
                if vb > 0:
                    q[i, j] = ra[i, j] / vb
        if np.mean(np.isfinite(q)) < 0.5:
            continue
        cen = np.nanmedian(q[NBY // 2 - 3:NBY // 2 + 3, NBX // 2 - 3:NBX // 2 + 3])
        if np.isfinite(cen) and cen > 0:
            stack.append(q / cen)
    s = np.array(stack)
    return np.nanmedian(s, axis=0), int(len(s))


def poly_terms(u, v, deg=4):
    return np.stack([u ** i * v ** j for i in range(deg + 1) for j in range(deg + 1 - i)], -1)


def fit_surface(pat):
    yy, xx = np.mgrid[0:NBY, 0:NBX]
    u = ((xx + 0.5) / NBX - 0.5).ravel()
    v = ((yy + 0.5) / NBY - 0.5).ravel()
    z = pat.ravel()
    ok = np.isfinite(z)
    coef = np.linalg.lstsq(poly_terms(u[ok], v[ok]), np.log(z[ok]), rcond=None)[0]
    return coef


def surface(coef, h, w):
    yy, xx = np.mgrid[0:h, 0:w]
    u, v = (xx + 0.5) / w - 0.5, (yy + 0.5) / h - 0.5
    s = np.exp(poly_terms(u, v) @ coef)
    return s / s[h // 2 - 50:h // 2 + 50, w // 2 - 50:w // 2 + 50].mean()


A, B = area(TAG_A), area(TAG_B)
LA, LB = layout(A), layout(B)
out = {}
for ch in CH:
    ra, na = residual(A / f"stitched_ch{ch}.tif", B / f"stitched_ch{ch}.tif", LA)
    rb, nb = residual(B / f"stitched_ch{ch}.tif", A / f"stitched_ch{ch}.tif", LB)
    pat = np.nanmean(np.stack([ra, rb]), axis=0)
    coef = fit_surface(pat)
    S = surface(coef, NBY, NBX)
    resid_fit = pat / S
    cc = float(np.nanmean([pat[0, 0], pat[0, -1], pat[-1, 0], pat[-1, -1]]))
    out[ch] = {"fields": [na, nb], "pattern": np.round(pat, 4).tolist(), "corner_centre": cc,
               "p5": float(np.nanpercentile(pat, 5)), "p95": float(np.nanpercentile(pat, 95)),
               "fit_rms": float(np.nanstd(np.log(resid_fit))), "coef": coef.tolist(),
               "agreement_rms": float(np.nanstd(np.log(ra / rb)))}
    print(f"{ch}: fields {na}+{nb}; corner/centre {cc:.3f}; 5-95% {out[ch]['p5']:.3f}-{out[ch]['p95']:.3f}; "
          f"A-vs-B estimates differ by {100 * out[ch]['agreement_rms']:.1f}% rms; surface fit rms {100 * out[ch]['fit_rms']:.1f}%")
    if INSTALL:
        ref_p = LIVE / f"flat_reference_4x_ch{ch}.npy"
        F = np.load(ref_p).astype(np.float64)
        Fn = F * surface(coef, *F.shape)
        Fn *= F.mean() / Fn.mean()
        bak = ref_p.with_name(ref_p.name + ".uniform-20261002")
        if not bak.exists():
            shutil.copy2(ref_p, bak)
        np.save(ref_p, Fn.astype(np.float32))
        jp = LIVE / f"flat_reference_4x_ch{ch}.json"
        js = json.loads(jp.read_text())
        js["corrected"] = (f"2026-10-03: x in-focus residual from two whole-slide scans on different grids "
                           f"({TAG_A}, {TAG_B}; FathomScan-paper/analysis/flat_residual.py), polynomial degree 4; "
                           f"corner/centre of the residual {cc:.3f}; previous reference kept as {bak.name}")
        jp.write_text(json.dumps(js, indent=1))
        print(f"   installed: {ref_p.name} (old kept as {bak.name})")
(HERE / f"flat_residual_{TAG_A}_{TAG_B}.json").write_text(json.dumps(out, indent=1))
