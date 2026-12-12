"""The VS120's two seam measures (vs120_seams.py) run on FathomScan's delivered 10x images of the same slides
(B1-B4, 1 Dec 2026; runs b1_full, b2_full2, b3_full3, b4_full5) and on FathomScan's own z-stacks of three sections per
slide (obj10x_dec_stacks, the same seating as each scan).

Delivered image: stitched_ch{385,473,568}.tif (0.6784 um/px) box-averaged to 1.288 um/px, the VS120's half-resolution
pixel. Seams from the tile layout (TileConfiguration, the positions the stitched files were drawn at - checked by NCC):
the midline of each overlap, where the two tiles' blend weights are equal (FathomScan blends across the whole overlap,
a raised-cosine ramp half the overlap wide from each tile's edge). Segments: each seam between the two crossing seams,
30 px clear of them. Controls: tile centre lines (midway between seams), same segments.

Brightness step: exactly vs120_seams.py - mean over tissue rows of log(right / left strip), strips 4 px wide at 2-6 px
either side; tissue = DAPI > 3x the slide's 20th percentile and the channel > 1.5x its own, >= 100 rows.

Placement: as vs120_seams.py - two windows one each side of the line (2 px clear), located in the sharpest plane
(Brenner over the place) of a z-stack field containing both (NCC of log1p, +-20 px about the coarse position, clipped to
the field, parabolic sub-pixel peak); error = difference of the two offsets in um. The stack field is resampled to the
same 1.288 um grid. Coarse position: the field's own shift against the delivered image (NCC, plane at the scan height).
Window width across the line: 96 px does not fit in one field across a seam (half-overlaps 26-76 um, by slide and
direction), so seams AND controls are measured at 12 px, the largest width that fits on all four slides (the
tightest: B4's rows, half-overlap 25.8 um); controls are also measured at 96 px for reference. Because FathomScan
blends across the whole overlap, both windows of a seam hold a mix of its two tiles; blend_sensitivity is the share
of a misplacement between the tiles that the measure can see (1 = a hard edge).

    python fs_seams.py B1 [B2 ...]   -> OUT/fs_seams_<S>.json
"""
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage as ndi
from scipy.signal import fftconvolve

PX_UM = 1.288
RUNS = {"B1": "b1_full", "B2": "b2_full2", "B3": "b3_full3", "B4": "b4_full5"}
DATA = Path("E:/Ryoma/FathomScan-data")
WORK = Path(__file__).resolve().parent / "work"
OUT = Path(__file__).resolve().parent / "results"
TW, TH = 2048, 1500
W_X, W_Y = 12, 12          # window width across the line: the largest that fits in one stack field on all four slides (B4 rows: half-overlap 25.8 um)
CH = ("385", "473", "568")


def area_dir(S):
    (d,) = (DATA / "obj10x_dec_runs" / RUNS[S] / "scans").glob("scan_*/area1")
    return d


def bounds_1d(n_in, f):
    n_out = int(np.floor(n_in * f))
    return n_out, np.arange(n_out + 1) / f


def box_axis(a, edges, axis):
    """Box average of piecewise-constant pixels over [edges[i], edges[i+1]) along axis."""
    a = np.moveaxis(a, axis, 0).astype(np.float64)
    cs = np.concatenate([np.zeros((1,) + a.shape[1:]), np.cumsum(a, 0)], 0)
    k = np.clip(np.floor(edges).astype(int), 0, a.shape[0] - 1)
    C = cs[k] + (edges - k).reshape((-1,) + (1,) * (a.ndim - 1)) * a[k]
    out = (C[1:] - C[:-1]) / np.diff(edges).reshape((-1,) + (1,) * (a.ndim - 1))
    return np.moveaxis(out, 0, axis)


def resample(S, ch, fx, fy):
    """stitched_ch<ch>.tif box-averaged to 1.288 um/px, cached as float32 .npy."""
    p = WORK / f"{S}_{ch}.npy"
    src = tifffile.memmap(area_dir(S) / f"stitched_ch{ch}.tif")
    H, W = src.shape
    nx, ex = bounds_1d(W, fx)
    ny, ey = bounds_1d(H, fy)
    if p.exists():
        return np.load(p, mmap_mode="r")
    WORK.mkdir(parents=True, exist_ok=True)
    out = np.lib.format.open_memmap(str(p) + ".part", "w+", np.float32, (ny, nx))
    for i0 in range(0, ny, 512):
        i1 = min(ny, i0 + 512)
        r0, r1 = int(np.floor(ey[i0])), min(H, int(np.ceil(ey[i1])) + 1)
        blk = np.asarray(src[r0:r1], np.float32)
        b = box_axis(blk, ey[i0:i1 + 1] - r0, 0)
        out[i0:i1] = box_axis(b, ex, 1).astype(np.float32)
    out.flush()
    del out
    Path(str(p) + ".part").rename(p)
    return np.load(p, mmap_mode="r")


def ncc_fft(big, small):
    big = big.astype(np.float64)
    small = small.astype(np.float64)
    small = (small - small.mean()) / (small.std() + 1e-9)
    n = small.size
    num = fftconvolve(big, small[::-1, ::-1], mode="valid")
    ones = np.ones_like(small)
    s1 = fftconvolve(big, ones, mode="valid")
    s2 = fftconvolve(big * big, ones, mode="valid")
    var = np.maximum(s2 - s1 * s1 / n, 1e-9)
    return num / np.sqrt(n * var)


def subpix(m):
    iy, ix = np.unravel_index(int(np.argmax(m)), m.shape)

    def p1(a, b, c):
        den = a - 2 * b + c
        return 0.5 * (a - c) / den if den < 0 else 0.0
    dy = p1(m[iy - 1, ix], m[iy, ix], m[iy + 1, ix]) if 0 < iy < m.shape[0] - 1 else 0.0
    dx = p1(m[iy, ix - 1], m[iy, ix], m[iy, ix + 1]) if 0 < ix < m.shape[1] - 1 else 0.0
    return iy + dy, ix + dx, float(m[iy, ix])


def brenner(b):
    b = b.astype(np.float32)
    m = float(b.mean()) or 1.0
    return float(np.mean((b[:, 2:] - b[:, :-2]) ** 2)) / (m * m)


def blend_frac(d, ov, ramp):
    """Share of tile B at distance d (tile px, + toward B) from the overlap midline; A left/above, B right/below."""
    tA = np.clip((ov / 2.0 - d) / ramp, 0, 1)      # distance from A's far edge, over the ramp
    tB = np.clip((ov / 2.0 + d) / ramp, 0, 1)
    wA = 0.5 - 0.5 * np.cos(np.pi * tA)
    wB = 0.5 - 0.5 * np.cos(np.pi * tB)
    return wB / np.maximum(wA + wB, 1e-9)


def run(S):
    t0 = time.time()
    ad = area_dir(S)
    acq = json.loads((ad / "acquisition.json").read_text())
    px = acq["pixel_size_um"]
    fx, fy = px["x"] / PX_UM, px["y"] / PX_UM
    pos = {}
    for L in open(ad / "TileConfiguration_ch385.txt"):
        m = re.match(r"r(\d+)_c(\d+)_ch385\.tif; ; \(([-\d.]+), ([-\d.]+)\)", L)
        if m:
            pos[(int(m.group(1)), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)))
    rows = sorted({k[0] for k in pos})
    cols = sorted({k[1] for k in pos})
    chans = {k: resample(S, k, fx, fy) for k in CH}
    print(S, "resampled", chans["385"].shape, f"{time.time() - t0:.0f} s", flush=True)
    H, W = chans["385"].shape
    p20 = {k: float(np.percentile(np.asarray(v[::16, ::16]), 20)) for k, v in chans.items()}

    # stacks of this slide: tile -> (file, scan z, z list)
    stacks = {}
    for d in sorted((DATA / "obj10x_dec_stacks").glob(f"{S}_*")):
        j = json.loads((d / "stacks.json").read_text())
        assert j["run"] == RUNS[S], (d, j["run"])
        for s in j["sections"]:
            for fld in s["fields"]:
                stacks[fld["tile"]] = {"file": d / f"s{s['section']}_{fld['tile']}.npy", "section": s["section"],
                                       "scan_z": fld["scan_z_um"], "z": fld["z_um"]}
    tname = lambda rc: f"r{rc[0]:03d}_c{rc[1]:03d}"

    # tile geometry in delivered-image (1.288 um) coordinates
    def box(rc):
        x, y = pos[rc]
        return x * fx, y * fy, (x + TW) * fx, (y + TH) * fy

    # overlap midlines
    ovx = TW - (pos[(rows[0], cols[1])][0] - pos[(rows[0], cols[0])][0])
    ovy = TH - abs(pos[(rows[0], cols[0])][1] - pos[(rows[1], cols[0])][1])
    ramp_x = min(0.5 * ovx, 80.0 / px["x"])
    ramp_y = min(0.5 * ovy, 80.0 / px["y"])

    def ymid(r, c):
        """the tile's span along y between its overlap midlines with the rows above/below (out px)"""
        y, y1 = pos[(r, c)][1], pos[(r, c)][1] + TH
        ys = [pos[(rr, c)][1] for rr in (r - 1, r + 1) if (rr, c) in pos]
        lo, hi = y, y1
        for yo in ys:
            if yo < y:
                lo = (y + yo + TH) / 2.0
            else:
                hi = (yo + y1) / 2.0
        return lo * fy, hi * fy

    def xmid(r, c):
        x, x1 = pos[(r, c)][0], pos[(r, c)][0] + TW
        lo, hi = x, x1
        for cc in (c - 1, c + 1):
            if (r, cc) in pos:
                xo = pos[(r, cc)][0]
                if xo < x:
                    lo = (x + xo + TW) / 2.0
                else:
                    hi = (xo + x1) / 2.0
        return lo * fx, hi * fx

    segs = []
    for (r, c) in sorted(pos):
        lo, hi = ymid(r, c)
        x0 = pos[(r, c)][0]
        # vertical seam to the right neighbour, and this tile's vertical centre line
        if (r, c + 1) in pos:
            xr = pos[(r, c + 1)][0]
            X = (x0 + TW + xr) / 2.0 * fx
            segs.append({"kind": "seam", "dir": "x", "pos": X, "a0": int(lo) + 30, "a1": int(hi) - 30,
                         "tiles": [tname((r, c)), tname((r, c + 1))]})
        segs.append({"kind": "control", "dir": "x", "pos": (x0 + TW / 2.0) * fx, "a0": int(lo) + 30, "a1": int(hi) - 30,
                     "tiles": [tname((r, c))]})
        lo, hi = xmid(r, c)
        y0 = pos[(r, c)][1]
        # horizontal seam to the tile below in the image (larger y), and the tile's horizontal centre line
        below = [rr for rr in (r - 1, r + 1) if (rr, c) in pos and pos[(rr, c)][1] > y0]
        if below:
            yb = pos[(below[0], c)][1]
            Y = (y0 + TH + yb) / 2.0 * fy
            segs.append({"kind": "seam", "dir": "y", "pos": Y, "a0": int(lo) + 30, "a1": int(hi) - 30,
                         "tiles": [tname((r, c)), tname((below[0], c))]})
        segs.append({"kind": "control", "dir": "y", "pos": (y0 + TH / 2.0) * fy, "a0": int(lo) + 30, "a1": int(hi) - 30,
                     "tiles": [tname((r, c))]})
    segs = [s for s in segs if 10 < s["pos"] < (W if s["dir"] == "x" else H) - 10 and s["a1"] - s["a0"] > 100]
    print(S, len(segs), "segments", flush=True)

    def strips(arr, s, lo, hi):
        p = int(np.floor(s["pos"]))
        if s["dir"] == "x":
            return (np.asarray(arr[s["a0"]:s["a1"], p - hi + 1:p - lo + 1], np.float32).mean(1),
                    np.asarray(arr[s["a0"]:s["a1"], p + lo:p + hi], np.float32).mean(1))
        return (np.asarray(arr[p - hi + 1:p - lo + 1, s["a0"]:s["a1"]], np.float32).mean(0),
                np.asarray(arr[p + lo:p + hi, s["a0"]:s["a1"]], np.float32).mean(0))

    for s in segs:
        dl, dr = strips(chans["385"], s, 2, 6)
        tis = (dl > 3 * p20["385"]) & (dr > 3 * p20["385"])
        s["tissue_rows"] = int(tis.sum())
        s["step"] = {}
        for k, arr in chans.items():
            l, r_ = (dl, dr) if k == "385" else strips(arr, s, 2, 6)
            ok = tis & (l > 1.5 * p20[k]) & (r_ > 1.5 * p20[k])
            s["step"][k] = float(np.mean(np.log(r_[ok] / l[ok]))) if ok.sum() >= 100 else None

    # ---- placement against the stacks
    fields = {}

    def field(tile):
        """The stack field resampled to the delivered grid: origin (out px), stack memmap, plane cache, shift."""
        if tile in fields:
            return fields[tile]
        st = stacks[tile]
        arr = np.load(st["file"], mmap_mode="r")
        r, c = map(int, re.match(r"r(\d+)_c(\d+)", tile).groups())
        bx0, by0, bx1, by1 = box((r, c))
        u0, v0 = int(np.ceil(bx0)), int(np.ceil(by0))
        u1, v1 = int(np.floor(bx1)) - 1, int(np.floor(by1)) - 1
        F = {"arr": arr, "u0": u0, "v0": v0, "u1": u1, "v1": v1, "tx": pos[(r, c)][0], "ty": pos[(r, c)][1],
             "planes": {}, "section": st["section"]}
        # shift of the field against the delivered image: plane nearest the scan height
        zi = int(np.argmin(np.abs(np.asarray(st["z"]) - st["scan_z"])))
        P = plane(F, zi)
        m = 60
        crop = P[m:-m, m:-m]
        big = np.asarray(chans["385"][v0 + m - 20:v0 + m - 20 + crop.shape[0] + 40,
                                      u0 + m - 20:u0 + m - 20 + crop.shape[1] + 40], np.float32)
        mm = ncc_fft(np.log1p(big), np.log1p(crop))
        py, px_, pk = subpix(mm)
        F["shift"] = (py - 20, px_ - 20)   # delivered position of field content minus nominal (out px)
        F["shift_ncc"] = pk
        fields[tile] = F
        return F

    def plane(F, z):
        if z in F["planes"]:
            return F["planes"][z]
        uu = np.arange(F["u0"], F["u1"] + 1)
        vv = np.arange(F["v0"], F["v1"] + 1)
        sx = ((uu + 0.5) / fx - F["tx"]) / 2.0 - 0.5          # stack pixels are 2x2 tile pixels
        sy = ((vv + 0.5) / fy - F["ty"]) / 2.0 - 0.5
        img = np.asarray(F["arr"][z], np.float32)
        gy, gx = np.meshgrid(sy, sx, indexing="ij")
        P = ndi.map_coordinates(img, [gy, gx], order=1, mode="nearest").astype(np.float32)
        if len(F["planes"]) > 8:
            F["planes"].pop(next(iter(F["planes"])))
        F["planes"][z] = P
        return P

    def place(s, tile, Wd):
        """vs120_seams.py's placement with window width Wd across the line, in the given field."""
        F = field(tile)
        shy, shx = F["shift"]
        p = s["pos"]
        pp = int(np.floor(p))
        # window spans (delivered px)
        left = (pp - 1 - Wd, pp - 1)
        right = (pp + 3, pp + 3 + Wd)
        if s["dir"] == "x":
            alo, ahi = s["a0"], s["a1"]
            clo, chi = left[0], right[1]
            f_lo, f_hi, g_lo, g_hi = F["u0"], F["u1"] + 1, F["v0"], F["v1"] + 1
            off_c, off_a = shx, shy
        else:
            alo, ahi = s["a0"], s["a1"]
            clo, chi = left[0], right[1]
            f_lo, f_hi, g_lo, g_hi = F["v0"], F["v1"] + 1, F["u0"], F["u1"] + 1
            off_c, off_a = shy, shx
        # both windows (+3 px for the search region) must lie in the field, across and along the line
        if clo - off_c - 3 < f_lo or chi - off_c + 3 > f_hi or alo - off_a < g_lo or ahi - off_a > g_hi:
            return None
        # sharpest plane over the place, native stack pixels, every 2nd pixel (as vs120_seams.py)
        if s["dir"] == "x":
            Y0, Y1, X0, X1 = alo - off_a, ahi - off_a, clo - off_c, chi - off_c
        else:
            Y0, Y1, X0, X1 = clo - off_c, chi - off_c, alo - off_a, ahi - off_a
        sy0 = int(max(0, ((Y0 + 0.5) / fy - F["ty"]) / 2)); sy1 = int(min(750, ((Y1 + 0.5) / fy - F["ty"]) / 2) + 1)
        sx0 = int(max(0, ((X0 + 0.5) / fx - F["tx"]) / 2)); sx1 = int(min(1024, ((X1 + 0.5) / fx - F["tx"]) / 2) + 1)
        arr = F["arr"]
        br = [brenner(np.asarray(arr[z, sy0:sy1:2, sx0:sx1:2], np.float32)) for z in range(arr.shape[0])]
        zb = int(np.argmax(br))
        ref = plane(F, zb)
        res = []
        for (c0, c1) in (left, right):
            if s["dir"] == "x":
                win = np.asarray(chans["385"][alo:ahi, c0:c1], np.float32)
                ey, ex = alo - shy - F["v0"], c0 - shx - F["u0"]
            else:
                win = np.asarray(chans["385"][c0:c1, alo:ahi], np.float32)
                ey, ex = c0 - shy - F["v0"], alo - shx - F["u0"]
            ey, ex = int(round(ey)), int(round(ex))
            y_lo, x_lo = max(ey - 20, 0), max(ex - 20, 0)
            region = ref[y_lo:ey + win.shape[0] + 20, x_lo:ex + win.shape[1] + 20]
            if region.shape[0] < win.shape[0] + 3 or region.shape[1] < win.shape[1] + 3:
                return None
            m = ncc_fft(np.log1p(region), np.log1p(win))
            py, px_, pk = subpix(m)
            res.append((py + y_lo - ey, px_ + x_lo - ex, pk))
        (ay, ax, na), (by, bx, nb) = res
        return {"field": tile, "section": F["section"], "W": Wd, "plane": zb, "plane_at_end": zb in (0, arr.shape[0] - 1),
                "dy_px": by - ay, "dx_px": bx - ax, "ncc": [na, nb],
                "err_um": float(np.hypot(by - ay, bx - ax) * PX_UM)}

    n_try = 0
    for s in segs:
        s["place"] = None
        s["place96"] = None
        cand = [t for t in s["tiles"] if t in stacks]
        if not cand or s["tissue_rows"] < 0.6 * (s["a1"] - s["a0"]):
            continue
        Wd = W_X if s["dir"] == "x" else W_Y
        n_try += 1
        for t in cand:
            q = place(s, t, Wd)
            if q:
                s["place"] = q
                break
        if s["kind"] == "control":
            s["place96"] = place(s, cand[0], 96)
        elif s["place"] is None:
            s["place_note"] = "windows do not fit in one field"
    # sensitivity of the measure to a misplacement between the two tiles, from the blend weights: share of tile B
    # in the right window minus that in the left (1 = the whole misplacement is seen, as across a hard edge)
    sens = {}
    for d_, Wd, ov, ramp, f in (("x", W_X, ovx, ramp_x, fx), ("y", W_Y, ovy, ramp_y, fy)):
        lc = (-(1 + Wd / 2.0)) / f
        rc = (3 + Wd / 2.0) / f
        wl = np.linspace(-(1 + Wd) / f, -1 / f, 50)
        wr = np.linspace(3 / f, (3 + Wd) / f, 50)
        sens[d_] = float(blend_frac(wr, ov, ramp).mean() - blend_frac(wl, ov, ramp).mean())
    meta = {"slide": S, "run": RUNS[S], "px_um": PX_UM, "tile_px": [TW, TH], "overlap_tile_px": [ovx, ovy],
            "overlap_um": [ovx * px["x"], ovy * px["y"]], "blend_ramp_tile_px": [ramp_x, ramp_y],
            "window_px": {"x": W_X, "y": W_Y}, "blend_sensitivity": sens,
            "field_shifts": {t: {"shift_px": list(F["shift"]), "ncc": F["shift_ncc"]} for t, F in fields.items()},
            "stacked_tiles": len(stacks)}
    OUT.mkdir(parents=True, exist_ok=True)
    for s in segs:
        s["slide"] = S
    (OUT / f"fs_seams_{S}.json").write_text(json.dumps({**meta, "segments": segs}))
    for kind in ("seam", "control"):
        ss = [s for s in segs if s["kind"] == kind]
        line = f"  {kind}: "
        for k in CH:
            v = np.array([abs(np.expm1(s["step"][k])) * 100 for s in ss if s["step"][k] is not None])
            line += f"{k} n={v.size} med |step| {np.median(v):.2f}%  " if v.size else f"{k} n=0  "
        for d_ in ("x", "y"):
            pl = [s["place"] for s in ss if s["dir"] == d_ and s["place"] and min(s["place"]["ncc"]) >= 0.6]
            if pl:
                e = np.array([q["err_um"] for q in pl])
                line += f"| {d_} W{pl[0]['W']} n={e.size} med {np.median(e):.2f} um "
        print(line, flush=True)
    print(S, "done", f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    for S in sys.argv[1:]:
        run(S)
