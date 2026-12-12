"""Fit a linear tilt correction to the installed 10x flats from a scan's tile overlaps (1 Dec 2026), and score scans
with old / corrected flats. Corrected image = raw / (flat * C), C = exp(ax*(x/w-0.5) + ay*(y/h-0.5)): an overlap's
step changes by -(ax*dx/w + ay*dy/h) for tile offsets dx, dy (px).
  python flat_tilt.py fit <run>        -> flat_tilt_fit.json
  python flat_tilt.py score <run> [json]"""
import glob, json, re, sys
import numpy as np, tifffile
FL = "C:/Users/USER/Documents/FathomScan/flat_reference_10x_ch{}.npy"
OUT = "C:/FathomScan-tmp/obj10x_dec/flat_tilt_fit.json"


def pairs(run, ch, cap=500):
    d = glob.glob(f"C:/FathomScan-tmp/obj10x_dec_runs/{run}/scans/scan_*/area1")[0]
    pos = {}
    for line in open(f"{d}/TileConfiguration_ch385.txt"):
        m = re.match(r"\s*(\S+?)_ch385\.tif\s*;\s*;\s*\(\s*([-\d.e]+)\s*,\s*([-\d.e]+)", line)
        if m: pos[m.group(1)] = (float(m.group(2)), float(m.group(3)))
    rec = {x["tile"]: x for x in json.load(open(f"{d}/acquisition.json"))["records"] if x["channel"] == "385"}
    idx = {(rec[t]["row"], rec[t]["col"]): t for t in pos if t in rec}
    flat = np.load(FL.format(ch)).astype(np.float32); flat /= np.median(flat)
    cache = {}
    def img(t):
        if t not in cache:
            cache[t] = (tifffile.imread(f"{d}/{t}_ch{ch}.tif").astype(np.float32) - 16.0) / flat
            if len(cache) > 60: cache.pop(next(iter(cache)))
        return cache[t]
    h, w = flat.shape
    out = []
    for (r, c), t in sorted(idx.items()):
        for nb in ((r, c + 1), (r + 1, c)):
            u = idx.get(nb)
            if u is None: continue
            ix, iy = int(round(pos[u][0] - pos[t][0])), int(round(pos[u][1] - pos[t][1]))
            x0, x1 = max(0, ix), min(w, w + ix); y0, y1 = max(0, iy), min(h, h + iy)
            if x1 - x0 < 20 or y1 - y0 < 20: continue
            A = img(t)[y0:y1, x0:x1]; B = img(u)[y0 - iy:y1 - iy, x0 - ix:x1 - ix]
            if A.shape != B.shape or np.median(A) < 450: continue
            out.append((float(np.log(np.median(A) / np.median(B))), ix / w, iy / h, "col" if nb[1] != c else "row"))
            if len(out) >= cap: return out, (h, w)
    return out, (h, w)


def score(run, fit=None):
    for ch in ("385", "473", "568"):
        p, _ = pairs(run, ch)
        ax, ay = (fit[ch]["ax"], fit[ch]["ay"]) if fit else (0.0, 0.0)
        for kind in ("row", "col"):
            v = np.array([s - ax * dx - ay * dy for s, dx, dy, k in p if k == kind])
            if len(v): print(f"   {ch} {kind} n={len(v):3d}: median {np.median(v)*100:+.1f}%  rms {np.sqrt(np.mean(v**2))*100:.1f}%")


if sys.argv[1] == "fit":
    fit = {}
    for ch in ("385", "473", "568"):
        p, (h, w) = pairs(sys.argv[2], ch)
        S = np.array([q[0] for q in p]); G = np.array([[q[1], q[2]] for q in p])
        # robust: two passes, dropping the worst 10%
        coef, *_ = np.linalg.lstsq(G, S, rcond=None)
        r = np.abs(S - G @ coef); keep = r <= np.percentile(r, 90)
        coef, *_ = np.linalg.lstsq(G[keep], S[keep], rcond=None)
        fit[ch] = {"ax": float(coef[0]), "ay": float(coef[1]), "pairs": len(p), "shape": [h, w]}
        print(ch, "tilt across the field: x", f"{coef[0]*100:+.1f}%", "y", f"{coef[1]*100:+.1f}%", "from", len(p), "overlaps")
    json.dump(fit, open(OUT, "w"), indent=1)
    print("score on the fitting scan, old flats:"); score(sys.argv[2])
    print("score on the fitting scan, corrected:"); score(sys.argv[2], fit)
else:
    fit = json.load(open(sys.argv[3] if len(sys.argv) > 3 else OUT))
    print(sys.argv[2], "old flats:"); score(sys.argv[2])
    print(sys.argv[2], "corrected:"); score(sys.argv[2], fit)
