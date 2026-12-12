"""B2 10x scan (b2_2): brightness step across every tile overlap, per channel - raw tiles, and raw / installed 10x flat.
Step = log(median of tile A's overlap / median of tile B's overlap), tissue overlaps only."""
import glob, json, re, sys
import numpy as np, tifffile
d = glob.glob("C:/FathomScan-tmp/obj10x_dec_runs/b2_2/scans/scan_*/area1")[0]
FL = "C:/Users/USER/Documents/FathomScan/flat_reference_10x_ch{}.npy"
pos = {}
for line in open(d + "/TileConfiguration_ch385.txt"):
    m = re.match(r"\s*(\S+?)_ch385\.tif\s*;\s*;\s*\(\s*([-\d.e]+)\s*,\s*([-\d.e]+)", line)
    if m: pos[m.group(1)] = (float(m.group(2)), float(m.group(3)))
rec = {x["tile"]: x for x in json.load(open(d + "/acquisition.json"))["records"] if x["channel"] == "385"}
tiles = sorted(pos)
idx = {(rec[t]["row"], rec[t]["col"]): t for t in tiles if t in rec}
def load(t, ch, flat):
    a = tifffile.imread(f"{d}/{t}_ch{ch}.tif").astype(np.float32) - 16.0
    return a / flat if flat is not None else a
for ch in ("385", "473", "568"):
    flat = np.load(FL.format(ch)).astype(np.float32)
    h, w = tifffile.imread(f"{d}/{tiles[0]}_ch{ch}.tif").shape
    if flat.shape != (h, w):
        from scipy.ndimage import zoom
        flat = zoom(flat, (h / flat.shape[0], w / flat.shape[1]), order=1)
    flat = flat / np.median(flat)
    res = {"raw": {"row": [], "col": []}, "flat": {"row": [], "col": []}}
    n = 0
    for (r, c), t in idx.items():
        for kind, nb in (("col", (r, c + 1)), ("row", (r + 1, c))):
            u = idx.get(nb)
            if u is None: continue
            dx, dy = pos[u][0] - pos[t][0], pos[u][1] - pos[t][1]
            ix, iy = int(round(dx)), int(round(dy))
            # overlap in t's frame: x from ix to w, y from iy (may be negative)
            x0, x1 = max(0, ix), min(w, w + ix); y0, y1 = max(0, iy), min(h, h + iy)
            if x1 - x0 < 20 or y1 - y0 < 20: continue
            for tag, fl in (("raw", None), ("flat", flat)):
                A = load(t, ch, fl)[y0:y1, x0:x1]; B = load(u, ch, fl)[y0 - iy:y1 - iy, x0 - ix:x1 - ix]
                if np.median(A) < 1.5 * 300 or A.shape != B.shape: continue
                res[tag][kind].append(float(np.log(np.median(A) / np.median(B))))
            n += 1
            if n > 400: break
        if n > 400: break
    for tag in ("raw", "flat"):
        for kind in ("row", "col"):
            v = np.array(res[tag][kind])
            if len(v): print(f"{ch} {tag:4s} {kind} seams n={len(v):3d}: median step {np.median(v)*100:+.1f}%  rms {np.sqrt(np.mean(v**2))*100:.1f}%")
