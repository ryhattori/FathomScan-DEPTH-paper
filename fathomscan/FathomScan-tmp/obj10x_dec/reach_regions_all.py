"""B2/B3 (12 Oct scan slots 2, 3): each section's stage box (from the 4x tile positions), and which lie wholly within the
10x's reach (Y <= 66570 um less half a 10x field and a margin). 1 Dec 2026."""
import json, re, sys
import numpy as np
sys.path.insert(0, "C:/Users/USER/FathomScan")
from PySide6.QtGui import QGuiApplication
app = QGuiApplication([])
from fathomscan import atlas as A
B = "E:/Ryoma/FathomScan-data/tmp_from_C_20261021/brain_fast_oct12/scan_20261012_210845"
Y_LIMIT, HALF_FOV_Y, MARGIN = 66570.0, 1035.0 / 2, 200.0
out = {}
for k in (1, 2, 3, 4):
    d = f"{B}/slot{k}"
    sl = A.Slide.from_folder(d, turn=0)
    rec = {r["tile"]: r for r in json.load(open(d + "/acquisition.json"))["records"] if r["channel"] == "385"}
    pos = {}
    for line in open(d + "/TileConfiguration_ch385.txt"):
        m = re.match(r"\s*(\S+?)_ch385\.tif\s*;\s*;\s*\(\s*([-\d.e]+)\s*,\s*([-\d.e]+)", line)
        if m: pos[m.group(1)] = (float(m.group(2)), float(m.group(3)))
    # fit stage = a + M * pixel (pixel = tile origin + half a tile), least squares over tiles
    P = np.array([pos[t] for t in pos if t in rec]); S = np.array([(rec[t]["actual_x_um"], rec[t]["actual_y_um"]) for t in pos if t in rec])
    G = np.c_[P, np.ones(len(P))]
    cx, *_ = np.linalg.lstsq(G, S[:, 0], rcond=None); cy, *_ = np.linalg.lstsq(G, S[:, 1], rcond=None)
    tw = (np.median(np.diff(sorted({p[0] for p in pos.values()})))) if False else None
    ov, step = sl.overview("385", 1400)
    secs = A.find_sections(np.asarray(ov, np.float32), step, sl.um_per_px)
    # tile centre offset: the tile's stage position is its centre; its pixel position its top-left -> add half a tile
    w, h = 3532.8 / sl.um_per_px, 2587.5 / sl.um_per_px
    def stage(px, py):
        px, py = px - w / 2, py - h / 2
        return cx[0] * px + cx[1] * py + cx[2], cy[0] * px + cy[1] * py + cy[2]
    rows = []
    for s in secs:
        r0, c0, r1, c1 = s.box
        xs, ys = zip(*[stage(c, r) for c in (c0, c1) for r in (r0, r1)])
        ok = max(ys) <= Y_LIMIT - HALF_FOV_Y - MARGIN
        rows.append({"box_px": [int(v) for v in s.box], "x": [round(min(xs)), round(max(xs))], "y": [round(min(ys)), round(max(ys))],
                     "area": round(s.area_mm2, 1), "reachable": bool(ok)})
    out[f"B{k}"] = rows
    n_ok = sum(r["reachable"] for r in rows)
    print(f"B{k}: {len(rows)} found pieces, {n_ok} wholly reachable; stage y of pieces {min(r['y'][0] for r in rows)}-{max(r['y'][1] for r in rows)}; "
          f"fit residual {np.abs(G @ cx - S[:,0]).max():.1f}/{np.abs(G @ cy - S[:,1]).max():.1f} um")
    for r in sorted(rows, key=lambda r: -r["y"][1]): print("   ", r["y"], r["x"], r["area"], "OK" if r["reachable"] else "beyond reach")
json.dump(out, open("C:/FathomScan-tmp/obj10x_dec/reach_regions.json", "w"), indent=1)
