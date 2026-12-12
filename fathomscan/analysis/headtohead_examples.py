"""The same piece of tissue from each tool's delivered whole-slide image (3 October 2026).

    python headtohead_examples.py [x_um,y_um] [w_um,h_um]

Cuts one stage rectangle (default: centred on the corner where four fields meet, chosen by
the caller) out of FathomScan's stitched files (reg_1: fields placed by their seams) and Fiji's fused images of the
Micro-Manager and Launcher tiles, three channels each, at full resolution. Stage to pixel:
FathomScan's files carry their stage rectangle; Fiji's are placed from the tile nearest the
rectangle's centre (its registered position, its stage centre, 1.6901 x 1.6897 um/px, image
y = -stage y, as experiments/fiji_stitch.py lays tiles out). Writes
figures/assets/headtohead_examples.npz (uint16 crops, key "<tool>|<channel>") and .json.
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
OUT = HERE.parent / "figures" / "assets"
CHANNELS = ("385", "473", "568")
UPP_FIJI = (1.6901, 1.6897)
TH, TW = 1500, 2048


def read_layout(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)(?:, [-\d.eE]+)?\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(4)), float(m.group(3)))
    return out


def fathomscan_crop(tag, cx, cy, w, h):
    area = Path(glob.glob(str(H / "fathomscan_runs" / tag / "scans" / "scan_*" / "area1"))[0])
    out = {}
    for ch in CHANNELS:
        p = area / f"stitched_ch{ch}.tif"
        with tifffile.TiffFile(str(p)) as t:
            meta = json.loads(t.pages[0].description)["fathomscan"]
        upp = meta["um_per_px"]
        x0, y0, x1, y1 = meta["stage_rect_um"]
        img = tifffile.memmap(str(p))
        r0 = int(round((y1 - (cy + h / 2)) / upp))
        c0 = int(round(((cx - w / 2) - x0) / upp))
        out[ch] = np.array(img[r0:r0 + int(round(h / upp)), c0:c0 + int(round(w / upp))])
    return out


def fiji_crop(run, fiji_sub, layout_name, cx, cy, w, h):
    lay = read_layout(H / run / "tiles" / layout_name)
    my = min(v[0] for v in lay.values())
    mx = min(v[1] for v in lay.values())
    recs = json.loads((H / run / "tiles" / "records.json").read_text())["records"]
    centre = {(r["row"], r["col"]): (r["x"], r["y"]) for r in recs if r["channel"] == "385"}
    have = [rc for rc in lay if rc in centre]
    if not have:
        return None
    rc = min(have, key=lambda k: (centre[k][0] - cx) ** 2 + (centre[k][1] - cy) ** 2)
    tx, ty = centre[rc]
    ly, lx = lay[rc][0] - my, lay[rc][1] - mx
    # pixel of the rectangle's top-left corner in the fused image
    r0 = int(round(ly + TH / 2 + (ty - (cy + h / 2)) / UPP_FIJI[1]))
    c0 = int(round(lx + TW / 2 + ((cx - w / 2) - tx) / UPP_FIJI[0]))
    out = {}
    for ch in CHANNELS:
        p = H / run / fiji_sub / f"ch{ch}" / "img_t1_z1_c1"
        if not p.exists():
            return None
        try:
            img = tifffile.memmap(str(p))
        except Exception:  # noqa: BLE001
            img = tifffile.imread(str(p))
        out[ch] = np.array(img[max(r0, 0):r0 + int(round(h / UPP_FIJI[1])),
                               max(c0, 0):c0 + int(round(w / UPP_FIJI[0]))])
    return {"crops": out, "via": f"r{rc[0]}c{rc[1]}"}


cx, cy = (float(v) for v in (sys.argv[1] if len(sys.argv) > 1 else "16550.0,51234.2").split(","))
w, h = (float(v) for v in (sys.argv[2] if len(sys.argv) > 2 else "1600,1200").split(","))
crops, meta = {}, {"centre_um": [cx, cy], "size_um": [w, h], "tools": {}}
fs = fathomscan_crop("reg_1", cx, cy, w, h)  # the current software: placed by seams, corrected flats
crops["FathomScan"] = fs
meta["tools"]["FathomScan"] = {"source": "reg_1 stitched_ch*.tif"}
for tool, run, sub, lay in (("Micro-Manager + AF", "micromanager", "fiji", "TileConfiguration_385.registered.txt"),
                            ("Zaber Launcher + AF", "launcher_af", "fiji_stage", "TileConfiguration_385.txt"),
                            ("Zaber Launcher, no AF", "launcher_noaf", "fiji", "TileConfiguration_385.registered.txt")):
    try:
        r = fiji_crop(run, sub, lay, cx, cy, w, h)
    except FileNotFoundError:
        r = None
    if r is None:
        print(f"{tool}: not available")
        continue
    crops[tool] = r["crops"]
    meta["tools"][tool] = {"source": f"{run}/{sub}", "placed_via": r["via"]}
arrays = {f"{t}|{ch}": a for t, d in crops.items() for ch, a in d.items()}
for k, a in arrays.items():
    print(k, a.shape, a.dtype, int(a.min()), int(np.percentile(a, 50)), int(a.max()))
OUT.mkdir(parents=True, exist_ok=True)
np.savez_compressed(OUT / "headtohead_examples.npz", **arrays)
(OUT / "headtohead_examples.json").write_text(json.dumps(meta, indent=1))
