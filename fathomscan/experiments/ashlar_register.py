"""ASHLAR on a FathomScan scan's raw tiles (4 October 2026), for Fig. 4d,e.

    JAVA_HOME=<Fiji's bundled JDK> <fsbench-venv>/python ashlar_register.py <area dir> [mosaic=1]

ASHLAR 1.20 (Muhlich et al., Bioinformatics 2022) is run through its Python API with a reader that
serves FathomScan's tiles (r###_c###_ch{385,473,568}.tif) at the positions of FathomScan's own
stage-lattice layout (TileConfiguration_ch385.txt: the calibrated lattice, pixels), the same starting
point Fiji was given, at 1.69 um per pixel; the EdgeAligner registers the 385-nm channel with its default
parameters (max_shift 15 um, alpha 0.01, no filter). Its registered positions are written to
ashlar_positions.json as {"r,c": [y, x]} pixels, scored on the seam-straddling frames by
analysis/seam_methods_same_scan.py. With mosaic=1 the three channels are then merged and written as one
pyramidal OME-TIFF (deleted afterwards; only its timing is kept), so the time to a stitched image can be
set beside Fiji's and FathomScan's.
"""
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import tifffile
from ashlar import reg

A = Path(sys.argv[1]).resolve()
OPTS = dict(a.split("=", 1) for a in sys.argv[2:])
CHANNELS = ("385", "473", "568")
UPP = 1.69


def read_layout(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"r(\d+)_c(\d+)_ch\d+\.tif; ; \(([-\d.eE]+), ([-\d.eE]+)(?:, [-\d.eE]+)?\)", line.strip())
        if m:
            out[(int(m.group(1)), int(m.group(2)))] = (float(m.group(4)), float(m.group(3)))     # (y, x)
    return out


layout = read_layout(A / "TileConfiguration_ch385.txt")
keys = sorted(layout)
shape = tifffile.imread(str(A / f"r{keys[0][0]:03d}_c{keys[0][1]:03d}_ch385.tif")).shape


class FSMetadata(reg.Metadata):
    @property
    def _num_images(self):
        return len(keys)

    @property
    def num_channels(self):
        return len(CHANNELS)

    @property
    def pixel_size(self):
        return UPP

    @property
    def pixel_dtype(self):
        return np.dtype(np.uint16)

    def tile_position(self, i):
        return np.array(layout[keys[i]])

    def tile_size(self, i):
        return np.array(shape)


class FSReader(reg.Reader):
    def __init__(self):
        self.metadata = FSMetadata()

    def read(self, series, c):
        r, cc = keys[series]
        return tifffile.imread(str(A / f"r{r:03d}_c{cc:03d}_ch{CHANNELS[c]}.tif"))


reader = FSReader()
t0 = time.perf_counter()
aligner = reg.EdgeAligner(reader, channel=0, do_make_thumbnail=False, verbose=False)
aligner.run()
t_reg = time.perf_counter() - t0
# positions are shifted so the mosaic starts at 0; put them back on the layout's origin (only
# differences between fields are scored, but keep them comparable to the layout)
pos = aligner.positions + aligner.origin
out = {"tool": "ASHLAR 1.20", "area": str(A), "register_s": t_reg, "fields": len(keys),
       "positions_yx_px": {f"{k[0]},{k[1]}": [float(p[0]), float(p[1])] for k, p in zip(keys, pos)}}
print(f"registered {len(keys)} tiles in {t_reg:.1f} s")
if OPTS.get("mosaic") == "1":
    aligner.reader = aligner.reader.reader
    t1 = time.perf_counter()
    mosaics = [reg.Mosaic(aligner, aligner.mosaic_shape, channels=[c]) for c in range(len(CHANNELS))]
    path = A / "ashlar_mosaic.ome.tif"
    reg.PyramidWriter(mosaics, str(path), verbose=False).run()
    out["mosaic_s"] = time.perf_counter() - t1
    out["mosaic_bytes"] = path.stat().st_size
    print(f"merged and wrote 3 channels in {out['mosaic_s']:.1f} s ({out['mosaic_bytes'] / 1e9:.2f} GB)")
(A / "ashlar_positions.json").write_text(json.dumps(out, indent=1))
if OPTS.get("mosaic") == "1":
    del mosaics, aligner
    import gc
    gc.collect()
    try:
        path.unlink()
    except PermissionError:
        print("mosaic file still open; delete it after exit:", path)
