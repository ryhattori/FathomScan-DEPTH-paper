"""Export a Micro-Manager (NDTiff) benchmark dataset to plain TIFF + records.

    python mm_export.py <run_dir> <out_dir> <positions.json> [channels=385,473,568]

channels= limits the export (e.g. channels=385 for a run that is only scored
against the 385-nm ground truth). Position index i is the run's i-th position: from mm_timing.json's "order"
when the run recorded one (mm_scan_offset.py, snake order), else the order
of positions.json (mm_scan.py). "z" is where the frame was taken (the
height after the autofocus and any offset), "z_lock" the autofocus lock.
"""
import glob
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
from ndtiff import Dataset

root = Path(sys.argv[1])
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
ds_dir = sorted(glob.glob(str(root / "mm_scan*")))[-1]
ds = Dataset(ds_dir)
timing = json.loads((root / "mm_timing.json").read_text())
af = {a["position"]: a for a in timing["autofocus"]}
pos = timing.get("order") or json.loads(Path(sys.argv[3]).read_text())
opts = dict(a.split("=", 1) for a in sys.argv[4:])
channels = opts.get("channels", "385,473,568").split(",")
recs = []
for i, p in enumerate(pos):
    a = af.get(i, {})
    for ch in channels:
        img = ds.read_image(position=i, channel=ch)
        md = ds.read_metadata(position=i, channel=ch)
        fn = f"r{p['row']:03d}_c{p['col']:03d}_ch{ch}.tif"
        tifffile.imwrite(str(out / fn), np.asarray(img))
        z_md = md.get("ZPosition_um_Intended", md.get("ZPositionUm"))
        recs.append({"row": p["row"], "col": p["col"], "channel": ch, "file": fn,
                     "x": float(md.get("XPosition_um_Intended", md.get("XPositionUm", p["x"]))),
                     "y": float(md.get("YPosition_um_Intended", md.get("YPositionUm", p["y"]))),
                     "z": float(a["z"]) if a.get("z") is not None else float(z_md),
                     "z_metadata": None if z_md is None else float(z_md),
                     "z_af": a.get("z"), "z_lock": a.get("z_lock"), "af_ok": a.get("ok"),
                     "af_error": a.get("error"), "af_seconds": a.get("seconds"),
                     "elapsed_ms": md.get("ElapsedTime-ms")})
json.dump({"records": recs, "seconds": timing["seconds"]}, open(out / "records.json", "w"), indent=1)
print(len(recs), "images exported")
