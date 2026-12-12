"""A replay copy of a whole-brain scan as it stood when placing began: stitched images hard-linked (never written by
the atlas), the slides' preparation (atlas_cache files older than `cutoff`) copied, no registration. argv: scan dir,
destination, cutoff 'YYYY-mm-dd HH:MM:SS'."""
import os, shutil, sys, time
from datetime import datetime
from pathlib import Path

src, dst, cutoff = Path(sys.argv[1]), Path(sys.argv[2]), datetime.strptime(sys.argv[3], "%Y-%m-%d %H:%M:%S").timestamp()
if dst.exists():
    shutil.rmtree(dst)
for slot in sorted(p for p in src.iterdir() if p.is_dir()):
    out = dst / slot.name
    (out / "atlas_cache").mkdir(parents=True)
    for f in slot.glob("stitched_ch*.tif"):
        os.link(f, out / f.name)
    for name in ("acquisition.json", "TileConfiguration_ch385.txt"):
        if (slot / name).exists():
            shutil.copy2(slot / name, out / name)
    kept = 0
    for f in (slot / "atlas_cache").iterdir():
        if f.is_file() and f.stat().st_mtime < cutoff:
            shutil.copy2(f, out / "atlas_cache" / f.name)
            kept += 1
    print(slot.name, "cache files kept:", kept, "of", len(list((slot / "atlas_cache").iterdir())))
for f in ("registered_offsets.json",):
    if (src / f).exists():
        shutil.copy2(src / f, dst / f)
print("ready:", dst)
