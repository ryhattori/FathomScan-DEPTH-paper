"""Final pipeline output (FathomScan e35bd90 (lobe fix) replay of the 25 Nov brain) in DEPTH blue, for Figs 1a and 4e."""
import sys, json
from pathlib import Path
NS = [int(a) for a in sys.argv[1:]]
sys.argv = [sys.argv[0]]
exec(open("app_render_lobe.py").read().split("for n in map(int")[0])
info = {}
for n in NS:
    it = by_n[n]; img, upx = A.snap_image(it.slide, it.section, "385")
    pl = it.section.placement
    Image.fromarray(outline(grey(img), labels_for(it, pl, upx), (213, 94, 0))).save(f"render/s{n:03d}_pipeline.png")
    info[n] = round(pl.ap_um / 1000, 2); print(n, info[n], flush=True)
json.dump(info, open("render/ap_pipeline.json", "w"), indent=1)
