"""Draft 12 (4 Dec 2026), new Figs. 1a and 4d: every section of the 25 Nov brain (fast_1c run, replayed on FathomScan
21dfb60, C:/FathomScan-tmp/replay_fast1cdt1) cut from the slide as it lies - DAPI, 10 um/px, 0.3 mm of glass round
it, nothing from any fit - as the E8 sections were (gt_export.py). Numbered in series order. Also records what
FathomScan found for each (pieces, notes, AP), used only to describe the damage, never an error.
    python v12_export_nov25.py <replay folder> <out folder>"""
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image

sys.path.insert(0, "C:/Users/USER/FathomScan")
from PySide6.QtGui import QGuiApplication  # noqa: E402

app = QGuiApplication([])
from fathomscan import atlas as A  # noqa: E402

R, OUT = Path(sys.argv[1]), Path(sys.argv[2])
(OUT / "img").mkdir(parents=True, exist_ok=True)
entries = []
for s in ("slot1", "slot2", "slot3", "slot4"):
    sl, ss, _name, _doc = A.load_registration(R / s / "atlas_registration.json")
    entries.append(A.SlideEntry(R / s, sl, ss))
items = A.series_items(entries)
rows = []
for it in items:
    sec = A.real_section(it.section)
    plain = A.Section(sec.number, tuple(sec.box))
    img, upx = A.section_image(entries[it.slide_index - 1].slide, plain, "385", 10.0, margin_um=300.0, average=True)
    name = f"nov25_s{it.number:03d}.png"
    Image.fromarray(A.to_uint8(np.asarray(img, np.float32), 0.5, 99.8)).save(OUT / "img" / name)
    pl = it.section.placement
    rows.append({"file": name, "n": it.number, "slide": it.slide_index, "box": list(map(int, sec.box)), "upx": upx,
                 "pieces": len(sec.pieces or []), "note": sec.note, "ap_mm": None if pl is None else pl.ap_um / 1000,
                 "torn": bool(pl is not None and pl.pieces), "mirrored": bool(pl is not None and pl.mirrored)})
    print(rows[-1], flush=True)
json.dump(rows, open(OUT / "sections.json", "w"), indent=0)
print(len(rows), "sections")
