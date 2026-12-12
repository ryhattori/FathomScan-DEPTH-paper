"""Contact sheet of the sections damage_survey.py flags for one brain. argv: label out.jpg"""
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

label, outp = sys.argv[1], sys.argv[2]
sys.argv = sys.argv[:1]
import score_e8_gt1 as S  # noqa: E402
A = S.A
R = json.loads((S.E8.parent / "damage_survey" / "damage_survey.json").read_text())[label]
want = [x for x in R["rows"] if x["damaged"]]
tiles = []
cache = {}
for x in want:
    rf = Path(R["folder"]) / x["slot"]
    if rf not in cache:
        cache[rf] = A.load_registration(rf / "atlas_registration.json")
    slide, secs, _a, _ = cache[rf]
    s = next(s for s in secs if s.number == x["section"])
    sec = A.real_section(s)
    img, upx = A.section_image(slide, A.Section(sec.number, tuple(sec.box)), "385", 20.0, margin_um=300, average=True)
    im = Image.fromarray(A.to_uint8(np.asarray(img, np.float32), 0.5, 99.8)).convert("RGB")
    im.thumbnail((280, 210))
    t = Image.new("RGB", (280, 228))
    t.paste(im, (0, 18))
    ImageDraw.Draw(t).text((3, 2), f"{x['slide']}/{x['section']} {x['pieces_mm2'][:4]}", fill=(255, 220, 0))
    tiles.append(t)
cols = 6
sheet = Image.new("RGB", (280 * cols, 228 * max(1, -(-len(tiles) // cols))))
for i, t in enumerate(tiles):
    sheet.paste(t, ((i % cols) * 280, (i // cols) * 228))
sheet.save(outp, quality=85)
print(len(tiles))
