"""QuickNII files for the per-piece entries (after piece_entries.py): each piece image as a 24-bit RGB PNG in rgb\,
and rgb\gt1_pieces_start.xml / .json - each piece starting from its section's DeepSlice start (deepslice_all64.json)
cut down to the piece's crop, so a piece starts where the section's start puts that part of the image.

    python pieces_start.py

The crop of a section image at (r0, c0), w x h, of a W x H image: o' = o + (c0 / W) u + (r0 / H) v, u' = u w / W,
v' = v h / H (QuickNII's anchoring maps the image's 0..1 across and down onto o + x u + y v).
"""

import csv
import json
from pathlib import Path

from PIL import Image

HERE = Path(__file__).resolve().parent
RGB = HERE / "rgb"
K = "ox oy oz ux uy uz vx vy vz".split()


def main():
    ds = {s["filename"]: s for s in json.loads((HERE / "deepslice_all64.json").read_text())["slices"]}
    rows = list(csv.DictReader((HERE / "pieces_entries.tsv").open(encoding="utf-8"), delimiter="\t"))
    out = {"name": "gt1_pieces_start", "target": "ABA_Mouse_CCFv3_2017_25um.cutlas",
           "target-resolution": [456, 528, 320], "slices": []}
    for r in rows:
        im = Image.open(HERE / r["filename"]).convert("RGB")
        im.save(RGB / r["filename"])
        sec = ds[r["section"]]
        W, H = sec["width"], sec["height"]
        a = sec["anchoring"]
        o, u, v = a[0:3], a[3:6], a[6:9]
        r0, c0, w, h = int(r["r0"]), int(r["c0"]), int(r["width"]), int(r["height"])
        assert (w, h) == im.size, r["filename"]
        o2 = [o[i] + c0 / W * u[i] + r0 / H * v[i] for i in range(3)]
        u2 = [x * w / W for x in u]
        v2 = [x * h / H for x in v]
        out["slices"].append({"filename": r["filename"], "nr": int(r["nr"]), "width": w, "height": h,
                              "anchoring": o2 + u2 + v2, "markers": []})
    (RGB / "gt1_pieces_start.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    nrs = [s["nr"] for s in out["slices"]]
    lines = ['<?xml version="1.0" encoding="UTF-8"?>',
             f'<series name="{out["name"]}" first="{min(nrs)}" last="{max(nrs)}">']
    for s in out["slices"]:
        anc = "&amp;".join(f"{k}={x}" for k, x in zip(K, s["anchoring"]))
        lines.append(f'<slice filename="{s["filename"]}" nr="{s["nr"]}" width="{s["width"]}" '
                     f'height="{s["height"]}" anchoring="{anc}"/>')
    (RGB / "gt1_pieces_start.xml").write_text("\r\n".join(lines + ["</series>"]) + "\r\n", encoding="utf-8")
    print(len(out["slices"]), "piece entries in rgb\\gt1_pieces_start.xml / .json")


if __name__ == "__main__":
    main()
