"""Per-piece series entries for sections whose pieces lie apart on the slide: each chosen piece as its own image,
so it gets its own QuickNII placement and its own VisuAlign markers (VisuAlign warps a section's atlas smoothly
and cannot cut it between pieces).

    python piece_entries.py gt1_s004:1,2 gt1_s028:1,3

For each section:pieces given, writes gt1_sNNN_pK.png: the section image cropped to piece K's box (plus MARGIN_PX)
with every other piece of tissue set to black (the pieces as numbered in gt1_sNNN_pieces.png / _pieces_view.png -
found in the image alone, nothing from any fit). Then gt1_pieces_series.json and .xml: one entry per piece, its
nr the section's own (so QuickNII spaces pieces of one section at one position), and pieces_entries.tsv: piece
image, section image, piece number, and the crop's offset (row, column) in the section image - for putting the
pieces' placements back together when scoring. Run again with more sections: earlier entries are kept.
Needs numpy and Pillow.
"""

import csv
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image

MARGIN_PX = 30          # glass kept round a piece's box (10 um px: 0.3 mm)
HERE = Path(__file__).resolve().parent


def section_nr(name):
    series = json.loads((HERE / "gt1_series.json").read_text())
    for s in series["slices"]:
        if s["filename"] == f"{name}.png":
            return int(s["nr"])
    raise SystemExit(f"{name}.png is not in gt1_series.json")


def make(name, pieces):
    img = np.asarray(Image.open(HERE / f"{name}.png"))
    lab = np.asarray(Image.open(HERE / f"{name}_pieces.png"))
    out = []
    for k in pieces:
        m = lab == k
        if not m.any():
            raise SystemExit(f"{name} has no piece {k} (see {name}_pieces_view.png)")
        rows, cols = np.nonzero(m)
        r0, r1 = max(0, rows.min() - MARGIN_PX), min(img.shape[0], rows.max() + 1 + MARGIN_PX)
        c0, c1 = max(0, cols.min() - MARGIN_PX), min(img.shape[1], cols.max() + 1 + MARGIN_PX)
        crop = img[r0:r1, c0:c1].copy()
        other = (lab[r0:r1, c0:c1] > 0) & ~m[r0:r1, c0:c1]
        crop[other] = 0
        fn = f"{name}_p{k}.png"
        Image.fromarray(crop).save(HERE / fn)
        out.append({"filename": fn, "section": f"{name}.png", "piece": k, "r0": int(r0), "c0": int(c0),
                    "width": crop.shape[1], "height": crop.shape[0]})
    return out


def main(args):
    tsv = HERE / "pieces_entries.tsv"
    have = {}
    if tsv.exists():
        with open(tsv) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                have[r["filename"]] = r
    for a in args:
        name, _, ks = a.partition(":")
        name = name.removesuffix(".png")
        pieces = [int(k) for k in ks.split(",") if k.strip()]
        if not pieces:
            raise SystemExit(f"{a}: give the pieces, e.g. {name}:1,2")
        nr = section_nr(name)
        for e in make(name, pieces):
            e["nr"] = nr
            have[e["filename"]] = e
    rows = sorted(have.values(), key=lambda r: (int(r["nr"]), r["filename"]))
    with open(tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["filename", "section", "piece", "nr", "r0", "c0", "width", "height"],
                           delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in w.fieldnames})
    slices = [{"filename": r["filename"], "nr": int(r["nr"]), "width": int(r["width"]), "height": int(r["height"])}
              for r in rows]
    series = {"name": "gt1_pieces", "target": "ABA_Mouse_CCFv3_2017_25um.cutlas",
              "target-resolution": [456, 528, 320], "slices": slices}
    (HERE / "gt1_pieces_series.json").write_text(json.dumps(series, indent=1))
    xml = ["<?xml version='1.0' encoding='UTF-8'?>", "<series name='gt1_pieces'>"]
    xml += [f"<slice filename='{d['filename']}' nr='{d['nr']}' width='{d['width']}' height='{d['height']}'/>"
            for d in slices]
    xml.append("</series>")
    (HERE / "gt1_pieces_series.xml").write_text("\n".join(xml) + "\n")
    print(f"{len(slices)} piece entries in gt1_pieces_series.json / .xml")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1:])
