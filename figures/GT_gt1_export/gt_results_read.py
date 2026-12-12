"""Read a results file saved by gt_tool.html (gt_results_<initials>_<series>.json).

    python gt_results_read.py gt_results_RH_gt1_pilot_quicknii.json

Prints each section's state (done, minutes, confidence, pieces moved, warp points). As a module, read(path) gives
{file: (entry, labels)}, labels the section's final atlas on the image's grid as Allen structure ids (int64, 0 =
outside the brain): what the GT maker saw when saving - the QuickNII cut, each piece's move, then the warp.
"""

import base64
import io
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent


def read(path):
    res = json.loads(Path(path).read_text(encoding="utf-8"))
    onto = json.loads((HERE / "gt_tool" / "ontology.json").read_text(encoding="utf-8"))
    ids = np.array([o["id"] for o in onto], np.int64)
    out = {}
    for e in res["sections"]:
        png = e.get("labels_png")
        labels = None
        if png:
            rgb = np.asarray(Image.open(io.BytesIO(base64.b64decode(png.split(",", 1)[1]))).convert("RGB"))
            idx = rgb[..., 0].astype(np.int64) + 256 * rgb[..., 1].astype(np.int64)
            if idx.max() >= len(ids):
                raise ValueError(f"{e['file']}: atlas index {idx.max()} past the ontology ({len(ids)})")
            labels = ids[idx]
        out[e["file"]] = (e, labels)
    return res, out


def main():
    res, secs = read(sys.argv[1])
    print(f"maker {res['maker']}, QuickNII file {res['quicknii']}, saved {res['saved']}")
    for f, (e, lab) in secs.items():
        moved = [k for k, p in e["pieces"].items() if (p["tx"], p["ty"], p["rot"], p["sx"], p["sy"]) != (0, 0, 0, 1, 1)]
        print(f"  {f}: {'done' if e['done'] else 'open'}, {e['minutes']} min, confidence {e['confidence'] or '-'}, "
              f"pieces moved {moved or '-'}, {len(e['markers'])} warp point(s), "
              f"atlas {'-' if lab is None else f'{lab.shape[1]}x{lab.shape[0]}, {int((lab > 0).sum())} px in the brain'}")


if __name__ == "__main__":
    main()
