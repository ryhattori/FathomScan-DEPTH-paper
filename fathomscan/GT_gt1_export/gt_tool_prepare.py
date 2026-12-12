"""Data for gt_tool.html (run once; writes gt_tool\):

  atlas_idx_u16.gz   the Allen CCFv3 2017 annotation at 25 um (BrainGlobe allen_mouse_25um v1.2), each voxel's
                     structure as an index into ontology.json, uint16, C order (AP 528, DV 320, ML 456), gzip
  ontology.json      index -> Allen id, acronym, name, colour, structure path
  pieces.json        per section image: its big pieces of tissue (>= BIG_MM2; else its largest), each with its
                     centroid, and owner\<image>_owner.png: every pixel's nearest big piece (1..n) - the piece
                     whose atlas is shown there (pieces numbered as in <image>_pieces.png / _pieces_view.png),
                     in red; tissue (any piece) 255 in green

Only the atlas and the images are read: nothing from FathomScan or from any fit.

    python gt_tool_prepare.py
"""

import gzip
import json
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image
from scipy import ndimage

HERE = Path(__file__).resolve().parent
OUT = HERE / "gt_tool"
ATLAS = Path.home() / ".brainglobe" / "allen_mouse_25um_v1.2"
UM_PER_PX = 10.14
BIG_MM2 = 1.0


def atlas():
    a = tifffile.imread(ATLAS / "annotation.tiff")
    assert a.shape == (528, 320, 456), a.shape
    ids, inv = np.unique(a, return_inverse=True)
    assert ids[0] == 0
    (OUT / "atlas_idx_u16.gz").write_bytes(gzip.compress(inv.reshape(a.shape).astype("<u2").tobytes(), 6))
    st = {s["id"]: s for s in json.loads((ATLAS / "structures.json").read_text())}
    onto = []
    for i, sid in enumerate(ids.tolist()):
        if sid == 0:
            onto.append({"i": 0, "id": 0, "acronym": "", "name": "outside the brain", "rgb": [0, 0, 0], "path": []})
            continue
        s = st[sid]
        onto.append({"i": i, "id": sid, "acronym": s["acronym"], "name": s["name"], "rgb": s["rgb_triplet"],
                     "path": s["structure_id_path"]})
    (OUT / "ontology.json").write_text(json.dumps(onto), encoding="utf-8")
    print("atlas:", len(ids), "structures")


def pieces():
    (OUT / "owner").mkdir(exist_ok=True)
    big_px = BIG_MM2 * 1e6 / UM_PER_PX ** 2
    info = {}
    for f in sorted(HERE.glob("gt1_s[0-9][0-9][0-9]_pieces.png")):
        name = f.name.replace("_pieces.png", ".png")
        lab = np.asarray(Image.open(f))
        n = int(lab.max())
        areas = ndimage.sum(np.ones(lab.shape), lab, np.arange(1, n + 1)) if n else np.zeros(0)
        big = [k + 1 for k in range(n) if areas[k] >= big_px]
        if not big and n:
            big = [int(np.argmax(areas)) + 1]
        owner = np.ones(lab.shape, np.uint8)
        cents = []
        if big:
            m = np.isin(lab, big)
            _d, (ri, ci) = ndimage.distance_transform_edt(~m, return_indices=True)
            owner = lab[ri, ci].astype(np.uint8)
            for k in big:
                cy, cx = ndimage.center_of_mass(lab == k)
                cents.append({"k": k, "cy": round(float(cy), 2), "cx": round(float(cx), 2),
                              "area_mm2": round(float(areas[k - 1]) * UM_PER_PX ** 2 / 1e6, 2)})
        else:
            cents.append({"k": 1, "cy": lab.shape[0] / 2, "cx": lab.shape[1] / 2, "area_mm2": 0.0})
        # green = tissue (any piece, big or small; 4 Dec 2026): a split's cut never empties tissue in gt_tool.html
        tissue = np.where(lab > 0, 255, 0).astype(np.uint8)
        Image.fromarray(np.dstack([owner, tissue, np.zeros_like(owner)])).save(OUT / "owner" / name.replace(".png", "_owner.png"))
        info[name] = {"pieces": cents, "owner": f"owner/{name.replace('.png', '_owner.png')}",
                      "height": lab.shape[0], "width": lab.shape[1]}
    (OUT / "pieces.json").write_text(json.dumps(info, indent=1), encoding="utf-8")
    print("pieces:", len(info), "sections;", sum(len(v["pieces"]) > 1 for v in info.values()), "with pieces apart")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    atlas()
    pieces()
