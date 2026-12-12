"""Assign every field of the whole slide to one of its 12 brain sections (4 October 2026).

    python sections.py

The upright slide composite of Fig. 1b (figures/assets/wholeslide_final.npz, fin_new_02) is thresholded
(smoothed brightness above 45 of 255), its connected regions labelled and the 12 largest kept
as the sections, numbered left to right, top to bottom. Each field's footprint on the composite is the
grid cell of its stage row and column; which way rows and columns run on the composite is not assumed but
chosen as the orientation (of the eight) whose per-field tissue fraction best matches the measured one
(field_tissue_fraction.json). A field belongs to the section covering most of its footprint, if that
section covers at least 20% of it. Writes analysis/sections.json.
"""
import json
from pathlib import Path

import numpy as np
from scipy import ndimage

HERE = Path(__file__).resolve().parent
H2H = Path(r"E:\Ryoma\FathomScan-data\from_C_ZaberScope\headtohead_2026-10-03")
slide = np.load(HERE.parent / "figures" / "assets" / "wholeslide_final.npz")["slide"].astype(np.float32)
g = slide.mean(axis=2)
# a fixed level on the display composite (0-255): at 45 the slide falls into exactly 12 large regions of
# ~3% of the image each (the next is 0.6%), where lower levels join sections through dim tissue and debris
mask = ndimage.binary_fill_holes(ndimage.gaussian_filter(g, 3) > 45)
lab, n = ndimage.label(mask)
sizes = ndimage.sum(mask, lab, range(1, n + 1))
keep = np.argsort(sizes)[::-1][:12] + 1
cents = ndimage.center_of_mass(mask, lab, keep)
H, W = g.shape
# number the sections left to right within rows of sections (top to bottom)
rows_ = np.floor(np.array([c[0] for c in cents]) / (H / 3)).astype(int)
order = sorted(range(12), key=lambda i: (rows_[i], cents[i][1]))
sec = np.zeros_like(lab)
for new, i in enumerate(order, 1):
    sec[lab == keep[i]] = new

tissue = {tuple(int(q) for q in k.split(",")): v
          for k, v in json.loads((H2H / "field_tissue_fraction.json").read_text()).items()}
nr = max(k[0] for k in tissue) + 1
nc = max(k[1] for k in tissue) + 1


def footprints(orient):
    """{(row, col): (y0, y1, x0, x1)} on the composite for one of eight orientations."""
    swap, fr, fc = orient
    out = {}
    for (r, c) in tissue:
        rr = nr - 1 - r if fr else r
        cc = nc - 1 - c if fc else c
        if swap:                                    # stage rows run left to right
            x0, x1 = rr * W / nr, (rr + 1) * W / nr
            y0, y1 = cc * H / nc, (cc + 1) * H / nc
        else:
            y0, y1 = rr * H / nr, (rr + 1) * H / nr
            x0, x1 = cc * W / nc, (cc + 1) * W / nc
        out[(r, c)] = (int(y0), int(y1), int(x0), int(x1))
    return out


best = None
for swap in (True, False):
    for fr in (False, True):
        for fc in (False, True):
            fp = footprints((swap, fr, fc))
            frac = np.array([mask[y0:y1, x0:x1].mean() for (y0, y1, x0, x1) in fp.values()])
            meas = np.array([tissue[k] for k in fp])
            r = float(np.corrcoef(frac, meas)[0, 1])
            if best is None or r > best[0]:
                best = (r, (swap, fr, fc), fp)
r, orient, fp = best
assign = {}
for k, (y0, y1, x0, x1) in fp.items():
    cell = sec[y0:y1, x0:x1]
    counts = np.bincount(cell.ravel(), minlength=13)[1:]
    if counts.max() >= 0.2 * cell.size:
        assign[f"{k[0]},{k[1]}"] = int(np.argmax(counts)) + 1
per = {s: sum(1 for v in assign.values() if v == s) for s in range(1, 13)}
print(f"orientation {orient} (r = {r:.3f} against the measured tissue fractions); fields per section {per}")
out = {"orientation": {"rows_left_to_right": orient[0], "flip_rows": orient[1], "flip_cols": orient[2],
                       "r_tissue": r},
       "fields": assign, "fields_per_section": per,
       "section_centres_frac": [[cents[i][0] / H, cents[i][1] / W] for i in order]}
(HERE / "sections.json").write_text(json.dumps(out, indent=1))
np.save(HERE / "data" / "section_labels.npy", sec.astype(np.uint8))
