"""Shared pieces of the manuscript data scripts (paper/*.py): DeepSlice's ground truth (315 sections, 7 series), its
reference (the mean of the two experts' anchorings), the tissue pixels a section is scored on and the error metric.

Definitions as in the manuscript Methods (and tools/gt_check.py, which produced every earlier GT number):
  per-section error = median over the section's tissue pixels (an Otsu mask of the brightfield image, every 4th pixel
  each way) of the Euclidean distance (um) between the CCFv3 points two placements give that pixel.
Coordinates: CCFv3 um, (AP, DV, ML) = BrainGlobe asr; QuickNII anchorings convert with secreg.geometry.qn_to_ccf.
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from secreg import geometry as G  # noqa: E402
from secreg import quicknii_io as Q  # noqa: E402
from tools.gt_check import OPERATORS, SERIES, load_grey, tissue_points  # noqa: E402,F401

# region groups by the reference's AP of the section centre (CCF um from the front of the atlas box), as in every
# earlier GT table (tools/compare_gt.py): bulb + frontal pole / forebrain / midbrain, hindbrain and cerebellum
# the DEPTH release the paper's DEPTH-alone columns and labels name (env DEPTH_TAG, e.g. 0_5_0; items 01-12: 0_3_0)
DEPTH_TAG = os.environ.get("DEPTH_TAG", "0_3_0")
DEPTH_LABEL = "DEPTH " + DEPTH_TAG.replace("_", ".")

REGION_CUTS_UM = (2500.0, 8000.0)
REGIONS = ("olfactory_frontal", "forebrain", "posterior")


def region_of(ap_um: float) -> str:
    return REGIONS[int(np.searchsorted(REGION_CUTS_UM, ap_um))]


def halves(gt: Path) -> dict:
    """PcP2 and Pitx3 hold two half-brains under one file prefix; DeepSlice's own result files list which image is
    in which half (grouping metadata, not alignments)."""
    import pandas as pd
    out = {}
    for f in (Path(gt) / "DeepSlice_Alignments" / "DeepSlice_Alignments" / "AI").glob("*-half_brain_*.csv"):
        series, half = f.stem.split("-")
        for fn in pd.read_csv(f)["Filenames"]:
            out[(series, Path(str(fn)).stem)] = half
    return out


def number_and_brain(series: str, stem: str, half: dict) -> tuple:
    """(section number, brain) as tools/eval_series_gt.py: Calb1 names start with the number; the others carry _sNNN."""
    if series == "Calb1":
        return int(stem[:4]), series
    m = re.search(r"_s(\d+)", stem)
    h = half.get((series, stem))
    return int(m.group(1)), series + ":" + stem[:m.start()] + (":" + h if h else "")


def gt_sections(gt) -> list:
    """Every GT section both experts aligned: dicts with series, image (stem), path, number, brain, the experts'
    anchorings, the reference (their mean) and every operator's anchoring that exists."""
    gt = Path(gt)
    ops = gt / "Human_Operator_Alignments" / "Operator_Alignments"
    half = halves(gt)
    out = []
    for series, (op_stem, _) in SERIES.items():
        al = {op: Q.read_csv(ops / op / f"{op_stem}.csv") for op in OPERATORS if (ops / op / f"{op_stem}.csv").exists()}
        for p in sorted(q for q in (gt / series).rglob("*") if q.suffix.lower() in (".png", ".jpg", ".jpeg")):
            if p.stem not in al["Expert_1"] or p.stem not in al["Expert_2"]:
                continue
            num, brain = number_and_brain(series, p.stem, half)
            out.append({"series": series, "image": p.stem, "path": p, "number": num, "brain": brain,
                        "e1": al["Expert_1"][p.stem], "e2": al["Expert_2"][p.stem],
                        "ref": (al["Expert_1"][p.stem] + al["Expert_2"][p.stem]) / 2,
                        "operators": {op: a[p.stem] for op, a in al.items() if p.stem in a}})
    return out


def anchoring_ccf(anchoring, w, h, xy) -> np.ndarray:
    """CCF um (N, 3) of image pixels xy (N, 2) under a QuickNII anchoring of a w x h image."""
    return G.qn_to_ccf(G.anchoring_points(np.asarray(anchoring, float), w, h, xy))


def section_error(pred_ccf: np.ndarray, ref_ccf: np.ndarray) -> float:
    """The per-section error: median distance (um) over the scored pixels (NaN predictions skipped)."""
    d = np.linalg.norm(pred_ccf - ref_ccf, axis=1)
    d = d[np.isfinite(d)]
    return float(np.median(d)) if len(d) else float("nan")


def anchoring_px_um(anchoring, w, h) -> float:
    """The atlas micrometres per image pixel an anchoring implies (geometric mean of its two axes): the pixel size
    a registration assumes, in atlas (CCF) micrometres."""
    a = np.asarray(anchoring, float)
    return float(G.QN_UM * np.sqrt(np.linalg.norm(a[3:6]) / w * np.linalg.norm(a[6:9]) / h))


def centre_ap(anchoring) -> float:
    a = np.asarray(anchoring, float)
    return float(G.qn_to_ccf(a[0:3] + a[3:6] / 2 + a[6:9] / 2)[0])


def face_up(anchoring) -> bool:
    """Whether an anchoring shows the section face up (seen from the front): screen right = the animal's left,
    screen down = ventral, so (right x down) points anterior (secreg.samples.mirrored_cells' convention)."""
    a = np.asarray(anchoring, float)
    n = np.cross(G.qn_to_ccf(a[3:6], vector=True), G.qn_to_ccf(a[6:9], vector=True))
    return bool(n[0] < 0)


def onto_plane(pts: np.ndarray, anchoring) -> np.ndarray:
    """Points (N, 3, CCF um) moved onto another anchoring's plane along that plane's normal."""
    a = np.asarray(anchoring, float)
    o = G.qn_to_ccf(a[0:3])
    u, v = G.qn_to_ccf(a[3:6], vector=True), G.qn_to_ccf(a[6:9], vector=True)
    n = np.cross(u, v)
    n /= np.linalg.norm(n)
    return pts - np.outer((pts - o) @ n, n)


def quicknii_json(slices: list, aligner: str) -> dict:
    """A QuickNII / VisuAlign series file: slices with filename, nr, width, height, anchoring."""
    return {"name": "", "target": "ABA_Mouse_CCFv3_2017_25um.cutlas", "aligner": aligner,
            "slices": [{k: s[k] for k in ("filename", "nr", "width", "height", "anchoring") if k in s} for s in slices]}
