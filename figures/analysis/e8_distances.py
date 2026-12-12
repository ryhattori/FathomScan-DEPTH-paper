"""E8: DEPTH against experts on 27 sections of one brain (Fig. 4e, g).

Each section was placed by hand by two of four experts (QuickNII plane, piece moves and split clips, no warp). For
each section: the atlas distance (median CCF distance over the section's pixels) between the two experts' placements,
and from DEPTH's plane-only placement to each expert's, DEPTH face-folded to that expert's facing. Pixels: tissue
minus ventricle glass where both experts give an atlas point.

Input: the experts' results files from gt_tool.html in experiments/E8_gt1/experts/ (not included); a section is scored
when exactly two experts placed it. Writes experiments/E8_gt1/e8_distances.json and prints the paired tests.
"""
import json
import sys
from collections import defaultdict

import numpy as np
from scipy import stats

sys.argv = sys.argv[:1]
import score_e8_gt1 as S  # noqa: E402

# Damaged: two or more pieces of at least 2 mm2, or torn within one piece (Methods).
DAMAGED = {4, 5, 7, 8, 11, 13, 37, 51, 53, 55, 57, 59}
OUT = S.E8 / "e8_distances.json"


def dist(P, Q, M):
    v = np.linalg.norm(P - Q, axis=-1)[M & np.isfinite(P[..., 0]) & np.isfinite(Q[..., 0])]
    return float(np.median(v)) if v.size else float("nan")


def folded(Pd, Pref, ref_anch, M, W, H):
    flip = S.facing(S.fit_anchoring(Pd, M & np.isfinite(Pd[..., 0]), W, H)) != S.facing(ref_anch)
    return dist(S.mirror(Pd) if flip else Pd, Pref, M), bool(flip)


def placements():
    """{section file: [(entry, labels, tool version), ...]} over every expert results file."""
    out = defaultdict(list)
    for p in sorted((S.E8 / "experts").glob("*.json")):
        res, secs = S.read(p)
        for f, (entry, lab) in secs.items():
            out[f].append((entry, lab, int(res.get("version", 1))))
    return {f: v for f, v in out.items() if len(v) == 2}


def regs():
    out = {}
    for k in range(1, 5):
        slide, secs, _an, _doc = S.A.load_registration(S.REPLAY / f"slot{k}" / "atlas_registration.json")
        out[k] = (slide, secs)
    return out


def main():
    crops = json.loads((S.E8 / "crops.json").read_text())
    rg = regs()
    rows = []
    for f, ((e1, l1, v1), (e2, _l2, v2)) in sorted(placements().items()):
        H, W = l1.shape
        P1 = S.maker_points(e1, W, H, v1, warp=False)
        P2 = S.maker_points(e2, W, H, v2, warp=False)
        t = S.tissue_mask(f, W, H)
        M = t & ~S.ventricles(f, t) & np.isfinite(P1[..., 0]) & np.isfinite(P2[..., 0])
        Pd, _ = S.depth_points(rg, crops[f], W, H, False)
        n = int(f[5:8])
        rows.append({"section": f[4:8], "damaged": n in DAMAGED, "pixels": int(M.sum()),
                     "expert_vs_expert": dist(P1, P2, M),
                     "depth_vs_experts": sorted([folded(Pd, P1, e1["anchoring"], M, W, H)[0],
                                                 folded(Pd, P2, e2["anchoring"], M, W, H)[0]])})
    OUT.write_text(json.dumps(rows, indent=1))
    for name, grp in (("intact", [r for r in rows if not r["damaged"]]), ("damaged", [r for r in rows if r["damaged"]])):
        dep = np.array([np.mean(r["depth_vs_experts"]) for r in grp])
        ee = np.array([r["expert_vs_expert"] for r in grp])
        print(f"{name}: n = {len(grp)}, median DEPTH to the experts {np.median(dep):.0f} um, expert to expert "
              f"{np.median(ee):.0f} um, DEPTH closer in {(dep < ee).sum()}/{len(grp)}, "
              f"Wilcoxon P = {stats.wilcoxon(dep, ee).pvalue:.2g}")


if __name__ == "__main__":
    main()
