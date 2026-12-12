"""E8: DEPTH vs experts, plane-only atlas distance (Fig. 4e, g).

a  intact sections, b  damaged sections: expert vs expert beside DEPTH vs experts, paired by section
c  intact example (the section nearest the intact median difference, tears excluded), d  damaged example (s059):
   coarse borders of expert 1 / expert 2 / DEPTH, then per-pixel disagreement maps (expert vs expert; DEPTH vs
   experts, the mean of its two distances), one colour scale.
Reads e8_distances.json; the examples read the experts' placements as e8_distances.py does (no warp).
"""
import json
import sys

import numpy as np
from PIL import Image
from scipy import ndimage

sys.argv = sys.argv[:1]
import score_e8_gt1 as S  # noqa: E402
sys.path.insert(0, str(S.HERE.parent))
import figlib as FL  # noqa: E402
import e8_distances as E  # noqa: E402

VERM, GREY, DARK, LIGHT = "#d55e00", "#8a8a8a", "#222222", "#cfcfcf"
TEARS = {37, 55, 57}
OUT = S.HERE.parent / "figures" / "e8_prelim" / "fig_e8_benchmark_draft"
VMAX = 1000.0                          # um, top of the disagreement colour scale
LEVEL = 3                              # ontology depth of the borders drawn

rows = json.loads(E.OUT.read_text())
for r in rows:
    r["file"], r["nr"] = f"gt1_{r['section']}.png", int(r["section"][1:])
    r["maker_vs_maker"], r["depth"] = r["expert_vs_expert"], float(np.mean(r["depth_vs_experts"]))
intact = [r for r in rows if not r["damaged"]]
damaged = [r for r in rows if r["damaged"]]
med = np.median([r["depth"] - r["maker_vs_maker"] for r in intact])
ex_intact = min((r for r in intact if r["nr"] not in TEARS), key=lambda r: abs(r["depth"] - r["maker_vs_maker"] - med))
EX_DAMAGED = int(__import__("os").environ.get("E8_DAMAGED_EX", 59))   # damaged example section
ex_damaged = next(r for r in rows if r["nr"] == EX_DAMAGED)
print("intact", len(intact), "damaged", len(damaged), "examples", ex_intact["file"], ex_damaged["file"])

# --- example data ---------------------------------------------------------------------------------------------------
vol = S.C.volume()
onto = json.loads((S.GTX / "gt_tool" / "ontology.json").read_text(encoding="utf-8"))
ids = np.array([o["id"] for o in onto], np.int64)
dl = {o["id"]: (o["path"][min(LEVEL, len(o["path"]) - 1)] if o["path"] else o["id"]) for o in onto}
lutl = np.vectorize(lambda v: dl.get(int(v), 0))
placed = E.placements()
crops = json.loads((S.E8 / "crops.json").read_text())
regs = {}
for k in range(1, 5):
    slide, secs, _an, _doc = S.A.load_registration(S.REPLAY / f"slot{k}" / "atlas_registration.json")
    regs[k] = (slide, secs)


def example(r):
    f = r["file"]
    (eo, lo, vo), (ep, _lp, vp) = placed[f]
    H, W = lo.shape
    Po = S.maker_points(eo, W, H, vo, warp=False)
    Pp = S.maker_points(ep, W, H, vp, warp=False)
    t = S.tissue_mask(f, W, H)
    M = t & ~S.ventricles(f, t) & np.isfinite(Po[..., 0]) & np.isfinite(Pp[..., 0])
    Pd, _ = S.depth_points(regs, crops[f], W, H, False)
    P = json.loads((S.GTX / "gt_tool" / "pieces.json").read_text(encoding="utf-8"))[f]
    own_lab = np.asarray(Image.open(S.GTX / f.replace(".png", "_pieces.png")))
    mine = np.isin(own_lab, [p["k"] for p in P["pieces"] if p["area_mm2"] >= 2.0])   # own pieces (>= 2 mm2, the damage rule)
    M &= mine
    t = t & mine
    ok = M & np.isfinite(Pd[..., 0])
    flip = S.facing(S.fit_anchoring(Pd, ok, W, H)) != S.facing(eo["anchoring"])
    Pdf = S.mirror(Pd) if flip else Pd
    ee = np.linalg.norm(Po - Pp, axis=-1)
    de = (np.linalg.norm(Pdf - Po, axis=-1) + np.linalg.norm(Pdf - Pp, axis=-1)) / 2
    img = np.asarray(Image.open(S.GTX / f).convert("L")).astype(float)
    g = np.clip((img - np.percentile(img, 1)) / (np.percentile(img, 99.7) - np.percentile(img, 1)), 0, 1)
    rgb = np.stack([g * 0.8] * 3, -1)
    # 8 Dec (Ryoma, option 3): the borders image shows the final outlines - each expert's plane with their hand warp,
    # DEPTH with its outline fit - while the two maps stay plane-only (the metric)
    Pow = S.maker_points(eo, W, H, vo, warp=True)
    Ppw = S.maker_points(ep, W, H, vp, warp=True)
    Pdw, _ = S.depth_points(regs, crops[f], W, H, True)
    Pdw = S.mirror(Pdw) if flip else Pdw
    okd = t & np.isfinite(Pdw[..., 0]) & np.isfinite(Pdf[..., 0])
    print(f, 'outline fit moved DEPTH by median', round(float(np.median(np.linalg.norm(Pdw - Pdf, axis=-1)[okd])), 1), 'um')
    for P, col in ((Pow, (0.80, 0.47, 0.65)), (Ppw, (0.94, 0.89, 0.26)), (Pdw, (0.84, 0.37, 0.0))):
        L = np.zeros((H, W), np.int64)
        okp = np.isfinite(P[..., 0]) & t
        L[okp] = lutl(ids[S.label_at(vol, P[okp])])
        # 8 Dec: borders only well inside the placed tissue - at the tissue edge every layer would change against the
        # empty outside and the last colour drawn (DEPTH) painted the tissue outline, looking like a snapped outline
        inner = ndimage.binary_erosion(okp, np.ones((5, 5), bool))
        b = (ndimage.grey_dilation(L, 3) != ndimage.grey_erosion(L, 3)) & inner
        rgb[b] = col

    def heat(dmap, mask):
        c = FL.colormap(np.clip(np.nan_to_num(dmap), 0, VMAX), 0, VMAX).astype(float)
        if c.max() <= 1.0:
            c = c * 255
        out = np.zeros((H, W, 3))
        out[mask] = c[mask]
        out[~mask] = 255 * np.stack([g * 0.18] * 3, -1)[~mask]
        return out.astype(np.uint8)

    rr, cc = np.nonzero(mine)
    pad = 8
    sl = (slice(max(rr.min() - pad, 0), rr.max() + pad), slice(max(cc.min() - pad, 0), cc.max() + pad))
    return (rgb * 255).astype(np.uint8)[sl], heat(ee, M)[sl], heat(de, ok)[sl]


EX = [("Intact example", example(ex_intact)), ("Damaged example", example(ex_damaged))]


def paired(f, x0, y0, w, h, title, g, ylab):
    mm = np.array([r["maker_vs_maker"] for r in g])
    dm = np.array([r["depth"] for r in g])
    ax = f.axes(x0, y0, w, h, (-0.6, 1.6), (0, 900), xticks=(0, 1), yticks=(0, 300, 600, 900),
                xticklabels=["Experts", "DEPTH"], ylabel=ylab, size=6)
    f.text(x0 + w / 2, y0 - 3, title, 6.5, DARK, bold=True, align="center")
    for a_, b_ in zip(mm, dm):
        ax.plot([0, 1], [a_, b_], color=LIGHT, width=0.3)
    ax.scatter(np.zeros(len(mm)), mm, color=GREY, r=0.65, alpha=1, stroke="#ffffff")
    ax.scatter(np.ones(len(dm)), dm, color=VERM, r=0.65, alpha=1, stroke="#ffffff")
    for x, v, c in ((0, mm, GREY), (1, dm, VERM)):
        ax.plot([x - 0.25, x + 0.25], [np.median(v)] * 2, color=c, width=0.8)


def draw(f):
    paired(f, 22, 9, 50, 42, f"Intact sections (n = {len(intact)})", intact, "Atlas distance (µm)")
    f.label(1, 1.5, "a")
    paired(f, 112, 9, 50, 42, f"Damaged sections (n = {len(damaged)})", damaged, "Atlas distance (µm)")
    f.label(92, 1.5, "b")
    y = 70
    for i, (title, (bord, ee, de)) in enumerate(EX):
        H_, W_ = bord.shape[:2]
        w = 50
        h = w * H_ / W_
        f.label(1, y - 6, "cd"[i])
        f.text(6, y - 2, title, 6.5, DARK, bold=True)
        for j, (im, cap) in enumerate(((bord, "Borders"), (ee, "Expert vs expert"), (de, "DEPTH vs experts"))):
            x = 6 + j * (w + 4)
            f.image(x, y, w, h, im)
            f.text(x + w / 2, y + h + 3.2, cap, 5.8, DARK, align="center")
        y += h + 12
    # legend for borders and the colour bar
    ly = y + 1
    f.text(6, ly, "Borders:", 5.8, DARK)
    for k, (txt, c) in enumerate((("Expert 1 (pink)", "#cc79a7"), ("Expert 2 (yellow)", "#a89400"), ("DEPTH", VERM))):
        f.text(17 + k * 22, ly, txt, 5.8, c, bold=True)
    cb = FL.colormap(np.linspace(0, VMAX, 256)[None, :].repeat(6, 0), 0, VMAX)
    cb = (cb * 255 if cb.max() <= 1 else cb).astype(np.uint8)
    f.image(118, ly - 2.2, 50, 2.6, cb)
    for v in (0, 500, 1000):
        f.text(118 + 50 * v / VMAX, ly + 3.6, f"{v}", 5.5, DARK, align="center")
    f.text(116, ly, "Disagreement (µm)", 5.8, DARK, align="right")
    return y


if __name__ == "__main__":
    H_TOTAL = 70 + sum(50 * e[1][0].shape[0] / e[1][0].shape[1] + 12 for e in EX) + 10
    FL.render(draw, 180, H_TOTAL, OUT)
