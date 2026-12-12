"""Panels from the 29 Oct 2026 whole-brain scan (scan_20261029_124218, 4 slides, 64 sections), registered by
FathomScan d0ba4c8 + DEPTH 0.5.0 as the app does after a scan (round14 replay with REPLAY_CAPTURE, 5 Nov 2026):
Fig. 5e (series line), 5f (outline fit), 5g (torn piece), ED Fig. 14b (touching pieces cut apart), 14c (halves +
sections estimated missing). Writes figures/v9/assets/oct29/: PNGs (inverted 385 nm, atlas outlines drawn) and
numbers.json. Stand-in until other scans replace it (user, 5 Nov).

    python make_oct29_panels.py <replay folder> <capture.pkl>
Examples by fixed rules favouring clear, well-fitted ones (user, 6 Nov): 5f the largest Dice gain of the outline fit
among sections without a torn piece that end at Dice >= 0.98; 5g the best-fitted torn section among those where fitting the
piece by itself raises Dice by 0.02 or more; 14b the best-fitted section whose touching pieces were cut apart, among those placed as they lie (not mirrored, pieces
turned < 5 deg, so the slide's view and the placed one match); 14c the
one pair of halves. Named by their AP, not by slide and number."""
import json
import pickle
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, "C:/Users/USER/FathomScan")
from PySide6.QtGui import QGuiApplication  # noqa: E402

app = QGuiApplication([])
from fathomscan import atlas as A  # noqa: E402

R, CAP = Path(sys.argv[1]), Path(sys.argv[2])
OUT = Path(__file__).resolve().parent / "figures" / "v9" / "assets" / "oct29"
OUT.mkdir(parents=True, exist_ok=True)
CH = "385"
cap = pickle.load(open(CAP, "rb"))
slots = ["slot1", "slot2", "slot3", "slot4"]
entries, doc0 = [], None
for s in slots:
    sl, ss, name, doc = A.load_registration(R / s / "atlas_registration.json")
    doc0 = doc0 or (name, doc)
    entries.append(A.SlideEntry(R / s, sl, ss))
items = A.series_items(entries)
atlas = A.Atlas.load(doc0[0])
by_n = {it.number: it for it in items}
nums = {}

# ---- Fig. 5e: the series line ---------------------------------------------------------------------------------
sl_ = sorted(cap["place"][0]["slices"], key=lambda x: x["nr"])
faces = {f["n"]: f for f in cap["faces"]}
series = [{"n": x["nr"], "slide": by_n[x["nr"]].slide_index, "own": cap["readings"][x["nr"]]["plane"]["ap_c"], "line": x["plane"]["ap_c"],
           "off": bool(x.get("series_outlier")), "face_down": bool(faces.get(x["nr"], {}).get("flip"))} for x in sl_]
steps = np.diff([x["line"] for x in series])
med = float(np.median(steps))
gaps = [{"after": series[i]["n"], "step_um": float(steps[i])} for i in range(len(steps)) if steps[i] > 1.5 * med]
nums["series"] = {"sections": len(series), "slides": 4, "step_um_median": med, "flagged": [x["n"] for x in series if x["off"]],
                  "face_down": [x["n"] for x in series if x["face_down"]], "gaps": gaps,
                  "ap_range_mm": [min(x["line"] for x in series) / 1000, max(x["line"] for x in series) / 1000]}
json.dump(series, open(OUT / "series.json", "w"), indent=0)

# ---- drawing --------------------------------------------------------------------------------------------------
from PIL import Image  # noqa: E402

RED, BLUE, GREY, VERM = (213, 94, 0), (0, 114, 178), (150, 150, 150), (230, 159, 0)


def grey(img):
    lo, hi = np.percentile(img, [1, 99.7])
    v = np.clip((img - lo) / max(hi - lo, 1e-6), 0, 1)
    g = (255 * (1 - 0.85 * v)).astype(np.uint8)             # inverted: tissue dark on white
    return np.stack([g, g, g], -1)


def dashed_edge(brain, thick, on=7.0, off=5.0):
    """The brain's outline as dashes (on/off px along the contour), `thick` px wide: the orange of a fit before the
    outline fit is told from the vermilion of the final one by line style as well as hue (user, 4 Dec 2026)."""
    from PIL import ImageDraw
    from skimage import measure
    canvas = Image.new("L", (brain.shape[1], brain.shape[0]), 0)
    d = ImageDraw.Draw(canvas)
    for c in measure.find_contours(np.pad(brain, 1).astype(float), 0.5):
        c = c - 1.0
        seg = np.hypot(*np.diff(c, axis=0).T)
        s = np.concatenate([[0.0], np.cumsum(seg)])
        lit = (s % (on + off)) < on
        for k in range(len(c) - 1):
            if lit[k] and lit[k + 1]:
                d.line([(c[k, 1], c[k, 0]), (c[k + 1, 1], c[k + 1, 0])], fill=255, width=2 * thick - 1)
    return np.asarray(canvas) > 0


def outline(rgb, labels, col, regions=True, thick=1, dashed=False):
    lab = labels[:rgb.shape[0], :rgb.shape[1]]
    out = rgb.copy()
    if regions:
        b = A.boundaries(lab) & (lab > 0)
        out[b] = (0.55 * out[b] + 0.45 * np.array(GREY)).astype(np.uint8)
    brain = lab > 0
    if dashed:
        out[dashed_edge(brain, thick)] = col
        return out
    edge = A.boundaries(brain.astype(np.int32))
    from scipy import ndimage
    if thick > 1:
        edge = ndimage.binary_dilation(edge, iterations=thick - 1)
    out[edge] = col
    return out


def labels_for(it, pl, upx):
    keep = it.section.placement
    it.section.placement = pl
    try:
        lab, _h, _u = A.section_labels(it.slide, it.section, atlas, upx, margin_um=0.0)
    finally:
        it.section.placement = keep
    return lab


def dice(lab, tissue):
    h, w = min(lab.shape[0], tissue.shape[0]), min(lab.shape[1], tissue.shape[1])
    a, b = lab[:h, :w] > 0, tissue[:h, :w]
    return float(2 * (a & b).sum() / max(1, a.sum() + b.sum()))


def save(rgb, name, scale=2):
    im = Image.fromarray(rgb)
    if scale != 1:
        im = im.resize((im.width * scale, im.height * scale), Image.NEAREST)
    im.save(OUT / name)


# ---- Fig. 5f: the outline fit ---------------------------------------------------------------------------------
snaps = {s["n"]: s for s in cap["snaps"] if s.get("snapped") and s.get("dice_before") is not None}
untorn = {it.number for it in items if it.section.placement is not None and not it.section.placement.pieces}
pick_f = max((snaps[n]["dice_after"] - snaps[n]["dice_before"], -n) for n in snaps
             if n in untorn and snaps[n]["dice_after"] >= 0.98)[1] * -1
if os.environ.get("PICK_F"):      # an example image chosen by eye (legends say only "example images", 4 Dec)
    pick_f = int(os.environ["PICK_F"])
it = by_n[pick_f]
img, upx = A.snap_image(it.slide, it.section, CH)
after = it.section.placement
before = A._unsnapped(after)
lb, la = labels_for(it, before, upx), labels_for(it, after, upx)
g = grey(img)
save(outline(g, lb, (0, 0, 0), thick=2, dashed=True), "f5f_before.png")   # before the outline fit black, as the approved figure (was recoloured from orange by hand)
save(outline(g, la, RED, thick=2), "f5f_after.png")
nums["outline_fit"] = {"example": pick_f, "ap_mm": it.section.placement.ap_um / 1000.0,
                       "dice_before": snaps[pick_f]["dice_before"], "dice_after": snaps[pick_f]["dice_after"],
                       "snapped": len(snaps), "of": len(cap["snaps"]),
                       "median_before": float(np.median([s["dice_before"] for s in snaps.values()])),
                       "median_after": float(np.median([s["dice_after"] for s in snaps.values()])),
                       "pairs": [[n, snaps[n]["dice_before"], snaps[n]["dice_after"]] for n in sorted(snaps)]}

# ---- Fig. 5g: a torn piece fitted with its own part of the atlas --------------------------------------------
def torn_fits(it):
    img, upx = A.snap_image(it.slide, it.section, CH)
    pl = it.section.placement
    plain = A.Placement.from_dict(pl.to_dict())
    plain.pieces = []
    tissue = A.tissue_mask(img, upx)
    lp, lc = labels_for(it, plain, upx), labels_for(it, pl, upx)
    return img, upx, lp, lc, dice(lp, tissue), dice(lc, tissue)


torn = {it.number: torn_fits(it) for it in items if it.section.placement is not None and it.section.placement.pieces}
pick_g = -max((v[5], -n) for n, v in torn.items() if v[5] - v[4] >= 0.02)[1]   # best fit where the piece shows
if os.environ.get("PICK_G"):
    pick_g = int(os.environ["PICK_G"])
it = by_n[pick_g]
img, upx, lp, lc, d_plain, d_piece = torn[pick_g]
g = grey(img)
both = outline(outline(g, lp, (0, 0, 0), regions=False, thick=2, dashed=True), lc, RED, regions=True, thick=2)   # one-piece fit black, as approved
save(both, "f5g_both.png")
dif = (lp[:g.shape[0], :g.shape[1]] > 0) != (lc[:g.shape[0], :g.shape[1]] > 0)
ys, xs = np.nonzero(dif)
pad = 25
zr0, zr1 = max(0, ys.min() - pad), min(g.shape[0], ys.max() + pad)
zc0, zc1 = max(0, xs.min() - pad), min(g.shape[1], xs.max() + pad)
save(both[zr0:zr1, zc0:zc1], "f5g_zoom.png", scale=3)
zoom_box = [int(zr0), int(zc0), int(zr1), int(zc1)]
nums["torn_piece"] = {"example": pick_g, "ap_mm": it.section.placement.ap_um / 1000.0,
                      "torn_sections": len(torn), "dice_plain": d_plain, "dice_with_piece": d_piece,
                      "zoom_box": zoom_box, "image_px": list(g.shape[:2])}

# ---- ED Fig. 14b: touching pieces cut apart; 14c: halves --------------------------------------------------------
def tinted_pieces(it):
    """The section as placed, each of its pieces tinted, the atlas outline of each drawn."""
    img, upx = A.snap_image(it.slide, it.section, CH)
    lab = labels_for(it, it.section.placement, upx)
    rgb = outline(grey(img), lab, RED, thick=2)
    return rgb, upx


def _square(it):                                              # as on the slide: not mirrored, pieces turned < 5 deg
    sec_ = A.real_section(it.section)
    return not it.section.placement.mirrored and all(min(p.turn_deg % 360, 360 - p.turn_deg % 360) < 5 and not p.mirror
                                                      for p in sec_.pieces)


if os.environ.get("SKIP_ED14"):   # ED 14b,c (draft 12: ED 7) images and numbers kept as they were
    _old = json.load(open(OUT / "numbers.json"))
    nums["cut_apart"], nums["halves"] = _old.get("cut_apart"), _old.get("halves")
else:
    cut = [(snaps[it.number]["dice_after"], -it.number) for it in items
           if "cut apart" in A.real_section(it.section).note and it.number in snaps and _square(it)]
    pick_b = -max(cut)[1]
    it = by_n[pick_b]
    sec = A.real_section(it.section)
    from scipy import ndimage
    # the piece that was cut: a straight cut line before 8 Dec 2026, its own cells (Piece.own) since
    p0 = next(q for q in sec.pieces if (getattr(q, "cut", None) or getattr(q, "own", None)))
    r0, c0, r1, c1 = p0.box if hasattr(p0, "box") else p0["box"]
    raw, rupx = A.section_image(entries[it.slide_index - 1].slide, A.Section(0, (r0, c0, r1, c1), 0.0), CH, A.SNAP_UM,
                                margin_um=0.0, average=True)
    cutv = getattr(p0, "cut", None)
    g = grey(raw)
    H, W = g.shape[:2]
    yy, xx = np.mgrid[0:H, 0:W]
    su = entries[it.slide_index - 1].slide.um_per_px
    ry, rx = r0 + (yy + 0.5) * rupx / su, c0 + (xx + 0.5) * rupx / su
    if getattr(p0, "own", None) is not None:                  # its own cells, on the PIECE_UM grid of its box
        st_ = max(1, int(round(A.PIECE_UM / su)))
        p1 = next(q for q in sec.pieces if q is not p0 and tuple(q.box) == tuple(p0.box) and q.own is not None)
        o0, o1 = A.own_mask(p0.own), A.own_mask(p1.own, (p0.own[0], p0.own[1]))
        gi = np.clip(((ry - r0) // st_).astype(int), 0, o0.shape[0] - 1)
        gj = np.clip(((rx - c0) // st_).astype(int), 0, o0.shape[1] - 1)
        side, other = o0[gi, gj], o1[gi, gj]
    else:
        side = (ry - cutv[0]) * cutv[2] + (rx - cutv[1]) * cutv[3] > 0
    tis = A.tissue_mask(raw, rupx)
    tint = g.astype(float)
    for m, col in ((side & tis, (60, 60, 60)), (~side & tis, (170, 170, 170))):   # colour rule 4 Dec: the two sides in greys
        tint[m] = 0.55 * tint[m] + 0.45 * np.array(col)
    if getattr(p0, "own", None) is not None:                  # where the two pieces' cells meet
        line = (side & ndimage.binary_dilation(other)) | (other & ndimage.binary_dilation(side))
        line &= ndimage.binary_dilation(tis, iterations=2)
    else:
        line = np.abs((ry - cutv[0]) * cutv[2] + (rx - cutv[1]) * cutv[3]) < 0.8 * rupx / su
    tint[line] = (40, 40, 40)
    save(tint.astype(np.uint8), "ed14b_cut.png")
    placed, _u = tinted_pieces(it)
    save(placed, "ed14b_placed.png")
    nums["cut_apart"] = {"example": pick_b, "ap_mm": it.section.placement.ap_um / 1000.0, "area_mm2": sec.area_mm2,
                         "dice_after": snaps[pick_b]["dice_after"], "sections_as_lying": len(cut),
                         "sections_cut": sum("cut apart" in A.real_section(i.section).note for i in items)}

    halves = [it.number for it in items if "halves matched" in A.real_section(it.section).note]
    it = by_n[halves[0]]
    placed, _u = tinted_pieces(it)
    save(placed, "ed14c_halves.png")
    nums["halves"] = {"example": halves[0], "ap_mm": it.section.placement.ap_um / 1000.0,
                      "note": A.real_section(it.section).note, "pairs": len(halves)}
json.dump(nums, open(OUT / "numbers.json", "w"), indent=1)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "pairs"} for k, v in nums.items()}, indent=1))
