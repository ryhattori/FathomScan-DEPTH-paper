"""Fig. 1c schematics (6 Dec 2026): the atlas's own brain, rendered from its annotation
volume (Kim unified atlas in Allen CCFv3 space, bulb-front, 25 um), oblique, anterior to the left, soft grey with a
thin dark edge - cut by one flat plane (DeepSlice row, blue) or by a plane for each half at its own position and
tilt (DEPTH row, vermilion). The cut face is the atlas's section at that plane with its main area lines: straight as
the atlas has them (one plane), bent (a plane per piece). The planes are schematic (tilts exaggerated), not fitted.

    python analysis/v12_fig1c_brain.py [out folder]  -> brain_deepslice.png, brain_depth.png (white ground, 1200 dpi
                                                         at the size fig1c_two draws them), brain.json
"""
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage

sys.path.insert(0, "C:/Users/USER/FathomScan")
from PySide6.QtGui import QGuiApplication  # noqa: E402

app = QGuiApplication([])
from fathomscan import atlas as A  # noqa: E402

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "figures/v12/src/fig1c2"
OUT.mkdir(parents=True, exist_ok=True)
VERM, BLUE = np.array((213, 94, 0.0)), np.array((0, 114, 178.0))
VOX = 0.05                                   # mm, the volume the brain is rendered from (every second voxel)
PX = 0.0125                                  # mm per pixel of the rendering (about 2000 dpi at 1:1 mm; drawn smaller)
DEPTH_LINES = 5                              # ontology depth of the lines on the cut faces

atlas = A.Atlas.load("kim_ccfbulb_mouse_25um")
ann = np.asarray(atlas.annotation[::2, ::2, ::2])
ids = np.unique(ann)
to = np.array([atlas.at_depth(int(i), DEPTH_LINES) or int(i) if i else 0 for i in ids])
coarse = to[np.searchsorted(ids, ann)].astype(np.int32)
solid = ndimage.gaussian_filter((ann > 0).astype(np.float32), 1.2)
grad = [ndimage.gaussian_filter((ann > 0).astype(np.float32), 1.6, order=o) for o in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
shape_mm = np.array(ann.shape) * VOX
C = np.array([shape_mm[0] / 2, shape_mm[1] / 2, shape_mm[2] / 2])            # (AP, DV, ML) mm
MLC = C[2]

# the view: from the front, the left and above; anterior to the left, dorsal up
d = np.array([0.60, 0.30, 0.74])
d /= np.linalg.norm(d)
u = np.cross(np.array([0.0, 1.0, 0.0]), d)
u /= np.linalg.norm(u)
if u[0] < 0:
    u = -u
v = np.cross(d, u)
if v[1] < 0:
    v = -v
corners = np.array([[a, b, c] for a in (0, shape_mm[0]) for b in (0, shape_mm[1]) for c in (0, shape_mm[2])]) - C
R = float(np.abs(corners @ d).max())


def sample(vol, pts, order=1):
    return ndimage.map_coordinates(vol, (pts / VOX - 0.5).reshape(-1, 3).T, order=order, mode="constant",
                                   cval=0).reshape(pts.shape[:-1])


def bend(pts):
    """The deformation of the DEPTH row: the brain (and so the atlas on its cut faces) bent smoothly, as a section's
    tissue is - where in the atlas each point of the picture's space reads."""
    q = np.array(pts, np.float64)
    ap, dv, ml = pts[..., 0], pts[..., 1], pts[..., 2] - MLC
    # large and slow, so that the grey shape itself is seen to be deformed (6 Dec, Ryoma: with 0.3-0.5 mm ripples
    # only the lines on the cut face looked bent, and too much): the two hemispheres sheared along AP, the brain
    # rolled and squeezed to one side - no ripple shorter than the brain
    # Tissue shrinks (Ryoma, 6 Dec: the deformation is toward shrinking, not growing): the specimen is smaller than
    # the atlas, unevenly - more across than along, and more on one side - so a picture point reads the atlas
    # further from the centre. Then the shear and the roll.
    k_ap = 0.90
    k_dv = 0.80 - 0.04 * np.tanh(ml / 2.0)
    k_ml = 0.78 + 0.05 * np.tanh(ml / 2.0)
    q[..., 0] = C[0] + (pts[..., 0] - C[0]) / k_ap
    q[..., 1] = C[1] + (pts[..., 1] - C[1]) / k_dv
    q[..., 2] = C[2] + (pts[..., 2] - C[2]) / k_ml
    q[..., 0] += 1.70 * np.tanh(ml / 1.6)                            # one hemisphere forward, the other back
    q[..., 1] += 0.26 * ml                                           # rolled
    # waves, unlike in the two hemispheres (6 Dec, Ryoma): the near one buckled more, and elsewhere
    near = 1.0 / (1.0 + np.exp(ml / 0.9))                            # 1 in the near hemisphere, 0 in the far
    q[..., 1] += near * 0.55 * np.sin(ap * 0.95 + 0.4) + (1 - near) * 0.28 * np.sin(ap * 0.6 + 2.1)
    q[..., 2] += near * 0.45 * np.sin(dv * 1.05 + ap * 0.55) - (1 - near) * 0.25 * np.sin(dv * 0.8 - ap * 0.4)
    q[..., 0] += near * 0.40 * np.sin(dv * 0.9 + 1.0) - (1 - near) * 0.20 * np.sin(ml * 0.7)
    # the far hemisphere's dorsal surface pressed in, from its shoulder to its top (Ryoma's sketch, 6 Dec)
    dent = np.exp(-((ml - 2.1) / 1.5) ** 2) * np.exp(-((ap - 6.0) / 2.6) ** 2) / (1.0 + np.exp((dv - C[1]) / 0.7))
    q[..., 1] -= 1.15 * dent
    q[..., 2] += 0.70 * np.sin((dv - 3.8) / 3.2) + 0.11 * ml * (ap - C[0]) / 3.0
    return q


# An implant's track (a GRIN lens, an optic fibre): a round hole from the dorsal surface down, a little off
# vertical, in the near hemisphere just in front of the cut - in the specimen (the picture's space), both rows.
TRACK = {"top": np.array([6.47, 0.0, MLC - 2.0]), "axis": np.array([0.10, 1.0, 0.12]), "radius": 0.55, "deep": 4.3}
TRACK["axis"] = TRACK["axis"] / np.linalg.norm(TRACK["axis"])


def in_track(pts, grow=0.0):
    rel = pts - TRACK["top"]
    along = rel @ TRACK["axis"]
    off = np.linalg.norm(rel - along[..., None] * TRACK["axis"], axis=-1)
    return (off < TRACK["radius"] + grow) & (along < TRACK["deep"] + grow)


def render(planes, colour, bent):
    """planes: (ap0 mm, tilt AP per ML mm, ml0, ml1) each. The grey brain is the specimen, deformed (bend) in
    both rows; bent: the atlas on the cut faces is bent with it (a plane per piece), else it is the atlas's own
    flat section, which does not follow the brain (one plane)."""
    look = bend
    face_look = bend if bent else (lambda q: q)
    # the picture's frame: the brain's silhouette, with room for the planes
    pts = (np.argwhere(solid[::3, ::3, ::3] > 0.5) * 3 + 0.5) * VOX - C
    x0, x1 = (pts @ u).min() - 2.6, (pts @ u).max() + 2.6
    y0, y1 = (pts @ v).min() - 2.4, (pts @ v).max() + 2.4
    W, H = int((x1 - x0) / PX), int((y1 - y0) / PX)
    xx, yy = np.meshgrid(x0 + (np.arange(W) + 0.5) * PX, y0 + (np.arange(H) + 0.5) * PX)
    P0 = C + xx[..., None] * u + yy[..., None] * v                # points of the picture plane through the centre
    # the brain's surface: the first solid point along each ray
    ts = np.full((H, W), np.nan, np.float32)
    step = 0.04
    for t in np.arange(-R, R, step):
        todo = np.isnan(ts)
        if not todo.any():
            break
        here = P0[todo] + t * d
        hit = (sample(solid, look(here)) > 0.5) & ~in_track(here)
        idx = np.nonzero(todo)
        ts[idx[0][hit], idx[1][hit]] = t
    hitm = ~np.isnan(ts)
    S = P0 + np.nan_to_num(ts)[..., None] * d
    n = -np.stack([sample(g, look(S)) for g in grad], -1)
    n /= np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-6)
    light = -d * 0.75 - v * 0.55 - u * 0.35
    light /= np.linalg.norm(light)
    lam = np.clip(n @ light, 0, 1)
    shade = 0.62 + 0.36 * lam                                     # soft grey
    img = np.full((H, W, 3), 255.0)
    hole = hitm & in_track(S, 0.07)                               # the track's wall and floor: in shadow
    shade = np.where(hole, 0.30 + 0.25 * shade, shade)
    img[hitm] = (255 * shade[hitm])[:, None] * np.array([1.0, 1.0, 1.0])
    # edges: the silhouette, and where the surface steps back (bulbs, cerebellum, the midline)
    tsf = np.where(hitm, ts, R)
    jump = np.maximum(np.abs(np.diff(tsf, axis=0, prepend=tsf[:1])), np.abs(np.diff(tsf, axis=1, prepend=tsf[:, :1])))
    edge = ndimage.binary_dilation((jump > 0.35) & ndimage.binary_dilation(hitm), iterations=2)
    sil = ndimage.binary_dilation(hitm, iterations=2) & ~ndimage.binary_erosion(hitm, iterations=2)
    img[edge] = 0.45 * img[edge] + 0.55 * 110
    img[sil] = 95
    # the planes, back to front
    order = sorted(planes, key=lambda p: -(np.array([p[0], C[1], (p[2] + p[3]) / 2]) - C) @ d)
    dv0, dv1 = 0.0, shape_mm[1]
    for ap0, tilt, m0, m1 in order:
        nrm = np.array([1.0, 0.0, -tilt])                         # AP - ap0 - tilt (ML - MLC) = 0
        tp = -((P0 - np.array([ap0, 0, MLC])) @ nrm) / (d @ nrm)
        Q = P0 + tp[..., None] * d
        on = (Q[..., 2] >= m0) & (Q[..., 2] <= m1) & (Q[..., 1] >= dv0 - 0.5) & (Q[..., 1] <= dv1 + 0.3)
        Qf = face_look(Q)                                         # the atlas on the cut face
        face = on & (sample(solid, Qf) > 0.5)
        if bent:                                                  # DEPTH's atlas leaves the track out
            face &= ~in_track(Q, 0.05)
        lab = sample(coarse, Qf, order=0)
        lines = face & ndimage.binary_dilation(A.boundaries(np.where(face, lab, 0).astype(np.int32)), iterations=1) \
            & ndimage.binary_erosion(face, iterations=6)
        behind = hitm & (ts < tp)                                 # the brain is in front of the plane there
        a_plane = np.where(behind, 0.07, 0.16)
        a_face = np.where(behind, 0.50, 0.80)
        img[on] = img[on] * (1 - a_plane[on, None]) + colour * a_plane[on, None]
        img[face] = img[face] * (1 - a_face[face, None]) + colour * a_face[face, None]
        img[lines] = img[lines] * 0.12 + 255 * 0.88
        rim = on & ~ndimage.binary_erosion(on, iterations=3)
        img[rim] = img[rim] * 0.25 + colour * 0.75
        frim = face & ~ndimage.binary_erosion(face, iterations=3)
        img[frim] = colour
    return np.clip(img, 0, 255).astype(np.uint8), (W * PX, H * PX)


HALF = 5.6
one, size = render([(6.4, 0.0, MLC - HALF, MLC + HALF)], BLUE, False)
two, _ = render([(6.75, 0.12, MLC - HALF, MLC - 0.12), (6.05, -0.12, MLC + 0.12, MLC + HALF)], VERM, True)
Image.fromarray(one).save(OUT / "brain_deepslice.png")
Image.fromarray(two).save(OUT / "brain_depth.png")
json.dump({"size_mm": size, "px": one.shape[:2], "atlas": "kim_ccfbulb_mouse_25um", "lines_depth": DEPTH_LINES},
          open(OUT / "brain.json", "w"))
print(one.shape, size)
