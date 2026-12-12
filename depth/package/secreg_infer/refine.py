"""Outline refinement (optional, after the linear placement): a smooth in-plane displacement field so that the atlas
brain outline follows the tissue edge. Tissue = the automatic mask, corrected where the learned tissue segmenter
(models/tissue_seg.onnx, trained on the author's corrected outlines of lab slides) disagrees by a substantial region.
The atlas grows only toward tissue that survives a 120-um opening (no thin debris), and shrinks off non-tissue only
where an atlas surface is within 300 um (free edges; cut edges are left alone).

Output per section: {"grid_um", "origin_px", "step_px", "shape", "dx", "dy"} - the displacement (original image px)
on a coarse grid; the refined atlas point of image pixel p is the linear placement's point at p + d(p).
CPU only (numpy, scipy, onnxruntime).
"""
from __future__ import annotations

import json
import math

import numpy as np
from scipy import ndimage as ndi

from . import place as P

WORK_UM = 20.0
OUT_UM = 60.0
W_OUT = 0.7
NEAR_UM = 300.0
SMOOTH_UM = 150.0
MAX_UM = 400.0
ITERS = 30
STEP = 0.5
OPEN_UM = 120.0
EDGE_MARGIN_UM = 20.0
SEG_THICK_UM, SEG_AMIN_MM2 = 24.0, 0.0108
_SEG = None


def _segmenter():
    global _SEG
    if _SEG is None:
        path = P.MODELS / "tissue_seg.onnx"
        if not path.exists():
            _SEG = False
        else:
            import onnxruntime as ort
            info = json.loads((P.MODELS / "models.json").read_text()).get("tissue_seg.onnx", {})
            so = ort.SessionOptions()
            so.intra_op_num_threads = P.default_threads()
            _SEG = (ort.InferenceSession(str(path), so, providers=["CPUExecutionProvider"]), float(info.get("um_per_px", 6.0)))
    return _SEG or None


def _disk(r):
    y, x = np.mgrid[-r:r + 1, -r:r + 1]
    return x * x + y * y <= r * r


def _resize(a, shape, order=1):
    return ndi.zoom(a.astype(np.float32), (shape[0] / a.shape[0], shape[1] / a.shape[1]), order=order)[:shape[0], :shape[1]]


def seg_mask(raw, um_per_px, shape):
    """Learned tissue mask at `shape`, or None without the model. raw: the image at um_per_px (any brightfield or
    fluorescence; shown to the model like the correction page: 1-99.7 % stretch, gamma 0.6, at its resolution)."""
    seg = _segmenter()
    if seg is None:
        return None
    border = np.concatenate([raw[:5].ravel(), raw[-5:].ravel(), raw[:, :5].ravel(), raw[:, -5:].ravel()])
    if np.median(border) > raw.mean():
        return None          # brightfield (tissue dark on light): the segmenter knows fluorescence slides only
    sess, seg_um = seg
    lo, hi = np.percentile(raw, [1, 99.7])
    disp = np.clip((raw - lo) / (hi - lo + 1e-6), 0, 1) ** 0.6
    h, w = raw.shape
    f = um_per_px / seg_um
    H0, W0 = max(32, round(h * f)), max(32, round(w * f))
    x = _resize(disp, (H0, W0))
    H, W = (H0 + 31) // 32 * 32, (W0 + 31) // 32 * 32
    xp = np.zeros((H, W), np.float32)
    xp[:H0, :W0] = x
    logit = sess.run(None, {"image": ((xp - 0.3) / 0.25)[None, None].astype(np.float32)})[0][0, 0, :H0, :W0]
    return _resize(1 / (1 + np.exp(-logit)), shape) > 0.5


def learned_mask(raw, um_per_px, shape, cxy, tissue_fine=None):
    """The learned tissue mask on the working grid (`shape`, canvas px of its pixels `cxy`): the registration network's
    own canvas-resolution tissue output when the model has one, else the separate segmenter (tissue_seg.onnx), else
    None. Brightfield slides: None (trained on fluorescence)."""
    if tissue_fine is None:
        return seg_mask(raw, um_per_px, shape)
    border = np.concatenate([raw[:5].ravel(), raw[-5:].ravel(), raw[:, :5].ravel(), raw[:, -5:].ravel()])
    if np.median(border) > raw.mean():
        return None
    v = ndi.map_coordinates(np.asarray(tissue_fine, np.float32), [cxy[:, 1] - 0.5, cxy[:, 0] - 0.5], order=1,
                            mode="nearest")
    return (v > 0).reshape(shape)


SEG_MAX_CHANGE = 0.15        # a learned mask that would change more of the tissue than this is not trusted


def hybrid(auto, seg, r_px, amin_px):
    out = auto.copy()
    for diff, val in ((seg & ~auto, True), (auto & ~seg, False)):
        d = ndi.binary_opening(diff, structure=_disk(r_px)) if r_px else diff
        lab, n = ndi.label(d)
        if n:
            sz = np.bincount(lab.ravel())
            keep = sz >= amin_px
            keep[0] = False
            out[ndi.binary_dilation(keep[lab], structure=_disk(max(1, r_px))) & diff] = val
    if (out ^ auto).sum() > SEG_MAX_CHANGE * max(1, auto.sum()):
        return auto          # a wholesale disagreement: the segmenter is out of its depth here
    return out


def refine_outline(raw, um_per_px, M, fits, piece_cells, tissue_p, ccf_net=None, tissue_fine=None):
    """raw: the section at um_per_px (image px of the ANCHORING frame scaled by s = um_per_px / anchoring px size is
    handled by M: M maps raw px -> canvas px). fits: [(A, cells)] per piece (canvas px -> CCF um); piece_cells: (n, n)
    piece index per canvas cell (-1 none); tissue_p: (n, n) the network's tissue probability.
    Returns (displacement (h', w', 2) in raw px on the working grid, working-grid factor f)."""
    mk = P.masks()
    if mk is None or not fits:
        return None, 1
    f = max(1, int(round(WORK_UM / um_per_px)))
    h, w = (raw.shape[0] // f) * f, (raw.shape[1] // f) * f
    small = raw[:h, :w].reshape(h // f, f, w // f, f).mean((1, 3))
    um = f * um_per_px
    shape = small.shape
    ys, xs = np.mgrid[0:shape[0], 0:shape[1]]
    xy = np.column_stack([(xs.ravel() + 0.5) * f, (ys.ravel() + 0.5) * f])          # raw px
    cxy = xy @ M[:2, :2].T + M[:2, 2]                                                 # canvas px
    n = piece_cells.shape[0]
    pc = np.asarray(piece_cells)
    _, (iy, ix) = ndi.distance_transform_edt(pc < 0, return_indices=True)
    near = pc[iy, ix]
    ci = np.clip((cxy / P.STRIDE).astype(int), 0, n - 1)
    piece = near[ci[:, 1], ci[:, 0]]
    As = [A for A, _ in fits]

    def brain(u):
        q = (xy + u.reshape(-1, 2) * f) @ M[:2, :2].T + M[:2, 2]
        ccf = np.zeros((len(q), 3))
        for k, A in enumerate(As):
            sel = piece == k
            if sel.any():
                ccf[sel] = np.column_stack([q[sel], np.ones(sel.sum())]) @ A
        return P._lookup(mk["brain"], ccf).reshape(shape)

    # tissue: automatic (log-Otsu, gated by the network's tissue map), then the learned correction
    g = P.to_fluor(small)
    T = P.tissue_mask(g)
    cc = cxy / P.STRIDE - 0.5
    tp = ndi.map_coordinates(np.asarray(tissue_p, float), [cc[:, 1], cc[:, 0]], order=1, mode="constant").reshape(shape)
    T &= ndi.binary_dilation(tp > 0.5, iterations=max(1, int(round(50.0 / um))))
    lab, k = ndi.label(T)
    if k > 1:
        sz = np.bincount(lab.ravel())
        sz[0] = 0
        T = (sz >= 0.02 * sz.sum())[lab]
    sg = learned_mask(raw, um_per_px, shape, cxy, tissue_fine)
    if sg is not None:
        T = hybrid(T, sg, max(1, round(SEG_THICK_UM / um)), max(1, round(SEG_AMIN_MM2 * 1e6 / um ** 2)))
    if T.sum() < 50:
        return None, f
    r = max(1, int(round(OPEN_UM / um)))
    Tgrow = ndi.binary_opening(T, structure=_disk(r)) & T
    Ti = T & ndi.binary_dilation(T, iterations=max(1, int(round(EDGE_MARGIN_UM / um))))
    dT = ndi.distance_transform_edt(~Ti) - ndi.distance_transform_edt(Ti)
    dTt = ndi.distance_transform_edt(~Tgrow) - ndi.distance_transform_edt(Tgrow)
    near_px, sig, cap = NEAR_UM / um, SMOOTH_UM / um, MAX_UM / um
    u = np.zeros(shape + (2,))
    for _ in range(ITERS):
        B = brain(u)
        dB = ndi.distance_transform_edt(~B) - ndi.distance_transform_edt(B)
        gy, gx = np.gradient(ndi.gaussian_filter(dB, 1.0))
        nrm = np.maximum(np.hypot(gx, gy), 1e-6)
        edge = np.abs(dB) < 1.5
        d = np.where(dTt < 0, dTt, np.where((dT > 0) & (dT < near_px), dT, 0.0))
        wgt = np.where(dTt < 0, 1.0, W_OUT) * edge
        F = (wgt * d)[..., None] * np.stack([gx / nrm, gy / nrm], -1)
        den = ndi.gaussian_filter(edge.astype(float), sig)
        step = np.stack([ndi.gaussian_filter(F[..., 0], sig), ndi.gaussian_filter(F[..., 1], sig)], -1)
        step = step / np.maximum(den, 1e-3)[..., None] * np.minimum(1.0, den / (den.max() * 0.05 + 1e-9))[..., None]
        u = u + STEP * step
        mag = np.linalg.norm(u, axis=-1, keepdims=True)
        u = u * np.minimum(1.0, cap / np.maximum(mag, 1e-6))
    return u * f, f


def field_entry(disp, f, um_per_px, scale_to_image):
    """Compact JSON for a displacement field: subsampled to OUT_UM, in ORIGINAL image px (scale_to_image = original
    px per raw px)."""
    step = max(1, int(round(OUT_UM / (f * um_per_px))))
    d = disp[step // 2::step, step // 2::step] * scale_to_image
    return {"grid_um": round(step * f * um_per_px, 2), "origin_px": round((step // 2 + 0.5) * f * scale_to_image, 2),
            "step_px": round(step * f * scale_to_image, 3), "shape": list(d.shape[:2]),
            "dx": np.round(d[..., 0], 1).ravel().tolist(), "dy": np.round(d[..., 1], 1).ravel().tolist()}


# ------------------------------------------------------------------------------------------- linear outline fit

LINEAR_WEIGHT = 0.3
LINEAR_MAXITER = 60
LIN_WORK_UM = 40.0           # the linear fit's grid (20 um: 2-3x the time, same accuracy on the corrected lab outlines)
LIN_BAND_UM = 450.0          # only pixels this close to the tissue edge are re-read per try
LINEAR_PRIOR = (150.0, 3.0, 0.05, 100.0)        # shift um, rotation deg, log-scale, depth um
_CHECK = None                # debug: a list collects (fast, exact, exact over, fast band over, depth) per try
LIN_DEPTHS = (-150.0, -100.0, -50.0, 0.0, 50.0, 100.0, 150.0)   # depth nudges with their own outline distance map
LIN_XATOL, LIN_FATOL = 10.0, 0.02     # Nelder-Mead stop: simplex size (um; deg and log-scale always within), cost change
LIN_RECENTER = False         # a second round with the maps re-made at the first round's result
LIN_DEPTHS2 = (-50.0, -25.0, 0.0, 25.0, 50.0)
LIN_MAXITER2 = 30


def linear_fit(raw, um_per_px, M, fits, piece_cells, tissue_p, whole=None, tissue_fine=None):
    """Per piece (and the whole-section fit), a similarity + depth nudge of the placement so the atlas outline matches
    the tissue: Nelder-Mead on free-edge overshoot + missed tissue (um of tissue edge) + LINEAR_WEIGHT x a Gaussian
    prior. Placements stay linear (A: canvas px -> CCF um). raw at um_per_px, M: raw px -> canvas px.
    Returns (new fits, new whole)."""
    from scipy.optimize import minimize
    mk = P.masks()
    if mk is None or not fits:
        return fits, whole
    f = max(1, int(round(LIN_WORK_UM / um_per_px)))
    h, w = (raw.shape[0] // f) * f, (raw.shape[1] // f) * f
    small = raw[:h, :w].reshape(h // f, f, w // f, f).mean((1, 3))
    um = f * um_per_px
    shape = small.shape
    ys, xs = np.mgrid[0:shape[0], 0:shape[1]]
    xy = np.column_stack([(xs.ravel() + 0.5) * f, (ys.ravel() + 0.5) * f])          # raw px
    cxy = xy @ M[:2, :2].T + M[:2, 2]
    n = piece_cells.shape[0]
    pc = np.asarray(piece_cells)
    _, (iy, ix) = ndi.distance_transform_edt(pc < 0, return_indices=True)
    near = pc[iy, ix]
    ci = np.clip((cxy / P.STRIDE).astype(int), 0, n - 1)
    piece = near[ci[:, 1], ci[:, 0]]
    g = P.to_fluor(small)
    T = P.tissue_mask(g)
    cc = cxy / P.STRIDE - 0.5
    tp = ndi.map_coordinates(np.asarray(tissue_p, float), [cc[:, 1], cc[:, 0]], order=1, mode="constant").reshape(shape)
    T &= ndi.binary_dilation(tp > 0.5, iterations=max(1, int(round(50.0 / um))))
    lab, k = ndi.label(T)
    if k > 1:
        sz = np.bincount(lab.ravel())
        sz[0] = 0
        T = (sz >= 0.02 * sz.sum())[lab]
    sg = learned_mask(raw, um_per_px, shape, cxy, tissue_fine)
    if sg is not None:
        T = hybrid(T, sg, max(1, round(SEG_THICK_UM / um)), max(1, round(SEG_AMIN_MM2 * 1e6 / um ** 2)))
    if T.sum() < 50:
        return fits, whole
    edge_all = T & ~ndi.binary_erosion(T)
    dTs = ndi.distance_transform_edt(~T) - ndi.distance_transform_edt(T)       # signed distance to the tissue edge
    near_px = NEAR_UM / um
    Minv = np.linalg.inv(M)
    pu, pd, ps, pa = LINEAR_PRIOR

    def fit_one(A, sel, depths=None, prior0=np.zeros(5), maxiter=None, steps=(60.0, 60.0, 2.0, 0.03, 50.0)):
        """One Nelder-Mead round around A; returns (A', the nudge p). prior0: the nudge already made (the prior is on
        the total)."""
        depths = LIN_DEPTHS if depths is None else depths
        if sel.sum() < 30:
            return A, np.zeros(5)
        pts = cxy[sel]
        region_full = np.zeros(shape, bool)
        region_full.ravel()[sel] = True
        edge = max(1, (edge_all & region_full).sum())
        # work in the piece's bounding box (+ the overshoot reach): the distance maps are the costly part
        rr, cc_ = np.nonzero(region_full)
        pad = int(near_px) + 3
        y0, y1 = max(0, rr.min() - pad), min(shape[0], rr.max() + pad + 1)
        x0, x1 = max(0, cc_.min() - pad), min(shape[1], cc_.max() + pad + 1)
        region = region_full[y0:y1, x0:x1]
        Tb = T[y0:y1, x0:x1]
        lin = (np.nonzero(sel)[0] // shape[1] - y0) * (x1 - x0) + (np.nonzero(sel)[0] % shape[1] - x0)
        # pixels far from the tissue edge keep their atlas status for any small nudge: read them once
        band = (np.abs(dTs.ravel()[sel]) * um) < LIN_BAND_UM
        # overshoot = atlas outside the tissue within NEAR_UM (in plane) of the atlas outline, missed = tissue outside the
        # atlas. The outline's distance map is made at the start placement for a few depth nudges (the atlas outline
        # changes with depth, most near the frontal pole) and moved with each try's shift/turn/scale; the atlas mask
        # itself is read exactly
        nrm = np.cross(A[0], A[1])
        nrm = nrm / (np.linalg.norm(nrm) + 1e-9)
        ph = np.column_stack([pts, np.ones(len(pts))])
        hb, wb = region.shape
        D0 = []
        for dd in depths:
            Bd = np.zeros(region.shape, bool)
            Bd.ravel()[lin] = P._lookup(mk["brain"], ph @ (A + np.outer([0, 0, 1], dd * nrm)))
            D0.append(ndi.distance_transform_edt(Bd | ~region) < near_px)
            if dd == 0:
                B0 = Bd
        near0 = D0[list(depths).index(0)]
        D0 = np.stack(D0).ravel()
        Tl = Tb.ravel()[lin]
        const = (np.count_nonzero(B0.ravel()[lin[~band]] & ~Tl[~band] & near0.ravel()[lin[~band]])
                 + np.count_nonzero(Tl[~band] & ~B0.ravel()[lin[~band]]))
        ph_b, T_b, xy_b = ph[band], Tl[band], np.column_stack([xy[sel][band], np.ones(int(band.sum()))])
        nT_b = ~T_b
        P._lookup(mk["brain"], ph_b[:1] @ A)
        _, flat, hi, st3 = P._PADDED[id(mk["brain"])]
        hi32, st32 = hi.astype(np.int32), st3.astype(np.int32)
        dstep = depths[1] - depths[0]
        c_raw = xy[sel].mean(0)

        def similarity(p):
            tx, ty, th, ls, d = p
            s, t = math.exp(ls), np.array([tx, ty]) / um_per_px
            R = s * np.array([[math.cos(math.radians(th)), -math.sin(math.radians(th))],
                              [math.sin(math.radians(th)), math.cos(math.radians(th))]])
            S = np.eye(3)
            S[:2, :2] = R
            S[:2, 2] = c_raw - R @ c_raw + t
            return S

        def placed(p, S=None):
            S = similarity(p) if S is None else S
            K = M @ S @ Minv                                  # canvas -> canvas
            A2 = K.T @ A
            A2[2] = A2[2] + p[4] * nrm
            return A2

        def cost(p):
            S = similarity(p)
            G = placed(p, S) / 25.0                                # CCF voxel (+1: the padded copy) per band pixel
            G[2] += 1.0
            idx = (ph_b @ G).astype(np.int32)
            np.clip(idx, 0, hi32, out=idx)
            inb = flat[idx @ st32]
            k = min(len(depths) - 1, max(0, int(round((p[4] - depths[0]) / dstep))))
            Q = np.zeros((3, 2))                                   # where the start atlas was, on the bbox grid
            Q[:2] = S[:2, :2].T / f
            Q[2] = S[:2, 2] / f - np.array([x0, y0])
            q = (xy_b @ Q).astype(np.int32)
            np.clip(q, 0, [wb - 1, hb - 1], out=q)
            nearb = D0[k * hb * wb + q[:, 1] * wb + q[:, 0]]
            mo = const + np.count_nonzero(inb & nT_b & nearb) + np.count_nonzero(T_b & ~inb)
            if _CHECK is not None:
                B = np.zeros(region.shape, bool)
                B.ravel()[lin] = P._lookup(mk["brain"], ph @ placed(p, S))
                dB = ndi.distance_transform_edt(B | ~region)
                _CHECK.append((mo, int((B & ~Tb & (dB < near_px)).sum() + (Tb & ~B & region).sum()),
                               int((B & ~Tb & (dB < near_px)).sum()), int(np.count_nonzero(inb & nT_b & nearb)), *p, len(fits)))
            tx, ty, th, ls, d = p + prior0
            pr = ((tx * tx + ty * ty) / pu ** 2 + (th / pd) ** 2 + (ls / ps) ** 2 + (d / pa) ** 2) / 2
            return mo * um / edge / 100.0 + LINEAR_WEIGHT * pr

        p0 = np.zeros(5)
        simplex = np.array([p0] + [p0 + np.eye(5)[i] * st for i, st in enumerate(steps)])
        r = minimize(cost, p0, method="Nelder-Mead", options={"initial_simplex": simplex, "maxiter": maxiter or LINEAR_MAXITER,
                                                              "xatol": LIN_XATOL, "fatol": LIN_FATOL})
        return (placed(r.x), r.x) if r.fun < cost(p0) else (A, np.zeros(5))

    def fit_piece(A, sel):
        # the outline maps are exact only at the start placement: a second, short round re-made at the first's result
        A1, p1 = fit_one(A, sel)
        if not LIN_RECENTER or not p1.any():
            return A1
        return fit_one(A1, sel, LIN_DEPTHS2, p1, LIN_MAXITER2, (20.0, 20.0, 0.7, 0.01, 20.0))[0]

    keep_hand = lambda A0, A1: P.face_up(A1) if P.is_face_up(A0) else A1      # noqa: E731 (a face-down piece stays)
    new = [(keep_hand(A, fit_piece(A, piece == k)), c) for k, (A, c) in enumerate(fits)]
    if whole is not None:
        # one piece: the whole-section placement is that piece's (re-fitting it would only repeat the work)
        whole = new[0][0] if len(new) == 1 else P.face_up(fit_piece(whole, np.ones(len(xy), bool)))
    return new, whole
